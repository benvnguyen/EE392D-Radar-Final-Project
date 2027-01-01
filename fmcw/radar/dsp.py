"""FMCW signal processing: STFT, clutter suppression, and range extraction."""

import numpy as np
from scipy.ndimage import gaussian_filter, uniform_filter1d
from scipy.signal import butter, filtfilt, medfilt

from . import config


def stft_power_db(signal, fft_size=config.FFT_SIZE, overlap=config.OVERLAP,
                  window=True, sample_rate=config.SAMPLE_RATE_HZ):
    """Short-time Fourier transform of an IQ stream.

    Returns power in dB shaped [n_frames, fft_size] and the frequency axis.
    Set window=False to compare against an unwindowed (rectangular) transform.
    """
    hop = fft_size - overlap
    taper = np.hanning(fft_size) if window else np.ones(fft_size)
    n_frames = (len(signal) - fft_size) // hop + 1

    power = np.zeros((n_frames, fft_size), dtype=np.float32)
    for i in range(n_frames):
        frame = signal[i * hop:i * hop + fft_size] * taper
        power[i] = np.abs(np.fft.fftshift(np.fft.fft(frame, n=fft_size))) ** 2

    power_db = 10 * np.log10(power + 1e-12)
    freqs_hz = np.fft.fftshift(np.fft.fftfreq(fft_size, d=1.0 / sample_rate))
    return power_db, freqs_hz


def time_axis(n_samples, n_frames, sample_rate=config.SAMPLE_RATE_HZ):
    return np.linspace(0, n_samples / sample_rate, n_frames)


def remove_mean_clutter(power_db):
    """Subtract each frequency bin's time-average.

    Stationary reflectors contribute a constant level in every frame, so the
    per-bin mean is a good estimate of the static scene. What survives is
    whatever moved.
    """
    return power_db - np.mean(power_db, axis=0, keepdims=True)


def notch_dc(power_db, freqs_hz, n_bins=config.NOTCH_BINS):
    """Replace the DC-saturated bins with the surrounding noise floor.

    Direct TX-to-RX leakthrough dominates 0 Hz and swamps the colour scale.
    Interpolating across it from four bins either side preserves the array
    shape without introducing a hard edge.
    """
    centre = np.argmin(np.abs(freqs_hz))
    lo = max(0, centre - n_bins)
    hi = min(power_db.shape[1], centre + n_bins + 1)

    left = power_db[:, max(0, lo - 4):lo].mean(axis=1, keepdims=True)
    right = power_db[:, hi:min(power_db.shape[1], hi + 4)].mean(axis=1, keepdims=True)

    result = power_db.copy()
    result[:, lo:hi] = (left + right) / 2
    return result


def smooth_2d(power_db, sigma=config.GAUSSIAN_SIGMA):
    """2D Gaussian blur over (time, frequency) to suppress speckle."""
    return gaussian_filter(power_db, sigma=sigma)


def beat_freq_to_range(freq_hz):
    """FMCW range equation: d = f_beat * c * T / (2 * B).

    Scaled by REAL_SAMPLE_CORRECTION to undo the LFRX real-vs-complex
    sample rate mismatch described in config.py.
    """
    return (freq_hz * config.C * config.CHIRP_PERIOD_S
            * config.REAL_SAMPLE_CORRECTION) / (2.0 * config.CHIRP_BW_HZ)


def range_to_beat_freq(range_m):
    """Inverse of beat_freq_to_range, for overlaying a range trace on a waterfall."""
    return range_m * (2.0 * config.CHIRP_BW_HZ) / (
        config.C * config.CHIRP_PERIOD_S * config.REAL_SAMPLE_CORRECTION)


def track_ridge(power_db, freqs_hz, times, freq_min_hz, freq_max_hz,
                threshold_db, max_search_bins):
    """Follow the target's beat-frequency ridge across time.

    A plain per-frame argmax jumps to whichever noise spike happens to be
    loudest, so the tracker is seeded on the first frame that clears the
    threshold and thereafter only searches +/- max_search_bins around its last
    accepted position. When nothing in that window clears the threshold the
    previous position is held, which bridges short dropouts instead of
    breaking the trace.

    Returns (times, beat_freqs, ranges) covering every frame.
    """
    mask = (freqs_hz >= freq_min_hz) & (freqs_hz <= freq_max_hz)
    band_freqs = freqs_hz[mask]

    current = None
    for i in range(power_db.shape[0]):
        row = power_db[i, mask]
        peak = np.argmax(row)
        if row[peak] - np.median(row) >= threshold_db:
            current = peak
            break

    if current is None:
        print("[WARN] No frame cleared the detection threshold.")
        return np.array([]), np.array([]), np.array([])

    tracked = np.zeros(len(times))
    for i, _ in enumerate(times):
        row = power_db[i, mask]
        lo = max(0, current - max_search_bins)
        hi = min(len(band_freqs) - 1, current + max_search_bins)

        window = row[lo:hi + 1]
        peak = np.argmax(window)
        if window[peak] - np.median(row) >= threshold_db:
            current = lo + peak
        tracked[i] = band_freqs[current]

    return times, tracked, beat_freq_to_range(tracked)


def smooth_range_trace(ranges, avg_frames, lowpass_cutoff):
    """Three-stage smoothing of a raw range trace.

    Median filter removes isolated single-frame spikes, a moving average takes
    out the bulk of the jitter, and a zero-phase Butterworth pass cleans up
    what is left. filtfilt runs the filter both directions so the smoothed
    curve stays time-aligned with the detections.
    """
    if len(ranges) < 10:
        return ranges

    kernel = min(avg_frames, len(ranges) // 2 * 2 + 1)
    despiked = medfilt(ranges, kernel_size=kernel)
    averaged = uniform_filter1d(despiked, size=min(avg_frames, kernel))

    b, a = butter(N=4, Wn=lowpass_cutoff, btype="low")
    return filtfilt(b, a, averaged)
