"""Measure the dominant beat frequency over two time windows.

Used to calibrate the range equation against known physical distances. Pick a
window where the target was far and one where it was close, read off the
dominant beat frequency in each, and compare the back-calculated ranges for
several candidate parameter sets against the tape measure.

Usage:
    python beat_diagnostic.py capture.dat --far 0 30 --near 140 160
"""

import argparse

import numpy as np

from radar import config, io

# Candidate (bandwidth MHz, chirp period s, real-sample correction) sets.
PARAMETER_SETS = [
    (100, 0.002, 1.0),
    (100, 0.002, 2.0),
    (100, 0.004, 1.0),
    (100, 0.004, 2.0),
    (500, 0.002, 1.0),
    (500, 0.004, 1.0),
]


def mean_spectrum(signal, fft_size=config.FFT_SIZE, overlap=config.OVERLAP):
    """Average the power spectrum over all frames.

    Averaging before peak-picking gives a far more stable frequency estimate
    than reading a single noisy frame.
    """
    hop = fft_size - overlap
    taper = np.hanning(fft_size)
    n_frames = (len(signal) - fft_size) // hop + 1

    power = np.zeros(fft_size)
    for i in range(n_frames):
        frame = signal[i * hop:i * hop + fft_size] * taper
        power += np.abs(np.fft.fftshift(np.fft.fft(frame, n=fft_size))) ** 2

    freqs = np.fft.fftshift(
        np.fft.fftfreq(fft_size, d=1.0 / config.SAMPLE_RATE_HZ))
    return power / n_frames, freqs


def analyse(signal, t_start, t_end, label):
    segment = signal[int(t_start * config.SAMPLE_RATE_HZ):
                     int(t_end * config.SAMPLE_RATE_HZ)]
    power, freqs = mean_spectrum(segment)

    mask = (freqs > 50) & (freqs < config.SAMPLE_RATE_HZ / 2)
    band_freqs, band_power = freqs[mask], power[mask]
    top = np.argsort(band_power)[::-1][:5]

    print(f"\n-- {label} (t = {t_start:.0f}s to {t_end:.0f}s) --")
    for rank, idx in enumerate(top, start=1):
        print(f"   #{rank}: {band_freqs[idx]:8.1f} Hz "
              f"({10 * np.log10(band_power[idx] + 1e-12):.1f} dB)")

    dominant = band_freqs[top[0]]
    print(f"\n   Dominant beat frequency: {dominant:.1f} Hz")
    print("   Back-calculated range per parameter set:")
    for bw_mhz, period, correction in PARAMETER_SETS:
        distance = (dominant * config.C * period * correction) / (2 * bw_mhz * 1e6)
        print(f"     BW={bw_mhz:3d} MHz, T={period * 1e3:.0f} ms, "
              f"x{correction:.0f}: {distance:6.2f} m")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("capture")
    p.add_argument("--far", nargs=2, type=float, default=[0.0, 30.0],
                   metavar=("START", "END"),
                   help="window (s) where the target was furthest")
    p.add_argument("--near", nargs=2, type=float, default=[140.0, 160.0],
                   metavar=("START", "END"),
                   help="window (s) where the target was closest")
    p.add_argument("--dtype", default="complex64", choices=["complex64", "int16"])
    args = p.parse_args()

    print(f"\n[LOAD] {args.capture}")
    signal = io.load_capture(args.capture, dtype=args.dtype)

    analyse(signal, *args.far, label="FAR window")
    analyse(signal, *args.near, label="NEAR window")

    print("\nMatch the back-calculated ranges to the measured distances to "
          "identify the correct parameter set.")


if __name__ == "__main__":
    main()
