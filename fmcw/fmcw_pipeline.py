"""Render one waterfall image per stage of the FMCW processing chain.

Each stage is saved separately so the effect of a single technique can be
shown on its own:

    0. Raw STFT, rectangular window
    1. Hann window (plus a single-frame before/after spectrum)
    2. Mean clutter removal
    3. DC notch filter
    4. 2D Gaussian smoothing
    5. Frequency zoom

Usage:
    python fmcw_pipeline.py capture.dat
    python fmcw_pipeline.py capture.dat --samples 600000 --outdir results/
"""

import argparse

import numpy as np

from radar import config, dsp, io, plotting

FULL_BAND_HZ = (-10_000, 10_000)
ZOOM_BAND_HZ = (-1_000, 1_000)


def save_stage(power_db, freqs_hz, band, duration_s, title, path,
               vmin=None, vmax=None):
    mask = (freqs_hz >= band[0]) & (freqs_hz <= band[1])
    fig, ax = plotting.dark_figure()
    im = plotting.waterfall(ax, power_db[:, mask], freqs_hz[mask],
                            duration_s, vmin=vmin, vmax=vmax)
    plotting.colorbar(fig, im, ax)
    plotting.label(ax, title, "Time (s)", "Frequency (kHz)")
    ax.axhline(0, color="cyan", lw=0.6, ls="--", alpha=0.6, label="0 Hz")
    plotting.legend(ax, loc="upper right")
    plotting.save(fig, path)


def save_window_comparison(signal, fft_size, path):
    """Show spectral leakage with and without a Hann taper on one frame.

    An unwindowed frame has a hard discontinuity at its edges, which the FFT
    reads as broadband energy and smears across the spectrum. Tapering the
    frame to zero trades a slightly wider main lobe for far lower sidelobes.
    """
    frame = signal[:fft_size]
    taper = np.hanning(fft_size)

    def spectrum_db(x):
        return 10 * np.log10(
            np.abs(np.fft.fftshift(np.fft.fft(x, n=fft_size))) ** 2 + 1e-12)

    freqs = np.fft.fftshift(
        np.fft.fftfreq(fft_size, d=1.0 / config.SAMPLE_RATE_HZ))

    fig, ax = plotting.dark_figure(figsize=(12, 5))
    ax.plot(freqs / 1000, spectrum_db(frame), color="#ff6b6b", lw=0.8,
            label="Rectangular window")
    ax.plot(freqs / 1000, spectrum_db(frame * taper), color="#ffd93d", lw=0.8,
            label="Hann window")
    plotting.label(ax, "Step 1 - Effect of Hann Windowing on a Single FFT Frame",
                   "Frequency (kHz)", "Power (dB)")
    plotting.legend(ax)
    plotting.save(fig, path)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("capture", help="USRP .dat capture to process")
    p.add_argument("--samples", type=int, default=None,
                   help="limit to the first N samples (default: whole file)")
    p.add_argument("--outdir", default=".", help="directory for output PNGs")
    p.add_argument("--notch-bins", type=int, default=config.NOTCH_BINS,
                   help="bins either side of DC to notch")
    p.add_argument("--dtype", default="complex64", choices=["complex64", "int16"])
    return p.parse_args()


def main():
    args = parse_args()
    out = args.outdir.rstrip("/\\")

    print("\n[LOAD]")
    signal = io.load_capture(args.capture, args.samples, args.dtype)
    duration = len(signal) / config.SAMPLE_RATE_HZ

    print("\n[STEP 0] Raw STFT, no windowing")
    raw_db, freqs = dsp.stft_power_db(signal, window=False)
    save_stage(raw_db, freqs, FULL_BAND_HZ, duration,
               "Step 0 - Raw STFT (Rectangular Window, No Processing)",
               f"{out}/step0_raw_no_window.png", vmin=-40, vmax=10)

    print("\n[STEP 1] Hann windowing")
    save_window_comparison(signal, config.FFT_SIZE,
                           f"{out}/step1_window_comparison.png")
    windowed_db, freqs = dsp.stft_power_db(signal, window=True)
    save_stage(windowed_db, freqs, FULL_BAND_HZ, duration,
               "Step 1 - STFT with Hann Window Applied",
               f"{out}/step1_hann_windowed.png", vmin=-40, vmax=10)

    print("\n[STEP 2] Mean clutter removal")
    declutter_db = dsp.remove_mean_clutter(windowed_db)
    save_stage(declutter_db, freqs, FULL_BAND_HZ, duration,
               "Step 2 - Mean Clutter Removal\n"
               "(per-frequency mean subtracted across all time frames)",
               f"{out}/step2_mean_clutter_removed.png")

    print("\n[STEP 3] DC notch filter")
    notched_db = dsp.notch_dc(declutter_db, freqs, args.notch_bins)
    notch_hz = args.notch_bins * config.SAMPLE_RATE_HZ // config.FFT_SIZE
    save_stage(notched_db, freqs, FULL_BAND_HZ, duration,
               f"Step 3 - DC Notch Filter ({args.notch_bins} bins "
               f"~ {notch_hz} Hz either side of 0 Hz)",
               f"{out}/step3_dc_notch.png")

    print("\n[STEP 4] 2D Gaussian smoothing")
    smoothed_db = dsp.smooth_2d(notched_db)
    save_stage(smoothed_db, freqs, FULL_BAND_HZ, duration,
               f"Step 4 - 2D Gaussian Smoothing "
               f"(sigma time={config.GAUSSIAN_SIGMA[0]}, "
               f"freq={config.GAUSSIAN_SIGMA[1]})",
               f"{out}/step4_gaussian_smooth.png")

    print("\n[STEP 5] Frequency zoom")
    save_stage(smoothed_db, freqs, ZOOM_BAND_HZ, duration,
               f"Step 5 - Frequency Zoom\n(same data as Step 4, y-axis "
               f"restricted to {ZOOM_BAND_HZ[0] // 1000} to "
               f"{ZOOM_BAND_HZ[1] // 1000} kHz)",
               f"{out}/step5_zoomed.png")

    print("\n[DONE]")


if __name__ == "__main__":
    main()
