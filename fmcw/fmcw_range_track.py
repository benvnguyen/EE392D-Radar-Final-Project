"""Track a moving target's range over time from an FMCW capture.

Runs the clutter-suppression chain, follows the beat-frequency ridge across
time, and converts it to range with the FMCW range equation:

    d = f_beat * c * T_chirp / (2 * B)

Produces two figures: the processed waterfall with the tracked ridge overlaid,
and range versus time.

Usage:
    python fmcw_range_track.py capture.dat
    python fmcw_range_track.py capture.dat --threshold-db 8 --outdir results/
"""

import argparse

import numpy as np

from radar import config, dsp, io, plotting

# Beat-frequency search band. The lower bound sits above the DC notch and so
# sets the minimum detectable range; the upper bound trims noise well beyond
# any real target.
DEFAULT_FREQ_MIN_HZ = 80
DEFAULT_FREQ_MAX_HZ = 3_000

RANGE_NOTCH_BINS = 8   # wider than the display notch to keep the tracker off DC


def plot_ridge_overlay(power_db, freqs_hz, times, band, ridge_freqs,
                       smooth_freqs, path):
    mask = (freqs_hz >= band[0]) & (freqs_hz <= band[1])
    band_freqs = freqs_hz[mask]

    fig, ax = plotting.dark_figure()
    im = plotting.waterfall(ax, power_db[:, mask], band_freqs,
                            times[-1], freq_scale=1.0)
    ax.scatter(times, ridge_freqs, s=1.0, color="lime", alpha=0.4,
               label="Tracked ridge")
    ax.plot(times, smooth_freqs, color="#ffd93d", lw=1.2, label="Smoothed")

    # Colorbar first, so the twin axis added below ends up outside it.
    plotting.colorbar(fig, im, ax, pad=0.02)

    # Mirror the frequency axis as range on the right-hand side.
    ax2 = ax.twinx()
    ax2.set_ylim(dsp.beat_freq_to_range(band_freqs[0]),
                 dsp.beat_freq_to_range(band_freqs[-1]))
    ax2.set_ylabel("Range (m)", color="white", fontsize=11)
    ax2.tick_params(colors="white")
    for spine in ax2.spines.values():
        spine.set_edgecolor("white")
    plotting.label(ax,
                   f"Processed Waterfall ({band[0]}-{band[1]} Hz) "
                   f"with Tracked Ridge",
                   "Time (s)", "Beat Frequency (Hz)")
    plotting.legend(ax, loc="upper right")
    plotting.save(fig, path)


def plot_range_vs_time(times, raw_ranges, smooth_ranges, smooth_frames, path):
    fig, ax = plotting.dark_figure(figsize=(14, 5))
    ax.scatter(times, raw_ranges, s=2, color="#ff6b6b", alpha=0.4,
               label="Raw detections")
    ax.plot(times, smooth_ranges, color="#ffd93d", lw=1.5,
            label=f"Smoothed ({smooth_frames}-frame)")

    plotting.label(
        ax,
        "Target Range vs Time\n"
        f"(BW={config.CHIRP_BW_HZ / 1e6:.0f} MHz, "
        f"T_chirp={config.CHIRP_PERIOD_S * 1000:.1f} ms, "
        f"f_c={config.RF_CENTER_HZ / 1e9:.2f} GHz)",
        "Time (s)", "Range (m)")
    plotting.legend(ax, fontsize=10)

    for value, marker_time, offset in (
            (smooth_ranges.min(), times[np.argmin(smooth_ranges)], 0.05),
            (smooth_ranges.max(), times[np.argmax(smooth_ranges)], -0.05)):
        ax.annotate(f"{value:.2f} m", xy=(marker_time, value),
                    xytext=(marker_time + 1, value + offset),
                    color="cyan", fontsize=9,
                    arrowprops=dict(arrowstyle="->", color="cyan"))

    plotting.save(fig, path)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("capture", help="USRP .dat capture to process")
    p.add_argument("--samples", type=int, default=None,
                   help="limit to the first N samples (default: whole file)")
    p.add_argument("--outdir", default=".", help="directory for output PNGs")
    p.add_argument("--freq-min", type=float, default=DEFAULT_FREQ_MIN_HZ,
                   help="lower edge of the beat-frequency search band (Hz)")
    p.add_argument("--freq-max", type=float, default=DEFAULT_FREQ_MAX_HZ,
                   help="upper edge of the beat-frequency search band (Hz)")
    p.add_argument("--threshold-db", type=float, default=6.0,
                   help="dB above the band median required for a detection")
    p.add_argument("--max-search-bins", type=int, default=5,
                   help="how far the ridge may move between adjacent frames")
    p.add_argument("--smooth-frames", type=int, default=25,
                   help="median/moving-average window in frames")
    p.add_argument("--lowpass", type=float, default=0.05,
                   help="Butterworth cutoff as a fraction of the frame rate")
    p.add_argument("--dtype", default="complex64", choices=["complex64", "int16"])
    return p.parse_args()


def main():
    args = parse_args()
    out = args.outdir.rstrip("/\\")
    band = (args.freq_min, args.freq_max)

    print("\n[LOAD]")
    signal = io.load_capture(args.capture, args.samples, args.dtype)

    print("[STFT] Computing waterfall")
    power_db, freqs = dsp.stft_power_db(signal)
    times = dsp.time_axis(len(signal), power_db.shape[0])

    print("[PROCESS] Mean removal, DC notch, Gaussian smoothing")
    processed = dsp.smooth_2d(
        dsp.notch_dc(dsp.remove_mean_clutter(power_db), freqs, RANGE_NOTCH_BINS))

    print(f"[TRACK] Following ridge at >= {args.threshold_db} dB over band median")
    times, ridge_freqs, ranges = dsp.track_ridge(
        processed, freqs, times, args.freq_min, args.freq_max,
        args.threshold_db, args.max_search_bins)

    if len(times) == 0:
        print("[WARN] Nothing tracked. Try lowering --threshold-db.")
        return

    smooth_ranges = dsp.smooth_range_trace(ranges, args.smooth_frames,
                                           args.lowpass)
    print(f"    Range: {smooth_ranges.min():.2f} m to "
          f"{smooth_ranges.max():.2f} m over {times[-1]:.1f} s")

    print("\n[PLOT] Waterfall with ridge overlay")
    plot_ridge_overlay(processed, freqs, times, band, ridge_freqs,
                       dsp.range_to_beat_freq(smooth_ranges),
                       f"{out}/range_1_waterfall_ridge.png")

    print("[PLOT] Range vs time")
    plot_range_vs_time(times, ranges, smooth_ranges, args.smooth_frames,
                       f"{out}/range_2_vs_time.png")

    print("\n[DONE]")


if __name__ == "__main__":
    main()
