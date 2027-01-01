"""Isolate a target by subtracting a background-only capture, and animate it.

An alternative to the per-bin mean removal used in fmcw_pipeline.py: record
the empty scene, record the scene with the target, and subtract in the time
domain. This cancels stationary clutter coherently rather than statistically,
but needs a matched background recording and is sensitive to drift between
the two captures.

Renders an MP4 of the isolated signal's spectrum over time. Requires ffmpeg
on PATH.

Usage:
    python background_subtract.py --background static.dat --signal metal.dat \
        --output isolated.dat
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation

from radar import config, io, plotting


def subtract(background, signal, normalise=True):
    """Time-domain complex subtraction, optionally RMS-matched first.

    The two captures rarely have identical gain, so scaling the background to
    the signal's RMS before subtracting avoids leaving a scaled copy of the
    clutter behind.
    """
    n = min(background.size, signal.size)
    if background.size != signal.size:
        print(f"[WARN] Length mismatch ({background.size} vs {signal.size}), "
              f"trimming to {n}")
    background, signal = background[:n], signal[:n]

    if normalise:
        rms_bg = np.sqrt(np.mean(np.abs(background) ** 2))
        if rms_bg == 0:
            print("[WARN] Background is silent, skipping normalisation")
        else:
            scale = np.sqrt(np.mean(np.abs(signal) ** 2)) / rms_bg
            print(f"    Normalisation scale: {scale:.4f}")
            background = background * scale

    isolated = signal - background
    print(f"    Isolated RMS: {np.sqrt(np.mean(np.abs(isolated) ** 2)):.6f}")
    return isolated


def render_video(isolated, sample_rate, path, nfft=1024, fps=30, duration_s=10.0):
    """Animate the isolated signal's power spectrum over time."""
    total_frames = int(fps * duration_s)
    hop = max(1, isolated.size // total_frames)
    freqs = np.fft.fftshift(np.fft.fftfreq(nfft, d=1.0 / sample_rate))
    taper = np.hanning(nfft)

    print(f"    Pre-computing {total_frames} frames (nfft={nfft}, hop={hop})")
    spectra = np.zeros((total_frames, nfft), dtype=np.float32)
    for i in range(total_frames):
        chunk = np.zeros(nfft, dtype=np.complex64)
        available = isolated[i * hop:i * hop + nfft]
        chunk[:available.size] = available
        spectra[i] = 20 * np.log10(
            np.abs(np.fft.fftshift(np.fft.fft(chunk * taper, n=nfft))) + 1e-12)

    # Fix the y-limits across the whole animation so the trace does not
    # visually rescale on every frame.
    y_min = np.percentile(spectra, 2) - 5
    y_max = np.percentile(spectra, 99) + 10

    fig, ax = plotting.dark_figure(figsize=(12, 5))
    line, = ax.plot(freqs, spectra[0], color="#00e5ff", linewidth=0.8)
    ax.set_xlim(freqs[0], freqs[-1])
    ax.set_ylim(y_min, y_max)
    ax.xaxis.set_major_formatter(
        ticker.FuncFormatter(lambda x, _: f"{x / 1e3:.1f}k" if abs(x) >= 1e3
                             else f"{x:.0f}"))
    ax.grid(True, color="#2a2a2a", linewidth=0.5)
    plotting.label(ax, "Isolated Signal - Frequency Domain   t = 0.000 s",
                   "Frequency (Hz)", "Power (dBFS)")

    def update(i):
        line.set_ydata(spectra[i])
        for collection in ax.collections:
            collection.remove()
        ax.fill_between(freqs, y_min, spectra[i], color="#00e5ff", alpha=0.15)
        ax.set_title(f"Isolated Signal - Frequency Domain   "
                     f"t = {(i * hop) / sample_rate:.3f} s",
                     color="white", fontsize=13, pad=12)
        return line,

    print(f"    Rendering -> {path}")
    animation = FuncAnimation(fig, update, frames=total_frames, blit=False)
    animation.save(path, writer=FFMpegWriter(fps=fps, bitrate=2400))
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--background", required=True, help="background-only capture")
    p.add_argument("--signal", required=True, help="capture containing the target")
    p.add_argument("--output", default="isolated.dat", help="isolated IQ output")
    p.add_argument("--samples", type=int, default=200_000,
                   help="samples to use from each capture (default 10s at 20 ksps)")
    p.add_argument("--sample-rate", type=float, default=config.SAMPLE_RATE_HZ)
    p.add_argument("--nfft", type=int, default=1024)
    p.add_argument("--fps", type=int, default=30)
    p.add_argument("--no-normalise", action="store_true",
                   help="subtract without RMS matching")
    p.add_argument("--no-video", action="store_true")
    args = p.parse_args()

    print("\n[LOAD]")
    background = io.load_capture(args.background, args.samples)
    signal = io.load_capture(args.signal, args.samples)

    print("\n[SUBTRACT]")
    isolated = subtract(background, signal, normalise=not args.no_normalise)
    io.save_capture(args.output, isolated)

    if not args.no_video:
        print("\n[VIDEO]")
        out = Path(args.output)
        render_video(isolated, args.sample_rate,
                     str(out.with_name(f"{out.stem}_spectrum.mp4")),
                     nfft=args.nfft, fps=args.fps)

    print("\n[DONE]")


if __name__ == "__main__":
    main()
