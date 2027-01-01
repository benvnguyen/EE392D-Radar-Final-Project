"""Print basic statistics for a USRP capture.

A quick sanity check before processing: confirms the file parses, is the
expected length, and is neither clipped nor full of NaNs.

Usage:
    python inspect_capture.py capture.dat
"""

import argparse

import numpy as np

from radar import config, io


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("capture")
    p.add_argument("--dtype", default="complex64", choices=["complex64", "int16"])
    args = p.parse_args()

    data = io.load_capture(args.capture, dtype=args.dtype)
    magnitude = np.abs(data)

    print(f"  Samples:        {len(data):,}")
    print(f"  Duration:       {len(data) / config.SAMPLE_RATE_HZ:.2f} s")
    print(f"  Real range:     {data.real.min():.6f} to {data.real.max():.6f}")
    print(f"  Mean magnitude: {magnitude.mean():.6f}")
    print(f"  Peak magnitude: {magnitude.max():.6f}")
    print(f"  NaN / Inf:      {np.isnan(data).any()} / {np.isinf(data).any()}")
    print(f"  First samples:  {data[:5]}")


if __name__ == "__main__":
    main()
