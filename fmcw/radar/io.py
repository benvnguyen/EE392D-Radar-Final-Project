"""Reading and writing USRP capture files."""

import sys
from pathlib import Path

import numpy as np

from . import config


def load_capture(path, n_samples=None, dtype="complex64"):
    """Load a USRP .dat capture as a complex64 array.

    'complex64' matches GNU Radio's file sink directly. 'int16' handles
    interleaved signed-integer captures from other tooling.
    """
    path = Path(path)
    if not path.exists():
        sys.exit(f"[ERROR] Capture not found: {path}. Captures are not "
                 f"included in this repository; see docs/data-format.md "
                 f"for the file layout and how to record your own.")

    if dtype == "complex64":
        raw = np.fromfile(path, dtype=np.complex64)
    elif dtype == "int16":
        pairs = np.fromfile(path, dtype=np.int16)
        raw = (pairs[0::2] + 1j * pairs[1::2]).astype(np.complex64)
    else:
        sys.exit(f"[ERROR] Unsupported dtype: {dtype}")

    if n_samples is not None:
        raw = (raw[:n_samples] if len(raw) >= n_samples
               else np.pad(raw, (0, n_samples - len(raw))))

    print(f"    Loaded {len(raw):,} samples "
          f"({len(raw) / config.SAMPLE_RATE_HZ:.1f}s) from {path.name}")
    return raw


def save_capture(path, samples):
    """Write a complex array as interleaved float32, matching GNU Radio."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    out = np.empty(samples.size * 2, dtype=np.float32)
    out[0::2] = samples.real
    out[1::2] = samples.imag
    out.tofile(path)
    print(f"    Saved {samples.size:,} complex samples -> {path}")
