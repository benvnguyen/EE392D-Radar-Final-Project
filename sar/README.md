# SAR

MATLAB implementation of the Range Migration Algorithm, adapted from the MIT
IAP 2011 radar course (see attribution in the top-level README).

Run in this order from this directory:

| Script | Purpose |
|---|---|
| `chirp_focus_diagnostic.m` | Grid-searches chirp period against signal orientation and scores each by SNR at a known target. Sets `chirp_samples` in `sar_preprocess.m`. |
| `estimate_scene_range.m` | Averages the range profile across all positions to measure `Rs`, the range to scene centre. |
| `sar_preprocess.m` | Builds the aperture matrix and calls `rma_image_formation`. |
| `rma_image_formation.m` | Cross-range FFT → matched filter → Stolt interpolation → 2D IFFT. Writes `sar_image.jpg`. |

The diagnostics exist because the XR-2206 modulator runs free: there is no
trigger channel marking chirp boundaries, so both the chirp period and the
range to the scene have to be recovered from the data itself before the image
can be focused.

`Rs` matters more than anything else here. The matched filter removes range
curvature for a scatterer at `Rs`, so a wrong value defocuses the entire
image rather than just shifting it.

Requires MATLAB R2016b or later for implicit expansion.
