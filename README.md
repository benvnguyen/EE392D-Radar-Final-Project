# EE392D - Radar Final Project

A laptop-based 2.4 GHz FMCW radar with synthetic aperture imaging, built from
discrete RF parts and a software-defined radio. This repository holds the
acquisition flowgraphs, the Python signal-processing chain, and the MATLAB
SAR image formation code.

Built for **EE392D — Wireless Sensing Systems** at Stanford. The radar is the
first stage of WhisperNode, a passive backscatter sensing concept inspired by
[SARLink](https://dl.acm.org/doi/10.1145/3711875.3729140): it stands in for a
SAR satellite's RF illumination so a battery-free tag can eventually modulate
against it.

## What it does

- Sweeps 2.40–2.50 GHz at a ~250 Hz chirp rate and mixes the return down to an
  audio-band beat tone.
- Recovers target range from that beat tone, tracking a moving reflector from
  **16 m down to 1.32 m**.
- Forms a 2D SAR image from 20 captures taken along a 0.8 m synthetic aperture,
  using the Range Migration Algorithm with Stolt interpolation.

| Parameter | Value |
|---|---|
| Center frequency | 2.45 GHz (ISM) |
| Sweep bandwidth | 100 MHz |
| Chirp period | 4 ms (250 Hz) |
| Transmit power | ~13 dBm at the antenna |
| Range resolution | 1.5 m (`c / 2B`) |
| Minimum range | 0.96 m, set by the 80 Hz DC notch cutoff |
| Synthetic aperture | 0.8 m (20 positions × 4 cm) |
| Receiver | Ettus N210 + LFRX, 20 ksps |

## Repository layout

```
acquisition/   GNU Radio flowgraphs that drive the USRP and record IQ
fmcw/          Python: FMCW processing, clutter suppression, range tracking
  radar/       shared library (config, I/O, DSP, plotting)
sar/           MATLAB: aperture conditioning and RMA image formation
docs/          hardware chain and capture file format
```

Raw IQ captures are not tracked in git — they run to hundreds of megabytes.
See [docs/data-format.md](docs/data-format.md) for the file layout and how to
record your own.

## System architecture

```
  XR-2206            VCO          3 dB          LNA         splitter
  triangle   -->   2.4-2.5   -->  atten  -->   +16 dBm  -->    |
  generator         GHz                                        |
                                                    +----------+----------+
                                                    |                     |
                                              TX Yagi antenna        LO to mixer
                                                                          |
  RX Yagi  -->  RX LNA  -->  mixer  -->  beat tone  -->  USRP N210 + LFRX
                               ^                              |
                               +------------------------------+
                                                          .dat capture
```

The mixer output is the beat tone: the frequency difference between what is
being transmitted right now and the echo of what was transmitted one
round-trip ago. That difference is proportional to target range, which is the
whole basis of FMCW ranging.

Full component-level detail is in [docs/hardware.md](docs/hardware.md).

## Requirements

Processing the data needs only Python. The other tools are needed only if you
want to record captures or form SAR images yourself.

| To do this | You need |
|---|---|
| Run the FMCW processing and tests | Python 3.10+ |
| Record new captures | GNU Radio 3.10+, UHD drivers, an Ettus USRP with an LFRX daughterboard |
| Form SAR images | MATLAB R2016b or later (for implicit expansion) |
| Render the spectrum video in `background_subtract.py` | ffmpeg on PATH |

## Setup

```bash
git clone https://github.com/benvnguyen/EE392D-Radar-Final-Project.git
cd EE392D-Radar-Final-Project
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Verify the install. The test suite needs no radar data, so this works on a
fresh clone:

```bash
pip install -r requirements-dev.txt
pytest
```

You should see 17 tests pass.

## You need to supply data

**No IQ captures are included in this repository.** They run to hundreds of
megabytes, so they are gitignored. Every processing command below needs a
capture file that you provide.

Two ways to get one:

1. **Record your own** with the radar hardware described in
   [docs/hardware.md](docs/hardware.md), using `acquisition/fmcw_capture.grc`.
2. **Use any FMCW capture** you already have, as long as it is raw interleaved
   `float32` IQ, the same format GNU Radio's file sink writes. See
   [docs/data-format.md](docs/data-format.md). If your capture used different
   radar parameters, update `fmcw/radar/config.py` to match or the reported
   ranges will be wrong.

The scripts take a path argument, so captures can live anywhere. The examples
below assume this layout:

```
data/
  fmcw/capture.dat        one continuous recording of a moving target
  sar/01.dat ... 20.dat   one capture per aperture position, in order
```

## Running

Sanity-check a capture first. This confirms it parses, is the expected length,
and is not clipped:

```bash
python fmcw/inspect_capture.py data/fmcw/capture.dat
```

Render the processing chain one stage at a time. Writes seven PNGs, creating
the output directory if it does not exist:

```bash
python fmcw/fmcw_pipeline.py data/fmcw/capture.dat --outdir results/
```

Track a moving target's range over time:

```bash
python fmcw/fmcw_range_track.py data/fmcw/capture.dat --outdir results/
```

If the tracker finds nothing, lower the detection threshold with
`--threshold-db`. Every parameter is exposed as a flag; `--help` lists them.

Calibrate the range equation against known distances by comparing the beat
frequency in a window where the target was far against one where it was near:

```bash
python fmcw/beat_diagnostic.py data/fmcw/capture.dat --far 0 30 --near 140 160
```

Form the SAR image in MATLAB, from the `sar/` directory. Order matters, and
[sar/README.md](sar/README.md) explains why:

```matlab
chirp_focus_diagnostic   % find the chirp period, set it in sar_preprocess.m
estimate_scene_range     % find Rs, set it in sar_preprocess.m
sar_preprocess           % build the aperture matrix, then form the image
```

## Signal processing

The beat tone is buried under transmit leakthrough and static clutter, so the
Python chain applies five stages in order, each rendered separately by
`fmcw_pipeline.py`:

1. **Hann window** before the STFT. An unwindowed frame has a hard
   discontinuity at its edges that the FFT reads as broadband energy, smearing
   the spectrum. Tapering trades a wider main lobe for much lower sidelobes.
2. **Mean clutter removal.** Stationary reflectors contribute a constant level
   in every frame, so subtracting each frequency bin's time-average leaves
   only what moved.
3. **DC notch.** Direct TX-to-RX leakthrough dominates 0 Hz. The notch
   replaces those bins with the surrounding noise floor — which is also what
   sets the 0.96 m minimum range.
4. **2D Gaussian smoothing** across time and frequency to suppress speckle.
5. **Ridge tracking.** A per-frame argmax jumps to whichever noise spike is
   loudest, so the tracker seeds on the first frame clearing a 6 dB threshold
   and thereafter searches only ±5 bins around its last position, holding
   through dropouts. The result is median-filtered, moving-averaged, and
   passed through a zero-phase Butterworth filter.

Range then follows from the FMCW range equation:

```
d = f_beat · c · T_chirp / (2 · B)
```

### The real-vs-complex sample rate correction

The LFRX daughterboard is a real-valued receiver, but GNU Radio's UHD source
emits `complex64`. It packs two consecutive real ADC samples into one complex
sample, so the effective real sample rate is twice the declared rate and every
beat frequency lands at **half** its true value. Every range conversion in this
repo multiplies by `REAL_SAMPLE_CORRECTION = 2.0` to undo it. Getting this
wrong halves every reported distance, which is exactly the kind of error that
looks like a plausible result.

## SAR image formation

`sar_preprocess.m` coherently averages the chirps within each capture into one
range profile, applies a Hilbert transform to recover the analytic signal, and
stacks the 20 positions into a matrix. `rma_image_formation.m` then runs the
Range Migration Algorithm: cross-range FFT, a matched filter that removes
range curvature at the scene centre, **Stolt interpolation** onto a uniform
wavenumber grid, and a 2D inverse FFT.

Stolt interpolation is what makes RMA exact rather than approximate across a
wide aperture — it resamples the data from the `(Kx, Kr)` grid the radar
actually measures onto the `(Kx, Ky)` grid a plain 2D FFT expects.

`Rs`, the range from the aperture to the scene centre, has to be right or the
whole image defocuses; `estimate_scene_range.m` measures it from the data.

## Attribution

The SAR image formation code is adapted from the
[MIT IAP 2011 radar course](https://ocw.mit.edu/courses/res-ll-003-build-a-small-radar-system-capable-of-sensing-range-doppler-and-synthetic-aperture-radar-imaging-january-iap-2011/)
by Gregory L. Charvat et al. That course material is licensed CC BY-NC-SA and
is **not** redistributed here; only the modified files are, with changes noted
below. The underlying algorithm is from Carrara, Goodman & Majewski,
*Spotlight Synthetic Aperture Radar Signal Processing Algorithms*, ch. 10.

Changes from the original MIT scripts:

- Reworked for USRP `.dat` captures instead of soundcard `.wav` recordings,
  including the real-vs-complex sample rate correction.
- Added chirp period recovery by autocorrelation, since the free-running
  XR-2206 modulator has no trigger channel to key off.
- Added `estimate_scene_range.m` to measure `Rs` from the data.
- Derived `kstart`/`kstop` from the sweep instead of hardcoding them, and
  vectorised the matched filter and windowing.

## License

[MIT](LICENSE). Adapted MIT OCW material remains under its own CC BY-NC-SA
terms.
