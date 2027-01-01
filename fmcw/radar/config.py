"""Radar hardware constants and default DSP parameters.

Values match the WhisperNode bench setup: an XR-2206 triangle-wave modulator
driving a 2.4-2.5 GHz VCO, mixed down to baseband and digitised by an Ettus
N210 with an LFRX daughterboard.
"""

C = 3e8                  # speed of light (m/s)
RF_CENTER_HZ = 2.45e9    # VCO center frequency
CHIRP_BW_HZ = 100e6      # sweep 2.40 -> 2.50 GHz
CHIRP_PERIOD_S = 0.004   # full triangle period (250 Hz chirp rate)

# The LFRX daughterboard is a real-valued receiver, but GNU Radio's UHD source
# emits complex64. It packs two consecutive real ADC samples into one complex
# sample, so every beat frequency appears at half its true value. Every
# frequency-to-range conversion has to undo that factor of two.
REAL_SAMPLE_CORRECTION = 2.0

SAMPLE_RATE_HZ = 20_000
FFT_SIZE = 1024
OVERLAP = 768            # 75% overlap between STFT frames

NOTCH_BINS = 1           # bins either side of DC to replace with noise floor
GAUSSIAN_SIGMA = (2.0, 0.8)   # (time, frequency) smoothing in bins
