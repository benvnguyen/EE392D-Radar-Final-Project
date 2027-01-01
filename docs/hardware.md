# Hardware

The radar is built from discrete RF modules mounted on an 18" × 12" board,
with an Ettus N210 software-defined radio doing the digitising.

## Transmit chain

| Stage | Part | Notes |
|---|---|---|
| Modulator | XR-2206 function generator IC | Triangle wave; frequency, amplitude and DC offset all set by potentiometers |
| Oscillator | SMA VCO | ~7 V DC offset centres it at 2.45 GHz; ±0.5 V sweeps 2.40–2.50 GHz |
| Attenuator | 3 dB | Isolates the VCO from reflections and caps LNA input power |
| Amplifier | LNA | Boosts to ~16 dBm |
| Splitter | 2-way | ~13 dBm per output: one to the TX antenna, one to the mixer LO |
| Antennas | Directional Yagi ×2 | Directionality is what makes the faint echoes recoverable |

The VCO tuning curve is the reason the modulator needs a tunable DC offset:
frequency tracks input voltage, so the offset sets the band and the triangle
amplitude sets the sweep width. Staying inside 2.40–2.50 GHz keeps the radar
within the ISM band.

## Receive chain

The receive antenna sees reflections tens of dB below the transmit level, so
a second LNA amplifies before the mixer. The mixer multiplies the received
echo against the LO copy of the current transmit waveform; the difference
term is the **beat tone**, and its frequency is proportional to the round-trip
delay and therefore to range.

## Digitisation

An Ettus N210 with an **LFRX** daughterboard (DC–30 MHz) samples the mixer
output at 20 ksps, centred at 0 Hz.

The LFRX is a real-valued receiver, but GNU Radio's UHD source emits
`complex64`. It pairs consecutive real samples into one complex sample, so
captures contain half the true frequency content and every beat frequency
appears halved. All range conversions correct for this with a factor of two —
see `REAL_SAMPLE_CORRECTION` in `fmcw/radar/config.py`.

## Experimental setups

**FMCW.** Bench setup indoors, with a large metal sheet as a highly reflective
target moved along a linear path within the antennas' line of sight, from
about 16 m to roughly 1 m over 30 s.

**SAR.** Radar mounted on a cart outdoors. Twenty 1-second captures recorded
along a straight line, 4 cm between positions, giving a 0.8 m synthetic
aperture. Scene centre was about 24 m out.
