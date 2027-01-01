import numpy as np
import pytest

from radar import config, dsp


def synth_tone(freq_hz, duration_s=2.0, amplitude=1.0):
    t = np.arange(0, duration_s, 1.0 / config.SAMPLE_RATE_HZ)
    return (amplitude * np.exp(2j * np.pi * freq_hz * t)).astype(np.complex64)


class TestRangeEquation:
    def test_minimum_range_matches_documented_value(self):
        """80 Hz is the DC notch cutoff, which sets the 0.96 m minimum range.

        This pins REAL_SAMPLE_CORRECTION. Dropping it halves every reported
        distance, which still looks like a plausible result.
        """
        assert dsp.beat_freq_to_range(80.0) == pytest.approx(0.96, abs=1e-9)

    def test_range_is_linear_in_beat_frequency(self):
        assert dsp.beat_freq_to_range(200.0) == pytest.approx(
            2 * dsp.beat_freq_to_range(100.0))

    def test_round_trip(self):
        freqs = np.array([80.0, 333.0, 1000.0, 2500.0])
        assert np.allclose(dsp.range_to_beat_freq(dsp.beat_freq_to_range(freqs)),
                           freqs)

    def test_zero_beat_frequency_is_zero_range(self):
        assert dsp.beat_freq_to_range(0.0) == 0.0


class TestStft:
    def test_recovers_tone_frequency(self):
        power_db, freqs = dsp.stft_power_db(synth_tone(1000.0))
        peak = freqs[np.argmax(power_db.mean(axis=0))]
        bin_width = config.SAMPLE_RATE_HZ / config.FFT_SIZE
        assert abs(peak - 1000.0) < bin_width

    def test_shape_and_frequency_axis(self):
        signal = synth_tone(500.0, duration_s=1.0)
        power_db, freqs = dsp.stft_power_db(signal)
        hop = config.FFT_SIZE - config.OVERLAP
        assert power_db.shape == ((len(signal) - config.FFT_SIZE) // hop + 1,
                                  config.FFT_SIZE)
        assert len(freqs) == config.FFT_SIZE
        assert freqs[0] == pytest.approx(-config.SAMPLE_RATE_HZ / 2)

    def test_hann_window_suppresses_leakage(self):
        """Off-bin tones leak badly without a taper; that is why one is used."""
        off_bin = 1000.0 + 0.5 * config.SAMPLE_RATE_HZ / config.FFT_SIZE
        signal = synth_tone(off_bin)

        def far_sidelobe_level(windowed):
            power_db, freqs = dsp.stft_power_db(signal, window=windowed)
            spectrum = power_db.mean(axis=0)
            away = np.abs(freqs - off_bin) > 500
            return spectrum[away].max()

        assert far_sidelobe_level(True) < far_sidelobe_level(False) - 10


class TestClutterSuppression:
    def test_mean_removal_cancels_a_static_scene(self):
        static = np.tile(np.arange(64, dtype=float), (100, 1))
        assert np.allclose(dsp.remove_mean_clutter(static), 0.0)

    def test_mean_removal_preserves_a_transient(self):
        power = np.zeros((100, 64))
        power[50, 10] = 40.0
        assert dsp.remove_mean_clutter(power)[50, 10] > 39.0

    def test_dc_notch_suppresses_centre_bin(self):
        freqs = np.linspace(-10_000, 10_000, 64)
        power = np.full((20, 64), -60.0)
        centre = int(np.argmin(np.abs(freqs)))
        power[:, centre] = 20.0

        notched = dsp.notch_dc(power, freqs, n_bins=1)
        assert notched.shape == power.shape
        assert notched[:, centre].max() == pytest.approx(-60.0)

    def test_dc_notch_leaves_other_bins_untouched(self):
        freqs = np.linspace(-10_000, 10_000, 64)
        power = np.random.default_rng(0).normal(size=(20, 64))
        notched = dsp.notch_dc(power, freqs, n_bins=1)
        assert np.array_equal(notched[:, 40:], power[:, 40:])


class TestRidgeTracker:
    def _ramp(self, n_frames=200, n_bins=256, distractor_db=None,
              distractor_from=0):
        """A ridge sweeping upward in frequency, optionally with a louder
        stationary distractor appearing elsewhere in the band."""
        freqs = np.linspace(0, 5000, n_bins)
        power = np.full((n_frames, n_bins), -60.0)
        ridge_bins = np.linspace(20, 60, n_frames).astype(int)
        for i, b in enumerate(ridge_bins):
            power[i, b] = -20.0
        if distractor_db is not None:
            power[distractor_from:, 200] = distractor_db
        return power, freqs, freqs[ridge_bins]

    def _track(self, power, freqs):
        times = np.arange(power.shape[0], dtype=float)
        return dsp.track_ridge(power, freqs, times, 0, 5000,
                               threshold_db=6.0, max_search_bins=5)[1]

    def test_follows_the_ridge(self):
        power, freqs, expected = self._ramp()
        assert np.allclose(self._track(power, freqs), expected)

    def test_ignores_a_louder_distractor_appearing_later(self):
        """Once seeded, the windowed search keeps the tracker on the target
        even when something louder shows up elsewhere in the band. A plain
        per-frame argmax would jump to it."""
        power, freqs, expected = self._ramp(distractor_db=-5.0,
                                            distractor_from=50)
        assert np.allclose(self._track(power, freqs), expected)
        assert np.argmax(power[100]) == 200   # argmax really would fail here

    def test_seeding_locks_onto_whatever_is_loudest_in_the_first_frame(self):
        """Known limitation: seeding is a full-band argmax, so a distractor
        already present at t=0 captures the tracker for the whole run. The
        capture has to start with the target as the dominant return."""
        power, freqs, expected = self._ramp(distractor_db=-5.0,
                                            distractor_from=0)
        tracked = self._track(power, freqs)
        assert np.allclose(tracked, freqs[200])
        assert not np.allclose(tracked, expected)

    def test_returns_empty_when_nothing_clears_threshold(self):
        power = np.full((50, 128), -60.0)
        freqs = np.linspace(0, 5000, 128)
        times = np.arange(50, dtype=float)
        _, tracked, ranges = dsp.track_ridge(power, freqs, times, 0, 5000,
                                             threshold_db=6.0, max_search_bins=5)
        assert tracked.size == 0 and ranges.size == 0


class TestSmoothing:
    def test_removes_an_isolated_spike(self):
        ranges = np.full(300, 5.0)
        ranges[150] = 50.0
        smoothed = dsp.smooth_range_trace(ranges, avg_frames=25,
                                          lowpass_cutoff=0.05)
        assert smoothed.max() < 5.5

    def test_short_traces_pass_through(self):
        ranges = np.arange(5, dtype=float)
        assert np.array_equal(
            dsp.smooth_range_trace(ranges, 25, 0.05), ranges)
