import numpy as np
import pytest

from scripts.tess_v2 import sector_grid


def test_tess_stack_compares_powers_across_different_integration_times():
    rng = np.random.default_rng(214)
    period = .049
    for seconds in (1800, 600, 200):
        dt = seconds / 86400.
        t = np.arange(0, 24, dt)
        expected = .15 * np.sinc(dt / period)
        y = expected * np.sin(2*np.pi*t/period) + rng.normal(0, .2, t.size)
        part = (t, y, np.ones((t.size, 1)) / np.sqrt(t.size), 1)
        stats, power = sector_grid(part, period)
        assert np.argmax(power) == 18
        assert stats["amplitude_e_per_s"] == pytest.approx(expected, abs=.025)
        assert stats["boxcar_response"] == pytest.approx(expected/.15)
        assert stats["controls_ge"] == 0
        assert np.median(np.delete(power, 18)) == pytest.approx(1)
        with pytest.raises(ValueError, match="Nyquist"):
            sector_grid(part, 1.5 * dt)
