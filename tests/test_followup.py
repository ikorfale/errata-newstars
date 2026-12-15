import numpy as np
from astropy.table import Table
import pytest

from scripts.followup import fixed_fit, twins


def test_multiband_nightly_null_and_phase_recovery():
    rng = np.random.default_rng(405)
    nights = np.repeat(np.arange(80), 3)
    t = 2458000. + nights + rng.uniform(.1, .25, len(nights))
    band = rng.integers(1, 4, len(nights))
    err = np.full(len(t), .02)
    p = .2311
    mag = 15. + .7*band + rng.normal(0, .02, len(t))
    signal = .09*np.sin(2*np.pi*t/p)
    result = fixed_fit(t, mag+signal, err, band, nights, p, draws=500)
    assert abs(result["amplitude_mag"]-.09) < .008
    assert result["night_tail"] < .01
    assert min(result["omit_one_night_amplitude_range"]) > .08
    noise = fixed_fit(t, mag, err, band, nights, p, draws=500)
    assert noise["amplitude_mag"] < .01 and noise["night_tail"] > .01
    with pytest.raises(ValueError):
        fixed_fit(t, mag, err, band, np.ones(len(t)), p, draws=2)


def test_joint_scan_checks_beyond_initial_frequency_ceiling():
    rng = np.random.default_rng(421)
    curves = []
    for base in (16., 17.):
        t = 2458000 + np.arange(300) + rng.uniform(0, .3, 300)
        y = base + .04*np.cos(2*np.pi*t*20.4) + rng.normal(0, .01, len(t))
        curves.append(Table(dict(hjd=t, mag=y, magerr=np.full(len(t), .01))))
    ranked = twins(curves, 1/(20.4-1/.99726958))
    assert abs(1/ranked[0]["period"]-20.4) < .0002
    assert ranked[0]["shift"] == 1
