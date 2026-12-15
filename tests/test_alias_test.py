import numpy as np
import pytest

from scripts.alias_test import compare, shape


def sample():
    rng = np.random.default_rng(4563)
    night = np.repeat(np.arange(180), 4)
    band = np.tile(["g", "r", "g", "r"], len(night)//4)
    t = 2457000 + night + rng.uniform(.1, .4, size=len(night))
    noise = rng.normal(size=len(night))*.03 + rng.normal(size=180)[night]*.04
    y = 17 + .8*(band == "r") + noise + .12*np.sin(2*np.pi*t*20.423)
    return t, y, np.full_like(t, .05), band, night


def test_joint_night_comparison_and_harmonics():
    t, y, err, band, night = sample()
    periods = [1/19.423, 1/20.423, 1/21.423]
    data = t, y, err, band, night
    fits = compare(*data, periods, split=True, draws=399)
    assert fits["nights"] == 180 and fits["dof"] == len(t)-6
    assert [s["alias_tail"] for s in fits["trials"]] == [.0025, 1, .0025]
    assert fits["trials"][1]["delta_to_best"] == 0
    assert all(r["fit_chi2"]+r["gain_chi2"] == pytest.approx(fits["null_chi2"])
               for r in fits["trials"])
    for harmonic, key in [(2, "twice_frequency"), (.5, "half_frequency")]:
        signal = .04*np.cos(2*np.pi*t*harmonic/periods[1])
        extra = shape(t, y+signal, err, band, night, periods[1], draws=399)
        assert extra[key]["night_tail"] == .0025


def test_same_nightly_sampling_cannot_break_an_exact_daily_alias():
    t, y, err, band, night = sample()
    t = 2457000. + night
    result = compare(t, y, err, band, night, [1/20.423, 1/21.423], draws=199)
    assert all(r["delta_to_best"] < 1e-6 for r in result["trials"])
    with pytest.raises(ValueError):
        compare(t, y, err*0, band, night, [.05, .06])
