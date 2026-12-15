from types import SimpleNamespace

import numpy as np
import pytest

from newstars import seasonal


def signal(seed, scale=1., evolving=True):
    rng = np.random.default_rng(seed)
    year = np.repeat(np.arange(6), 100)
    t = 365.25*year + rng.uniform(30., 240., len(year))
    t[0] = 0.
    phase = np.array([.1, .8, .6, 1., -.2, -.4])[year] if evolving else 0.
    y = 15 + .2*(year % 2) + scale*.06*np.cos(2*np.pi*t/3.75 + phase)
    return dict(hjd=t+2458000., mag=y+rng.normal(0, .003, len(t)), magerr=np.full(len(y), .003))


def test_changing_phase_transfers_to_different_epochs():
    fit = seasonal.estimate(signal(1), signal(2, .7), 3.754)
    assert fit["choice"] == "seasonal"
    assert abs(fit["trial_ls_period"]-3.75) < .001
    assert fit["seasonal_scale"] == pytest.approx(.7, abs=.02)
    assert fit["seasonal_snr"] > fit["fixed_snr"]


@pytest.mark.parametrize("scale", [-1., 0., .1])
def test_failed_transfer_retains_original_period(scale):
    fit = seasonal.estimate(signal(1), signal(2, scale), 3.754)
    assert fit["delta_bic"] > 10 and fit["choice"] == "no transfer improvement"


def test_yearly_offsets_alone_do_not_require_evolving_phase():
    fit = seasonal.estimate(signal(1, evolving=False), signal(2, evolving=False), 3.75)
    assert fit["choice"] == "coherent fit sufficient"


def test_no_extrapolation_or_boundary_solutions():
    a, b = signal(1), signal(2)
    assert seasonal.estimate(a, b, 3.77)["choice"] == "no interior fit"
    b["hjd"] += 10*365.25
    assert seasonal.estimate(a, b, 3.75)["choice"] == "too few shared years"


def test_only_accepted_curves_can_change_and_doubling_survives():
    field = SimpleNamespace(curves={(1, "zr"): signal(1), (2, "zg"): signal(2)},
                            rows={(1, "zr"): dict(status="passed", other_oid=2, period=7.508,
                                                  ls_period=3.754, doubled=True),
                                  (2, "zg"): dict(status="no replication")})
    after, rejected = seasonal.refine(field)
    assert after["period"] == pytest.approx(7.5, abs=.002)
    assert field.rows[1, "zr"]["period"] == after["original_period"] == 7.508
    assert rejected == field.rows[2, "zg"]
