import pytest

from scripts.observer_v2 import noise_budget, simulate


def test_white_noise_budget_scales_with_exposure():
    short = noise_budget(20., read_e=0., floor_mag=0.)
    long = noise_budget(20., read_e=0., floor_mag=0., exposure_s=400.)
    assert long["source_e"] == pytest.approx(4*short["source_e"])
    assert long["sigma_mag"] == pytest.approx(short["sigma_mag"]/2)
    assert noise_budget(21.)["sigma_mag"] > noise_budget(20.)["sigma_mag"]


def test_night_resolves_strong_sinusoids_but_not_noise():
    p = [1/19.4, 1/20.4, 1/21.4]
    result = simulate(p, 6, .12, .02, draws=300)
    assert result["visits"] == 180
    assert result["worst_fraction_margin_25"] == 1
    assert result["results"][1]["nearest_drift_cycles"] == pytest.approx(.25)
    noise = simulate(p, 6, 0., .02, red_mag=.03, draws=300)
    assert noise["worst_fraction_margin_9"] < .01
    # Under pure noise the middle template is correlated with both neighbours.
    # Averaging over the three true labels should still give chance performance.
    assert 250 < sum(row["correct"] for row in noise["results"]) < 350
