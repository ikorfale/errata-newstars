import numpy as np
import pytest

from scripts.tess_check import evaluate, prepare


def test_cutout_recovers_a_target_signal_despite_common_sky_and_artifacts():
    rng = np.random.default_rng(13)
    parts = []
    for start in (3200., 3227.):
        t = start + np.arange(2400)/100.
        common = 200 + 23*np.cos(2*np.pi*t/.67)
        pixels = common[:, None, None] + rng.normal(0, .2, (len(t), 7, 7))
        pixels[:, 3, 3] += 1.5*np.sin(2*np.pi*t/.928)
        pixels[4, 3, 3] += 100
        pixels[8, 6, 6] = np.nan
        part = prepare(t, pixels, (3., 3.))
        assert len(part[0]) == len(t)-2
        parts.append(part)
    fit = evaluate(parts, .928)
    assert fit["amplitude_e_per_s"] == pytest.approx(1.5, abs=.04)
    assert fit["nearby_at_least_as_large"] == 0
    assert evaluate(parts, .67)["amplitude_e_per_s"] < .06
    assert evaluate(parts, 13.)["status"] == "outside detrended band"


def test_bad_aperture_is_not_a_non_detection():
    with pytest.raises(ValueError, match="outside the cutout"):
        prepare(np.arange(10), np.zeros((10, 7, 7)), (30., 3.))
