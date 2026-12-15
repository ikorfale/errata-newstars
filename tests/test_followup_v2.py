"""Offline selection and timing tests for the additional follow-up."""
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
import pytest

from scripts.followup import photometry
from scripts.followup_v2 import ps1_data, ptf_data
from scripts.alias_test import compare


def test_ptf_good_calibrated_counterpart_and_unique_images():
    table = Table(dict(ra=[40., 40., 40., 40., 40.01], dec=np.zeros(5),
                       fid=[1, 2, 1, 1, 2], pid=np.arange(5), nid=np.arange(5),
                       hmjd=np.arange(5)+56000., mag_autocorr=np.full(5, 17.),
                       magerr_auto=np.full(5, .1), photcalflag=[1, 1, 1, 0, 1],
                       goodflag=[1, 1, 0, 1, 1], qaflags=np.zeros(5), oid=np.arange(5)))
    pos = SkyCoord(40., 0., unit="deg")
    data, meta = ptf_data(table, pos)
    assert meta["used"] == 2 and data[3].tolist() == ["g", "R"]
    np.testing.assert_array_equal(data[0], [2456000.5, 2456001.5])
    table["pid"][1] = 0
    with pytest.raises(ValueError, match="Duplicate"):
        ptf_data(table, pos)


def test_ps1_tai_midpoints_across_a_leap_second():
    det = Table(dict(ra=[40., 40.], dec=[0., 0.], infoFlag=[0, 0], psfQfPerfect=[1., 1.],
                     psfFlux=[20., 20.], psfFluxErr=[1., 1.], obsTime=[55600.5, 56500.5],
                     filterID=[1, 2]))
    pos = SkyCoord(40., 0., unit="deg")
    shifted = ps1_data(det, pos)[0]
    # Heliocentric correction also changes slightly over the leap-second offset.
    np.testing.assert_allclose((photometry(det, pos)[0]-shifted)*86400, [34, 35], atol=.005)


def test_different_fields_share_amplitudes_but_have_separate_zeropoints():
    rng = np.random.default_rng(114)
    t = 2458000. + rng.uniform(0, 500., 300)
    group = rng.integers(0, 4, size=len(t))
    band = group % 2
    mag = 15 + 2*group + (.12-.05*band)*np.sin(2*np.pi*t*20.4)
    r = compare(t, mag, np.full_like(mag, .01), band, np.floor(t), [1/20.4, 1/19.4],
                split=True, groups=group, draws=29)
    assert r["dof"] == len(t)-8 and r["trials"][0]["fit_chi2"] < 1e-7
    assert r["trials"][0]["amplitudes"]["0"]["semi_mag"] == pytest.approx(.12)
    assert r["trials"][0]["amplitudes"]["1"]["semi_mag"] == pytest.approx(.07)


def test_sx_phe_predictions_are_conditional_on_period_and_apparent_magnitude():
    from scripts.followup_v2 import sx_phe
    r = sx_phe([.05], 20., 2., 30.)["trials"][0]
    assert r["predicted_g_minus_r"] == pytest.approx(.02065, abs=.0001)
    assert r["absolute_g"] == pytest.approx(3.009, abs=.001)
    assert r["z_kpc"] == pytest.approx(.5*r["kpc"])
    assert r["transverse_km_s"] == pytest.approx(9.48094*r["kpc"])


def test_fold_plot_preserves_the_wave_across_groups_and_skips_empty_bins():
    from scripts.folds_v2 import binned
    phase = np.array([0., .25, .50, 0., .25, .50])
    group = np.array([1, 1, 1, 2, 2, 2])
    y = 10*group + .2*np.cos(2*np.pi*phase)
    data = binned(2450000.+phase, y, np.full(6, .1), group, 1.,
                  dict(semi_mag=.2, phase_rad=0.))
    np.testing.assert_allclose(data[1], [.2, 0., -.2], atol=1.e-12)
    np.testing.assert_allclose(data[2], .1/np.sqrt(2))
