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
