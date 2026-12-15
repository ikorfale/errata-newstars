import numpy as np
from astropy.table import Table
from newstars.ensemble import differential, locked_snr


def curve(t, y, band):
    return Table(dict(hjd=t, mag=y, magerr=np.full(len(t), .01),
                      expid=np.arange(len(t)), filtercode=[band]*len(t),
                      field=np.ones(len(t)), ccdid=np.ones(len(t)), qid=np.ones(len(t))))


def test_exposure_correction_preserves_star_and_removes_common_mode():
    t = np.arange(200)
    common = .02*np.cos(t/5)
    signal = .03*np.sin(t/7)
    stars = {(i, "zr"): curve(t, 15+i+common, "zr") for i in range(6)}
    stars[0, "zr"]["mag"] += signal
    stars[6, "zr"] = curve(t, 17+common, "zr")
    stars[6, "zr"]["qid"] += 1
    corrected = differential(stars)
    for i in range(6):
        y = corrected[i, "zr"]["mag"]
        expected = signal if i == 0 else .0*t
        np.testing.assert_allclose(y-y.mean(), expected-expected.mean(), atol=1e-12)
    assert len(corrected[6, "zr"]) == 0


def test_other_band_requires_same_phase_without_period_search():
    rng = np.random.default_rng(13)
    t = rng.uniform(0, 300, 500)
    p = .431
    wave = lambda t: .03*np.sin(2*np.pi*t/p)
    first = curve(t, 15+wave(t)+rng.normal(0,.01,len(t)), "zr")
    t = rng.uniform(100,400,300)
    noise = 16+rng.normal(0,.01,len(t))
    for sign, passes in [(1,True),(-1,False),(0,False)]:
        second = curve(t, noise+sign*wave(t), "zg")
        assert (locked_snr(first, second, p) >= 4) == passes


def test_own_measurements_cannot_supply_missing_reference():
    t = np.arange(8)
    curves = {(i, "zg"): curve(t, 15. + .001*t, "zg") for i in range(5)}
    curves[0, "zg"].add_row(curves[0, "zg"][0])
    curves[5, "zg"] = curve(t, 15.+t, "zg")  # too variable to be a reference
    out = differential(curves)
    assert len(out[0, "zg"]) == len(out[1, "zg"]) == 0
    assert len(out[5, "zg"]) == 8
    np.testing.assert_allclose(np.diff(out[5, "zg"]["mag"]), .999)


def test_bright_outliers_lose_leverage_eclipses_stay():
    from newstars.ensemble import robust_curve
    c = curve(np.arange(100), np.r_[14., 14.98, np.full(97, 15.), 16.], "zr")
    c["magerr"][:2] = .0001
    out = robust_curve(c)
    assert len(out) == 99 and min(out["magerr"]) == .01
    assert max(out["mag"]) == 16. and len(c) == 100


def test_phase_stability_and_degenerate_fit():
    from newstars.ensemble import time_replication, wave
    t = np.linspace(0, 120, 300)
    y = .1*np.cos(2*np.pi*t/1.23)
    assert time_replication(curve(t, 15+y, "zg"), 1.23) > 5
    y[t > 60] *= -1
    assert time_replication(curve(t, 15+y, "zg"), 1.23) < 0
    assert np.isnan(wave(curve(np.zeros(300), 15+y, "zg"), 1.23).snr)


def test_correction_audit_compares_only_shared_epochs():
    from scripts.calibration_audit import compare
    t = np.arange(160)
    p = 7.25
    zp = .02*np.cos(2*np.pi*t/p)
    stars = {(i, "zr"): curve(t, 15+i+zp, "zr") for i in range(6)}
    # Five other references on the first 120 dates, only four afterwards.
    stars[5, "zr"] = stars[5, "zr"][:120]
    stars[0, "zr"]["mag"][120:] += .03
    summary, rows = compare(stars, {0: ("synthetic", p)})
    assert rows[0]["common_epochs"] == 120
    np.testing.assert_allclose(rows[0]["raw_mmag"], 20., atol=1e-10)
    assert rows[0]["correction_only_mmag"] < 1e-10
    assert summary["all"]["lower_scatter"] == 6
    assert "raw_index" not in stars[0, "zr"].colnames
