import numpy as np
import pytest
from astropy.table import Table

from newstars import ensemble, screen, ztf


def stars(p=.43, g_scale=1., peers=10):
    """Two cadences, common zero point, one star at matching sky positions."""
    rng = np.random.default_rng(415)
    curves = {}
    for band, amplitude in (("zr", .06), ("zg", .06*g_scale)):
        t = np.sort(rng.uniform(0, 500, 360))
        zp = .02*np.sin(2*np.pi*t/.99727)
        for i in range(peers+1):
            y = 16 + zp + rng.normal(0, .006, len(t))
            if not i:
                y += amplitude*np.cos(2*np.pi*t/p)
            curves[100*i+(band == "zg"), band] = Table(dict(
                hjd=2458100+t, mag=y, magerr=np.full(len(t), .01),
                ra=np.full(len(t), 20+i*.002), dec=np.zeros(len(t)),
                expid=np.arange(len(t)), field=np.ones(len(t)), ccdid=np.ones(len(t)),
                qid=np.ones(len(t)), filtercode=[band]*len(t)))
    return curves


@pytest.mark.parametrize("scale,expected", [(1., "passed"), (0., "no replication"),
                                            (-1., "no replication"), (.15, "weak counterpart")])
def test_cross_band_recovery_and_weak_or_opposite_signal(scale, expected):
    field = screen.Field(stars(g_scale=scale))
    key = (0, "zr")
    data = field.assess(key, screen.blind_fit(field.curves[key]))
    assert data["controls"] == 10
    assert data["status"] == expected
    assert screen.harmonic_error(data["period"], .43) < .001


def test_controls_reject_shared_signal_and_exclude_self_and_wrong_detector():
    raw = stars()
    for (oid, band), c in raw.items():
        if oid > 0 and band == "zr":
            c["mag"] += .08*np.cos(2*np.pi*(c["hjd"]-2458100)/.43)
    raw[100, "zr"]["ccdid"] += 1
    raw[200, "zr"]["ra"] = 20.00001
    field = screen.Field(raw, calibrate=False)
    data = field.assess((0, "zr"), screen.blind_fit(field.curves[0, "zr"]))
    assert data["controls"] == 8 and data["at_least_as_large"] == 8
    assert data["status"] == "common in controls"


def test_single_band_requires_strong_phase_stability():
    raw = {k: c for k, c in stars().items() if k[1] == "zr"}
    field = screen.Field(raw)
    row = field.assess((0, "zr"), screen.blind_fit(field.curves[0, "zr"]))
    assert row["status"] == "passed"
    assert screen.decision(dict(row, power=.2)) == "unconfirmed single band"
    assert screen.decision(dict(row, time_snr=-4)) == "unstable phase"


def test_flagged_true_signal_and_slow_drift():
    field = screen.Field(stars(p=.47609))
    key = (0, "zr")
    data = field.assess(key, screen.blind_fit(field.curves[key]))
    assert data["aliases"] and data["status"] == "passed"
    c = field.curves[key].copy()
    t = np.arange(len(c))
    # Seasonal shifts in observing hour plus night-to-night timing jitter.
    c["hjd"] = 2458000 + t + .1*np.sin(2*np.pi*t/180) + np.random.default_rng(15).uniform(-.05, .05, len(t))
    c["mag"] = 16 + .1*np.sin(2*np.pi*t/180)
    a = ensemble.wave(c, 1.)
    assert a.snr > 10 and ensemble.local_snr(c, 1., a.phase) < 6


def test_retry_and_no_catalogue_leakage():
    raw = stars()
    # Inject a rejected daily nomination ahead of a true two-band signal.
    field = screen.Field({k: c for k, c in raw.items() if k[0] < 2}, calibrate=False)
    for c in field.curves.values():
        c["mag"] = 15 + .2*np.sin(2*np.pi*c["hjd"]/.43)
    bad = screen.period.Result(1., 1., .5, 1e-30, False, "daily")
    rows = field.screen(fit_curve=lambda c: bad)
    assert all(r["status"] == "passed" and abs(r["retry_period"]/.43-1) < .001 for r in rows)
    vsx = [dict(Name="real", Type="EA", Period=.86, _RAJ2000=20., _DEJ2000=0.)]
    assert next(screen.recall(rows, vsx))["recovered"]
    rows[0].update(status="below significance")
    rows[1].update(period=.431)
    assert not next(screen.recall(rows, vsx))["recovered"]


def test_catalogue_errors_are_not_candidates(monkeypatch):
    def unavailable(*args):
        raise RuntimeError("offline")
    monkeypatch.setattr(screen.xmatch, "crossmatch", unavailable)
    assert screen.classify(dict(ra=5, dec=3))["classification"] == "catalogue unavailable"


def test_mosaic_deduplicates_and_requires_equal_cones(monkeypatch):
    raw = stars()[0, "zr"]
    raw["oid"] = np.full(len(raw), 1)
    raw["catflags"] = np.zeros(len(raw), int)
    monkeypatch.setattr(ztf, "is_cached", lambda *args: True)
    monkeypatch.setattr(ztf, "read_cone", lambda *args: raw)
    n, curves, missed = ztf.fetch_field(20, 0, .75, 80, .75, extra_tiles=[(20.001, 0.)])
    assert (n, len(curves), missed) == (1, 1, [])
    with pytest.raises(ValueError):
        ztf.fetch_field(20, 0, 2, 80, .75, extra_tiles=[(20.001, 0.)])
