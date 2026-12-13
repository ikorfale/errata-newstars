from newstars import ztf


def test_clean_before_counting(tmp_path, monkeypatch):
    path = tmp_path / "curve.csv"
    header = "oid,filtercode,ra,dec,hjd,mag,magerr,catflags\n"
    good = "42,zr,100,1,2458000,16,.02,0\n"
    flagged = good.rstrip()[:-1]+"1\n"
    path.write_text(header + good*80 + flagged + good.replace("zr", "zg")*79 + flagged.replace("zr", "zg"))
    monkeypatch.setattr(ztf, "download", lambda *args, **kwargs: path)
    curves = ztf.fetch(100, 1, 3)
    assert list(curves) == [(42, "zr")]
    assert len(curves[42, "zr"]) == 80


def test_field_budget_skips_uncached_tiles_but_reads_cached(monkeypatch):
    from astropy.table import Table
    calls = []
    empty = Table(names=("oid", "filtercode", "ra", "dec", "hjd", "mag", "magerr", "catflags"),
                  dtype=(int, str, float, float, float, float, float, int))
    monkeypatch.setenv("NEWSTARS_FIELD_BUDGET", "-1")
    plan = list(ztf.tiles(ztf.SkyCoord(100, 1, unit="deg"), 3., 1.))
    first = plan[0][0]
    monkeypatch.setattr(ztf, "is_cached", lambda ra, dec, r: abs(ra - first.ra.deg) < 1e-9 and abs(dec - first.dec.deg) < 1e-9)
    monkeypatch.setattr(ztf, "read_cone", lambda ra, dec, r: calls.append((ra, dec)) or empty)
    n, curves, missed = ztf.fetch_field(100, 1, 3., 80, 1.)
    assert len(calls) == 1 and len(missed) == len(plan) - 1


def test_slow_trickle_hits_total_deadline(monkeypatch):
    import time, pytest
    from newstars import cache

    class Slow:
        def __enter__(self): return self
        def __exit__(self, *a): pass
        def raise_for_status(self): pass
        def iter_content(self, n):
            while True:
                time.sleep(0.02)
                yield b"x"
    monkeypatch.setenv("NEWSTARS_TOTAL_TIMEOUT", "0.1")
    monkeypatch.setattr(cache.requests, "get", lambda *a, **k: Slow())
    with pytest.raises(cache.Deadline):
        cache._get("http://example.invalid/")
