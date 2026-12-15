from io import BytesIO

from astropy.table import Table
import numpy as np
import pytest

from scripts import ztf_archive as archive


class Chunks(BytesIO):
    def read(self, n):
        return super().read(min(n, 23))


def test_bulk_text_extraction_crosses_chunks_and_checks_epoch_counts():
    text = (b"# 11 1 1 817 5 149.0 60.0\n  58202.28114 18.200 0.120 -0.1 0\n"
            b"# 21 2 1 817 9 149.83675 60.06978\n  58202.28114 20.227 0.151 -0.1 0\n"
            b"  58205.28114 20.275 0.152 -0.1 32768\n"
            b"# 22 1 2 817 9 149.83674 60.06978\n  58205.22354 20.101 0.162 -0.1 0\n")
    g, r = archive.text_curves(Chunks(text))
    assert g["oid"] == 21 and g["flags"] == [0, 32768]
    assert r["band"] == "zr" and r["mag"] == [20.101]
    with pytest.raises(ValueError, match="epoch count"):
        archive.text_curves(Chunks(text.replace(b"21 2 1", b"21 3 1")))


def test_low_precision_archive_requires_unique_matching_magnitudes():
    # Both exposures have the same rounded HMJD in DR5.
    dates = np.array([58000.0002, 58000.0015])
    c = dict(oid=7, field=817, band="zg", hmjd=dates.astype(np.float32).tolist(),
             mag=[20.2, 20.3], magerr=[.1]*2, flags=[0, 0], low_precision=True)
    latest = Table(dict(hjd=dates+2400000.5, mag=[20.3, 20.2], catflags=[0, 32768],
                        expid=[201, 202], field=[817]*2, filtercode=["zg"]*2))
    summary, rejected = archive.compare_curve(c, latest, 5)
    assert summary["matched"] == 2 and rejected == {202}
    with pytest.raises(ValueError, match="ambiguous"):
        archive.compare_curve({**c, "mag": [20.2]*2}, latest, 5)
    with pytest.raises(ValueError, match="ambiguous"):
        archive.compare_curve({**c, "low_precision": False}, latest, 10)


def test_dr1_offset_and_offline_missing_extract(monkeypatch, tmp_path):
    c = dict(oid=7, field=817, band="zg", hmjd=[58000.], mag=[20.2], magerr=[.1],
             flags=[0], low_precision=False)
    latest = Table(dict(hjd=[2458000.5+15/86400], mag=[20.175], catflags=[0], exptime=[30],
                        expid=[201], field=[817], filtercode=["zg"]))
    info, _ = archive.compare_curve(c, latest, 1)
    assert info["max_abs_time_residual_seconds"] < .001
    with pytest.raises(ValueError, match="ambiguous"):
        archive.compare_curve(c, latest, 3)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("NEWSTARS_CACHE_ONLY", "1")
    with pytest.raises(FileNotFoundError):
        archive.extract("https://example.invalid/test.tar.gz")


def test_archive_directories_and_target_cache(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    listing = tmp_path/"index"
    listing.write_text('<a href="field000123_ra144to150_dec58to62.tar.gz">in</a>'
                       '<a href="field000456_ra144to150_dec68to72.tar.gz">out</a>')
    monkeypatch.setattr(archive.cache, "download", lambda *a, **k: listing)
    url, = archive.sources(2)
    assert "field000123_" in url
    assert list(archive.sources(7))[0].endswith("/field0817/ztf_000817_zg_c03_q2_dr7.parquet")
    assert list(archive.sources(8))[0].endswith("/field000817/ztf_000817_zg_c03_q2_dr8.parquet")
    monkeypatch.delenv("NEWSTARS_CACHE_ONLY", raising=False)
    monkeypatch.setattr(archive, "download_text", lambda u: {"curves": [{"oid": 1}]})
    result = archive.extract(url)
    monkeypatch.setenv("NEWSTARS_CACHE_ONLY", "1")
    monkeypatch.setattr(archive, "download_text", lambda u: pytest.fail("unexpected network access"))
    assert result == archive.extract(url) == {"url": url, "curves": [{"oid": 1}]}
