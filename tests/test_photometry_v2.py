import json
from pathlib import Path

from astropy.table import Table
import numpy as np
import pytest
import requests

from scripts import photometry_v2 as phot


def test_latest_ztf_record_precedes_cleaning_and_old_epochs_survive():
    def curve(expid, flags):
        n = len(expid)
        return Table(dict(oid=[21]*n, expid=expid, hjd=np.array(expid)+2458000.,
                          mjd=np.array(expid)+57999.5, mag=[18.5]*n, magerr=[.1]*n,
                          filtercode=["zg"]*n, catflags=flags, ra=[phot.RA]*n,
                          dec=[phot.DEC]*n))
    old, new = curve([1, 2, 3], [0, 0, 0]), curve([2, 3, 4], [0, 16, 0])
    new["mag"][0] += .2
    c, info = phot.ztf_union({20: old, 24: new})
    assert list(c["expid"]) == [1, 2, 4]
    assert list(c["release"]) == [20, 24, 24]
    assert c["mag"][1] == pytest.approx(18.7)
    assert info["releases"][20]["absent_in_newer"] == 1
    assert info["clean_in_older_release_but_rejected_now"] == [dict(expid=3, latest_flags=16)]
    old["hjd"][1] += 1
    with pytest.raises(ValueError, match="Exposure ID"):
        phot.ztf_union({20: old, 24: new})


def test_css_single_source_quality_and_hjd():
    data = Table(dict(MasterID=[9]*5, MJD=55400.1+np.arange(5), FrameID=np.arange(5),
                      RA=[phot.RA]*5, Dec=[phot.DEC]*5, Mag=[18.]*5,
                      Magerr=[.1, .1, .1, 0., .1], FWHM=[1., -1., 2., 1., 1.],
                      exposure=[30]*5, Blend=[0, 0, 1, 0, 0], Flags=[0, 0, 0, 0, 1]))
    c, info = phot.css_curve(data)
    assert info["raw"] == 5 and info["usable"] == 1 and info["nights"] == 1
    assert 0 < abs(c["hjd"][0] - (c["mjd"][0]+2400000.5)) < .006
    data["MasterID"][1] = 10
    with pytest.raises(ValueError, match="one Catalina"):
        phot.css_curve(data)


def test_css_link_requires_real_survey_download():
    page = "Photcat DB query <a href=http://nunuku.caltech.edu/DataRelease/upload/result_web_fileABC.csv>"
    assert phot.css_result_url(page).endswith("ABC.csv")
    for invalid in (page.replace("nunuku.caltech.edu", "example.org"), "Service failure"):
        with pytest.raises(ValueError):
            phot.css_result_url(invalid)


def test_offline_replays_failure_but_missing_record_is_an_error(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("NEWSTARS_CACHE_ONLY", raising=False)
    url = "https://example.invalid/"
    calls = []

    def unavailable(*args, **kwargs):
        calls.append(args)
        raise requests.ConnectTimeout()

    monkeypatch.setattr(requests, "post", unavailable)
    path, meta = phot.fetch(url, payload={"position": 1})
    assert path is None and meta["failure"] == "ConnectTimeout"
    monkeypatch.setenv("NEWSTARS_CACHE_ONLY", "1")
    assert phot.fetch(url, payload={"position": 1}) == (None, meta)
    with pytest.raises(FileNotFoundError):
        phot.fetch(url, payload={"position": 2})
    assert len(calls) == 1


def test_saved_epochs_and_availability_consistent():
    base = Path("results/followup")
    report = json.loads((base/"photometry_v2.json").read_text())
    for name, file in [("ztf", "photometry_v2.csv"), ("crts", "photometry_v2_crts.csv")]:
        c = Table.read(base/file, format="ascii.csv")
        assert len(c) == len(set(c["expid"])) == report[name]["usable"]
        assert np.all(c["magerr"] > 0)
    assert report["asas_sn_sky_patrol_v2"]["status"] == "unknown"
    assert report["asas_sn_osu_photometry_database"]["rows"] == 0
    archive = json.loads((base/"photometry_v2_archive.json").read_text())
    assert {f["release"] for f in archive["files"]} == set(range(1, 20))
    curves = [c for f in archive["files"] for c in f["curves"]]
    assert len(curves) == 69 and sum(c["clean"] for c in curves) == 9371
    assert all(c["matched"] == c["clean"] for c in curves)
    assert archive["additional_clean_epochs"] == 0
