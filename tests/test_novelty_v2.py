import json
from types import SimpleNamespace

import pytest
import requests

from scripts import novelty_v2 as n


def test_cone_uses_sky_angle_and_fails_closed():
    rows = [{"ra": n.RA+8/3600, "dec": n.DEC}]
    assert n.cone(rows)[0]["arcsec"] == pytest.approx(3.992, abs=.01)
    for dec in (n.DEC+6/3600, float("nan")):
        with pytest.raises(ValueError):
            n.cone([{"ra": n.RA, "dec": dec}])


def test_cached_failure_is_unknown_and_missing_input_stops_replay(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("NEWSTARS_CACHE_ONLY", raising=False)
    monkeypatch.setenv("NEWSTARS_ATTEMPTS", "1")
    monkeypatch.setattr(n.time, "sleep", lambda s: None)

    def fail(url):
        raise requests.ConnectionError("test")

    monkeypatch.setattr(n.cache, "_get", fail)
    result = n.checked(n.GAIA, {}, n.vsx)
    assert result["status"] == "unknown" and "data" not in result
    monkeypatch.setenv("NEWSTARS_CACHE_ONLY", "1")
    monkeypatch.setattr(n.cache, "_get", lambda u: pytest.fail("network request"))
    assert n.checked(n.GAIA, {}, n.vsx) == result
    with pytest.raises(FileNotFoundError):
        n.checked(n.GAIA, {"missing": 1}, n.vsx)


def test_failed_json_services_differ_from_empty_cones(tmp_path):
    p = tmp_path/"response"
    p.write_text('{"VSXObjects":[]}')
    assert n.vsx(p) == []
    p.write_text('{"status":"FAILED","data":[]}')
    with pytest.raises(KeyError):
        n.vsx(p)
    with pytest.raises(ValueError):
        n.galex(p)
    data = dict(status="COMPLETE", data=[], fields=[{"name": k} for k in ("ra", "dec", "nuv_mag")],
                paging={"rowsTotal": 1})
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        n.galex(p)
    data["paging"]["rowsTotal"] = 0
    p.write_text(json.dumps(data))
    assert n.galex(p) == []


def test_catalogue_xml_treats_missing_table_or_overflow_as_failure(tmp_path):
    p = tmp_path/"table.xml"
    xml = ('<VOTABLE version="1.3"><RESOURCE><INFO name="QUERY_STATUS" value="OK"/>'
           '<TABLE name="cat"><FIELD name="_RAJ2000" datatype="double"/>'
           '<FIELD name="_DEJ2000" datatype="double"/></TABLE></RESOURCE></VOTABLE>')
    p.write_text(xml)
    assert n.votables(p, ["cat"])["cat"]["rows"] == []
    with pytest.raises(ValueError):
        n.votables(p, ["cat", "absent"])
    p.write_text(xml.replace("OK", "OVERFLOW"))
    with pytest.raises(ValueError):
        n.votables(p, ["cat"])


def test_gaia_null_outer_join_and_truncated_ids(tmp_path):
    p = tmp_path/"join.csv"
    tables = ["gaiadr3.vari_agn", "gaiadr3.vari_rrlyrae"]
    header = "source_id,vari_agn,vari_rrlyrae\n"
    p.write_text(header+"10,,\n11,11,\n11,11,\n")
    assert n.joined_ids(p, tables, ["10", "11"]) == {"vari_agn": ["11"], "vari_rrlyrae": []}
    for contents in (header, header+"10,,\n", header+"10,,\n11,10,\n", header+"10,,\n11,"):
        p.write_text(contents)
        with pytest.raises(ValueError):
            n.joined_ids(p, tables, ["10", "11"])


def test_ofek_shortlist_requires_complete_table(monkeypatch):
    row = f" {n.RA:.5f} {n.DEC:.5f} g 18.36\n"
    table = " 10.00000 30.00000 r 13.2\n"*7 + row + "Table 5. List of selected short-period"
    monkeypatch.setattr(n.subprocess, "run", lambda *args, **kw: SimpleNamespace(stdout=table))
    assert n.ofek_shortlist("paper.pdf")["within_radius"] == 1
    table = table.replace(row, "")
    with pytest.raises(ValueError):
        n.ofek_shortlist("paper.pdf")


def test_colour_and_motion_errors_include_covariance():
    gaia = dict(pmra=3, pmdec=4, pmra_error=1, pmdec_error=1, pmra_pmdec_corr=-.5,
                phot_bp_mean_flux_over_error=10, phot_rp_mean_flux_over_error=10)
    clean = dict(clean="1", objID="12", umag=20, gmag=19, rmag=18.8,
                 e_umag=.04, e_gmag=.03, e_rmag=.02)
    r = n.diagnostics(gaia, [{"clean": "0"}, clean])
    assert r["pm_mas_yr"] == 5
    assert r["pm_error_mas_yr"] == pytest.approx(13**.5/5)
    assert r["bp_rp_error_mag"] == pytest.approx(.15355, abs=.0001)
    assert r["u_g"] == 1 and r["u_g_error"] == pytest.approx(.05)
    assert "u_g" not in n.diagnostics(gaia, [clean, clean])


def test_ps1_rejects_isolated_detections_and_ambiguous_matches():
    row = dict(objID="180081498367614469", nDetections="61", arcsec=.1, gMeanPSFMag="20.47",
               rMeanPSFMag="20.46", gMeanPSFMagErr=".03", rMeanPSFMagErr=".04")
    once = dict(row, nDetections="1", arcsec=.02)
    assert n.ps1_target([once]) is None
    assert n.ps1_target([row, row]) is None
    match = n.ps1_target([row, once, dict(row, arcsec=3)])
    assert match["objID"] == row["objID"]
    assert match["g_r"] == pytest.approx(.01)
    assert match["g_r_error"] == pytest.approx(.05)


def test_sdss_empty_table_requires_expected_schema(tmp_path):
    p = tmp_path/"sdss.csv"
    p.write_text("#Table1\nsdss_id,ra,dec\n")
    assert n.csv_rows(p, "sdss_id,ra,dec") == []
    p.write_text("#Table1\nERROR\n")
    with pytest.raises(ValueError):
        n.csv_rows(p, "sdss_id,ra,dec")
