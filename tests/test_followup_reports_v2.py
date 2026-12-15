"""The saved survey results must describe the same object and hypotheses."""
import csv
import json
from pathlib import Path

import pytest

ROOT = Path("results")
OUT = ROOT/"followup"
VERDICT = json.loads((ROOT/"verdicts.json").read_text())["817103200000099"]


def read(name):
    return json.loads((OUT/name).read_text())


def test_aliases_were_frozen_from_ztf_and_do_not_have_two_survey_support():
    v1 = json.loads((ROOT/VERDICT["previous_evidence"]).read_text())
    v2 = json.loads((ROOT/VERDICT["evidence"]).read_text())
    assert v1["oid"] == v2["oid"] == 817103200000099
    periods = sorted(t["period"] for t in v1["ztf_daily_comparison"][:3])
    assert v2["periods_days"] == periods
    for key, winner in (("ztf", 1), ("ps1", 0), ("crts", 2), ("ptf", 1)):
        rows = v2[key]["trials"]
        assert [row["period_days"] for row in rows] == periods
        assert rows[winner]["delta_to_best"] == 0
        if key in ("crts", "ptf"):
            assert all(row["alias_tail"] > .05 for row in rows)
    for run in [v2["ztf"], v2["ztf"]["deeper_images"], v2["ztf"]["no_robust_cleaning"]]:
        assert run["trials"][1]["delta_to_best"] == 0
    assert [r["period_days"] for r in v2["tess"]["stacked"]] == periods
    assert all(s["controls_ge"] > 0 for s in v2["tess"]["stacked"])
    assert len(v2["tess"]["sectors"]) == 5
    assert v2["gaia"]["id"] == VERDICT["gaia"]
    assert len(v2["gaia"]["neighbors"]) == 5
    assert v2["gaia"]["pm_mas_yr"] == pytest.approx(
        read("novelty_v2.json")["diagnostics"]["pm_mas_yr"], abs=.001)


def test_same_source_in_scope_and_no_double_counting():
    matches = read("scope_v2.json")["matches"]
    assert {m["filter"] for m in matches} == {"1", "2"}
    assert all(m["Gaia_EDR3___id"] == VERDICT["gaia"] and m["arcsec"] < .21
               and abs(m["minutes"]-70.53) < .001 for m in matches)
    with (OUT/"photometry_v2.csv").open() as f:
        exposures = list(csv.DictReader(f))
    assert len({e["expid"] for e in exposures}) == len(exposures)
    assert len(exposures) == read("817103200000099_v2.json")["ztf"]["before_clipping"]
    assert len(exposures) == read("photometry_v2.json")["ztf"]["usable"]
