"""Regression checks on the committed blind runs. No survey cache required."""
import json

from newstars.screen import harmonic_error
from scripts.validate_screen import CAPS, NEGATIVES, OUT, ROOT, read


def test_archived_photometric_controls_survive_the_new_field_screen():
    for ra, dec, radius, _ in CAPS:
        old = ROOT/f"field_{ra:.5f}_{dec:+.5f}_{radius:g}am"
        current = ROOT/f"differential_{ra:g}_{dec:+g}_{radius:g}am"
        after = {r["name"]: r for r in read(current/"recall.csv")}
        before = read(old/"completeness.csv")
        assert after.keys() == {r["name"] for r in before}
        for r in before:
            if r["reached"] != "g/r agree":
                continue
            result = after[r["name"]]
            assert result["passed"] == "True"
            if harmonic_error(float(r["ztf_period"]), float(r["vsx_period"])) <= .001:
                assert result["recovered"] == "True"
    target = read(OUT/"targeted.csv")
    legacy = read(ROOT/"recall_audit"/"stars.csv")
    hits = {r["name"] for r in legacy if r["outcome"] == "recovered"}
    assert {r["name"] for r in legacy} == {r["name"] for r in target}
    assert hits and hits <= {r["name"] for r in target if r["recovered"] == "True"}


def test_historical_negatives_and_candidate_evidence_are_accounted_for():
    verdicts = json.loads((ROOT/"verdicts.json").read_text())
    negatives = read(OUT/"negatives.csv")
    assert {int(r["oid"]) for r in negatives} == set(NEGATIVES)
    assert all(r["any_pass_within_1p5"] == "False" for r in negatives)
    for ra, dec, radius, _ in CAPS:
        directory = ROOT/f"differential_{ra:g}_{dec:+g}_{radius:g}am"
        for r in read(directory/"candidates.csv"):
            assert int(r["oid"]) not in NEGATIVES
            if r["classification"] == "candidate":
                verdict = verdicts[r["oid"]]
                assert json.loads((ROOT/verdict["evidence"]).read_text())["oid"] == int(r["oid"])
