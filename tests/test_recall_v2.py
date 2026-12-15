"""Offline checks for the paired replay and the source of each VSX amplitude."""
import json
from collections import Counter

import pytest

from newstars import screen
from scripts.recall_v2 import NEGATIVES, OUT, ROOT, amplitude, daily_relation, diagnose, read


def test_amplitudes_respect_flags_bands_and_missing_minima():
    s = dict(max="15", n_max="Kp", min="0.011", n_min="Kp", f_min="Y")
    assert amplitude(s) == ("0.011", "Kp", "reported")
    s.update(min="15.04", f_min="")
    assert amplitude(s) == (.04, "Kp", "range")
    assert amplitude(dict(s, n_min="V"))[2] == "unavailable"
    assert amplitude(dict(s, min=""))[2] == "unavailable"


def test_furthest_gate_and_no_coverage():
    assert diagnose([], 0, 3.)["stage"] == "no curve"
    assert diagnose([], 12, 3.)["stage"] == "too few points"
    a = dict(oid=1, band="zr", used=124, period=.5, fap=1e-40, status="unstable phase")
    b = dict(a, oid=2, status="weak counterpart", fap=1e-20)
    assert diagnose([a, b], 248, 3.)["stage"] == "second band"
    assert diagnose([a, dict(b, status="passed")], 248, 3.)["stage"] == "wrong period/alias"


def test_daily_relationship_is_a_diagnostic_not_a_label_for_all_mismatches():
    assert daily_relation(1/.75, 4., 1000)["daily_relation"] == "sum near solar frequency"
    assert daily_relation(1/1.25, 4., 1000)["daily_relation"] == "difference near solar frequency"
    assert daily_relation(3.99, 4., 1000)["daily_relation"] == "none"


def test_misses_match_the_archived_sample_and_vsx_snapshot():
    misses = read(OUT/"misses.csv")
    expected = [r["name"] for r in read(ROOT/"validation"/"targeted.csv")
                if r["sample"] == "291" and r["recovered"] == "False"]
    assert len(misses) == 32 and [r["name"] for r in misses] == expected
    vsx = {s["Name"]: s for s in read(OUT/"vsx.csv")}
    for r in misses:
        s = vsx[r["name"]]
        assert r["type"] == s["Type"]
        amp, band, source = amplitude(s)
        assert (r["amplitude_mag"], r["passband"], r["amplitude_source"]) == (str(amp), band, source)
    counts = json.loads((OUT/"targets.json").read_text())["kepler_misses"]["stages"]
    assert Counter(r["stage"] for r in misses) == Counter(counts)


@pytest.mark.parametrize("sample,n,old,new", [("100", 26, 13, 13), ("291", 40, 8, 9)])
def test_recall_uses_one_final_period_per_curve(sample, n, old, new):
    targets = [s for s in read(OUT/"targeted.csv") if s["sample"] == sample]
    curves = read(OUT/"curves.csv")
    assert len(targets) == n
    assert sum(r["before"] == "True" for r in targets) == old
    assert sum(r["after"] == "True" for r in targets) == new
    for s in targets:
        group = [r for r in curves if r["name"] == s["name"]]
        assert len(group) == len({(r["oid"], r["band"]) for r in group}) == int(s["curves"])
        assert s["before"] != "True" or s["after"] == "True"
        for phase, period in (("before", "original_period"), ("after", "period")):
            hit = any(r["status"] == "passed" and
                      screen.harmonic_error(float(r[period]), float(s["vsx_period"])) <= .001
                      for r in group)
            assert str(hit) == s[phase]


def test_cap_membership_and_negative_rejections():
    caps = json.loads((OUT/"caps.json").read_text())
    negatives = read(OUT/"negatives.csv")
    assert Counter(int(r["oid"]) for r in negatives) == Counter(NEGATIVES.keys())
    assert all(r["accepted_before"] == r["accepted_after"] == "0" for r in negatives)
    for cap, data in caps.items():
        assert data["before"] == data["after"]
        assert data["after"]["refuted_candidates"] == data["after"]["unavailable"] == 0
        passes = [r for r in read(OUT/"cap_passes.csv") if r["cap"] == cap]
        assert data["after"]["passed_oids"] == sorted(r["oid"] for r in passes)
        assert all(r["period"] == r["original_period"] for r in passes)
