"""Paired cache-only replay of the archived VSX targets and three ZTF fields.

Run from the repository root. Only --fetch-vsx may use the network, to extract
the missing catalogue amplitude columns. The saved subset suffices for replay.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

import numpy as np
from astropy.io.votable import parse

from newstars import cache, period, screen, seasonal, xmatch, ztf
from .recall_audit import iter_targets, SAMPLES
from .validate_screen import CAPS, NEGATIVES, read

ROOT = Path("results")
OUT = ROOT/"recall_v2"
FIT = ("oid band status used period ls_period fap aliases daily_twin time_snr locked_snr "
       "other_oid controls retry_period retry_status original_period years trial_ls_period "
       "delta_bic fixed_snr seasonal_snr seasonal_scale choice").split()


def save(name, rows):
    screen.write(OUT/name, rows, list(dict.fromkeys(k for row in rows for k in row)))


def report(name, summary):
    contents = json.dumps(summary, indent=2) + "\n"
    (OUT/name).write_text(contents)
    print(contents, flush=True)


def fit_data(row):
    return {k: row.get(k, "") for k in FIT}


def passed(rows):
    return sorted(str(r["oid"]) for r in rows if r["status"] == "passed")


def fields():
    """Recompute every curve and compare against the archived differential run."""
    verdicts = json.loads((ROOT/"verdicts.json").read_text())
    if not all(str(oid) in verdicts for oid in NEGATIVES):
        raise ValueError("Missing historical verdict")
    output, rejected, summary = [], [], {}
    for ra, dec, radius, tile in CAPS:
        cap = ra, dec, radius
        old = ROOT/f"differential_{ra:g}_{dec:+g}_{radius:g}am"
        archive = json.loads((old/"stages.json").read_text())
        objects, raw, missed = ztf.fetch_field(*cap, screen.MIN_POINTS, tile)
        if (objects != archive["objects"] or [list(x) for x in missed] != archive["missed_tiles"]
                or len(raw) != archive["input_curves"]):
            raise ValueError(f"Field coverage changed for {cap}")
        field = screen.Field(raw)
        before = field.screen()
        after = seasonal.refine(field)
        saved = read(old/"screen.csv")

        def keys(rows):
            return {(int(r["oid"]), r["band"]): (int(r["used"]), r["status"]) for r in rows}

        if keys(before) != keys(saved) or keys(before) != keys(after):
            raise ValueError(f"Different decisions or coverage for {cap}")

        vsx = xmatch.vsx_cap(*cap)

        def catalogue(rows):
            return [screen.classify(r, vsx) for r in rows if r["status"] == "passed"]

        initial, final = catalogue(before), catalogue(after)
        archived = read(old/"candidates.csv")
        for a, b in [(archived, initial), (initial, final)]:
            if {str(r["oid"]): r["classification"] for r in a} != {
                    str(r["oid"]): r["classification"] for r in b}:
                raise ValueError(f"Catalogue decisions changed for {cap}")
        for r in final:
            output.append(dict(cap=int(ra), classification=r["classification"], **fit_data(r)))
        for i, r in enumerate(before):
            if r["oid"] not in NEGATIVES:
                continue
            near = np.flatnonzero(field.coords[i].separation(field.coords).arcsec <= 1.5)
            rejected.append(dict(cap=int(ra), oid=r["oid"], band=r["band"],
                                 verdict=verdicts[str(r["oid"])]["verdict"],
                                 before=r["status"], after=after[i]["status"],
                                 nearby_curves=len(near),
                                 accepted_before=len(passed([before[j] for j in near])),
                                 accepted_after=len(passed([after[j] for j in near]))))

        def counts(rows, classified):
            scores = list(screen.recall(rows, vsx))
            return dict(passed_oids=passed(rows), periodic_vsx=len(scores),
                        recovered=[r["name"] for r in scores if r["recovered"]],
                        candidates=sorted(str(r["oid"]) for r in classified
                                          if r["classification"] == "candidate"),
                        unavailable=sum(r["classification"] == "catalogue unavailable" for r in classified),
                        refuted_candidates=sum(r["oid"] in NEGATIVES for r in classified
                                               if r["classification"] == "candidate"))
        summary[int(ra)] = dict(curves=len(raw), searched=len(field.eligible), missed_tiles=len(missed),
                                before=counts(before, initial), after=counts(after, final))
        print("Replayed", cap, flush=True)
    if (Counter(r["oid"] for r in rejected) != Counter(NEGATIVES.keys())
            or any(r["accepted_before"] or r["accepted_after"] for r in rejected)):
        raise ValueError("A historical negative is absent or passes in at least one band")
    save("cap_passes.csv", output)
    save("negatives.csv", rejected)
    report("caps.json", summary)


def fetch_vsx():
    """Freeze VSX magnitude columns for the exact archived sample, for reporting only."""
    params = {"-source": "B/vsx/vsx", "-c": "291.0000000+45.0000000", "-c.rm": 40.,
              "-out.all": "1", "-out.max": "unlimited"}
    path = cache.download("https://vizier.cfa.harvard.edu/viz-bin/votable", params, kind="xml")
    doc = parse(path)
    table, = doc.iter_tables()
    if table.name != params["-source"]:
        raise ValueError("Unexpected VizieR catalogue")
    stars = {str(s["Name"]): s for s in table.to_table(use_names_over_ids=True)}
    cols = "Name OID Type Period max n_max f_min min n_min".split()
    selected = []
    for old in read(ROOT/SAMPLES[291][2]/"recall.csv"):
        s = stars[old["name"]]
        if float(old["vsx_period"]) != s["Period"] or old["type"] != s["Type"]:
            raise ValueError(f"Catalogue changed for {old['name']}")
        if any(str(s[c]).strip() for c in ("l_min", "l_max", "u_min", "u_max")):
            raise ValueError(f"Inspect magnitude limits or uncertainty for {old['name']}")
        selected.append({c: "" if np.ma.is_masked(s[c]) else str(s[c]) for c in cols})
    save("vsx.csv", selected)
    info = {i.name: i.value for i in doc.iter_info() if i.name in ("request", "request_date")}
    report("vsx_source.json", dict(info, catalogue=table.description, cache_file=path.name))


def amplitude(s):
    """Catalogue amplitude or a same-band faint-minus-bright magnitude range."""
    if s["min"] and s["f_min"] == "Y":
        return s["min"], s["n_min"], "reported"
    if s["min"] and s["max"] and s["n_min"] == s["n_max"] and not s["f_min"]:
        return round(float(s["min"])-float(s["max"]), 3), s["n_min"], "range"
    return "", s["n_max"], "unavailable"


# Furthest gate reached among the reported primary decisions for a star.
STAGES = {
    "no curve": "no curve",
    "insufficient data": "too few points",
    "below significance": "failed FAP cut",
    "low amplitude significance": "low amplitude S/N",
    "common in controls": "failed controls",
    "unstable phase": "phase stability",
    "no replication": "second band",
    "weak counterpart": "second band",
    "unconfirmed single band": "second band",
    "ambiguous cadence": "cadence veto",
    "passed": "wrong period/alias",
}


def diagnose(rows, raw_count, reference):
    if not rows:
        return dict(stage="too few points" if raw_count else "no curve")
    # For a mismatch report the closest already accepted period, exactly as
    # in screen.recall. Among tied failures show the lowest-FAP fit.
    def rank(r):
        error = screen.harmonic_error(r["period"], reference) if r["status"] == "passed" else 0
        return list(STAGES.values()).index(STAGES[r["status"]]), -error, -r.get("fap", 1.)

    best = max(rows, key=rank)
    return dict(stage=STAGES[best["status"]], oid=best["oid"], band=best["band"],
                n=best["used"], nomination_d=best.get("period", ""), fap=best.get("fap", ""),
                status=best["status"], flags=best.get("aliases", ""), twin=best.get("daily_twin", ""),
                time_snr=best.get("time_snr", ""), locked_snr=best.get("locked_snr", ""),
                local_snr=best.get("local_snr", ""), amplitude=best.get("amplitude", ""),
                locked_amplitude=best.get("locked_amplitude", ""))


def daily_relation(p, reference, span):
    """Post-scoring diagnostic. Test a reflected as well as a direct daily alias."""
    offset, relation = min(
        (abs(abs(1/p + sign/reference)-1/day)*span, f"{kind} near {label} frequency")
        for kind, sign in (("sum", 1), ("difference", -1))
        for label, day in (("solar", 1.), ("sidereal", period.SIDEREAL_DAY)))
    return dict(daily_relation=relation if offset <= 1 else "none",
                offset_in_resolution_elements=offset, span_d=span)


def targets():
    frozen = {r["Name"]: r for r in read(OUT/"vsx.csv")}
    archive = {r["name"]: r for r in read(ROOT/"validation"/"targeted.csv")}
    paired, curves, misses = [], [], []
    for sample, s, raw in iter_targets():
        field = screen.Field(raw, calibrate=False)
        before = field.screen()
        after = seasonal.refine(field)
        sensitivity = seasonal.refine(field, joint_origin=True)
        # The three sets of periods above are frozen before scoring.
        star = dict(Name=s["name"], Type=s["type"], Period=s["vsx_period"],
                    _RAJ2000=s["ra"], _DEJ2000=s["dec"])
        old, new, check = (next(screen.recall(rows, [star])) for rows in (before, after, sensitivity))
        saved = archive[s["name"]]
        if (any(str(old[k]) != saved[k] for k in ("passed", "recovered", "stages"))
                or old["curves"] != len(raw) or passed(before) != passed(after)):
            raise ValueError(f"Coverage or decisions changed for {s['name']}")
        key = dict(sample=sample, name=s["name"])
        paired.append(dict(**key, type=s["type"], vsx_period=s["vsx_period"],
                           curves=old["curves"], stages=old["stages"],
                           passed_before=old["passed"], passed_after=new["passed"],
                           before=old["recovered"], after=new["recovered"],
                           period_before=old["period"], period_after=new["period"],
                           error_before=old["fractional_error"], error_after=new["fractional_error"],
                           joint_origin_recovered=check["recovered"], joint_origin_period=check["period"]))
        for row, alt in zip(after, sensitivity):
            c = field.curves[row["oid"], row["band"]]
            curves.append(dict(**key, **fit_data(row), first_hjd=np.min(c["hjd"]) if len(c) else "",
                               joint_origin_choice=alt.get("choice", ""),
                               joint_origin_period=alt.get("period", "")))
        if sample != 291 or old["recovered"]:
            continue
        meta = frozen[s["name"]]
        if meta["Type"] != s["type"] or float(meta["Period"]) != s["vsx_period"]:
            raise ValueError(f"Wrong VSX association for {s['name']}")
        amp, band, source = amplitude(meta)
        count = len(ztf.read_cone(s["ra"], s["dec"], 2.))
        detail = diagnose(before, count, s["vsx_period"])
        if old["passed"]:
            curve = field.curves[detail["oid"], detail["band"]]
            detail.update(daily_relation(old["period"], s["vsx_period"], np.ptp(curve["hjd"])))
        misses.append(dict(name=s["name"], type=s["type"], amplitude_mag=amp,
                           passband=band, amplitude_source=source, vsx_period_d=s["vsx_period"],
                           stage=detail.pop("stage"), cone_rows=count, curves=len(raw),
                           **detail, recovered_after=new["recovered"]))
    if {r["name"] for r in paired} != archive.keys():
        raise ValueError("Changed target list")
    save("targeted.csv", paired)
    save("curves.csv", curves)
    save("misses.csv", misses)
    summary = {}
    for sample in SAMPLES:
        group = [r for r in paired if r["sample"] == sample]

        def names(key):
            return [r["name"] for r in group if r[key]]

        a, b = names("before"), names("after")
        summary[sample] = dict(sampled=len(group), before=len(a), after=len(b),
                               detected_before=names("passed_before"), detected_after=names("passed_after"),
                               recovered_before=a, recovered_after=b,
                               gained=sorted(set(b)-set(a)), lost=sorted(set(a)-set(b)),
                               joint_origin_hits=len(names("joint_origin_recovered")))
    stages = Counter(r["stage"] for r in misses)
    summary["kepler_misses"] = dict(total=len(misses), stages={k: stages[k] for k in STAGES.values()},
                                     types=dict(Counter(r["type"] for r in misses)),
                                     amplitudes=dict(Counter(r["amplitude_source"] for r in misses)),
                                     period_mismatches=dict(Counter(r["daily_relation"] for r in misses
                                                                    if "daily_relation" in r)),
                                     small_kp=sum(r["passband"] == "Kp" and bool(r["amplitude_mag"])
                                                  and float(r["amplitude_mag"]) <= .02 for r in misses))
    report("targets.json", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fetch-vsx", action="store_true", help="extract just the VSX input snapshot")
    group.add_argument("--targets", action="store_true", help="replay only the targeted samples")
    group.add_argument("--fields", action="store_true", help="replay only the original fields")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.fetch_vsx:
        return fetch_vsx()
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    if not args.fields:
        targets()
    if not args.targets:
        fields()


if __name__ == "__main__":
    main()
