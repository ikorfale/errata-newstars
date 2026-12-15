"""Reproduce the historical field audit and paired targeted VSX experiment offline.

Run python -m scripts.recall_audit first to regenerate the legacy target table.
Blind decisions precede scoring. Only the audit reads the historical negatives.
"""
import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path

import numpy as np
from astropy.timeseries import LombScargle

from newstars import ensemble, screen, xmatch, ztf
from .recall_audit import iter_targets

ROOT = Path("results")
OUT = ROOT/"validation"
CAPS = [(100., 20., 3., .75), (150., 60., 10., 2.), (291., 45., 2.14286, .75)]
# Historical frequencies transcribed from the verdicts. The archived candidate
# table lists *different* follow-on peaks for the two Kepler refutations.
NEGATIVES = {
    766203200023850: .1996745, 766203200022880: .1996747,
    766203200022795: .2651626, 766203200022402: 3.6393067,
    817103200017258: .1149838, 817103200000562: .3368377,
    564212100021446: .9171697, 564212100030690: 1.1697798,
    564212100019430: 1.3338887, 564212100019424: .5929846,
}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def targets():
    legacy = {r["name"]: r for r in read(ROOT/"recall_audit"/"stars.csv")}
    rows = []
    for sample, s, raw in iter_targets():
        # A 2" targeted cone has no comparison ensemble. Use the same robust
        # search and sparse-control rules, with no exposure correction.
        curves = screen.Field(raw, calibrate=False).screen()
        star = dict(Name=s["name"], Type=s["type"], Period=s["vsx_period"],
                    _RAJ2000=s["ra"], _DEJ2000=s["dec"])
        score = next(screen.recall(curves, [star]))
        before = legacy[s["name"]]["outcome"] == "recovered"
        rows.append(dict(sample=sample, legacy=before, **score))
    screen.write(OUT/"targeted.csv", rows, ["sample", "legacy"] + screen.RECALL)
    summary = {}
    for sample in (100, 291):
        group = [r for r in rows if r["sample"] == sample]
        summary[sample] = dict(sampled=len(group), before=sum(r["legacy"] for r in group),
                               detected=sum(r["passed"] for r in group),
                               after=sum(r["recovered"] for r in group),
                               gained=[r["name"] for r in group if not r["legacy"] and r["recovered"]],
                               lost=[r["name"] for r in group if r["legacy"] and not r["recovered"]])
    return summary


def fixed_power(c, p):
    t, y, e = (np.asarray(c[x], float) for x in ("hjd", "mag", "magerr"))
    ls = LombScargle(t-t.min(), y, e)
    power = ls.power(1/p)
    return power, ls.false_alarm_probability(power, minimum_frequency=.01, maximum_frequency=20.)


def audit_negatives(raw, field):
    for k, row in field.rows.items():
        if k[0] not in NEGATIVES:
            continue
        p = NEGATIVES[k[0]]
        c = field.curves[k]
        data = field.measure(k, p)
        power, fap = fixed_power(c, p)
        near = field.coords[field.keys.index(k)].separation(field.coords).arcsec <= 1.5
        other_pass = any(r["status"] == "passed" for r, close in zip(field.rows.values(), near) if close)
        yield dict(oid=k[0], band=k[1], original_period=p, raw_amplitude=ensemble.wave(raw[k], p).amplitude,
                   amplitude=data["amplitude"], controls=data["controls"], above=data["at_least_as_large"],
                   locked_snr=data.get("locked_snr", ""), fixed_power=power, global_fap_at_fixed_period=fap,
                   new_peak=row.get("period", ""), rejection=row["status"], any_pass_within_1p5=other_pass)


def audit_reference(field, vsx):
    """Diagnostic only. Find the best direct power inside the scoring windows."""
    for s in vsx:
        p = s["Period"]
        if np.ma.is_masked(p) or not p > 0:
            continue
        pos = screen.SkyCoord(s["_RAJ2000"], s["_DEJ2000"], unit="deg")
        for i in np.flatnonzero(pos.separation(field.coords).arcsec <= 2):
            k = field.keys[i]
            c = field.curves[k]
            if k not in field.eligible:
                continue
            t, y, e = (np.asarray(c[x], float) for x in ("hjd", "mag", "magerr"))
            ls = LombScargle(t-t.min(), y, e)
            windows = []
            for h in (.5, 1., 2.):
                lo, hi = max(.01, 1/(1.001*h*p)), min(20., 1/(.999*h*p))
                if hi > lo:
                    windows.append(np.linspace(lo, hi, int(np.ceil((hi-lo)*np.ptp(t)*30))+1))
            if not windows:
                continue
            freq = np.concatenate(windows)
            powers = ls.power(freq, method="cython")
            best = np.argmax(powers)
            fap = ls.false_alarm_probability(powers[best], minimum_frequency=.01, maximum_frequency=20.)
            yield dict(name=str(s["Name"]), oid=k[0], band=k[1], used=len(c), reference=p,
                       blind_period=field.rows[k]["period"], status=field.rows[k]["status"],
                       best_in_window=1/freq[best], power=powers[best], global_fap=fap)


def fields(reuse=False):
    refs, negatives, summary = [], [], {}
    for ra, dec, radius, tile in CAPS:
        cap = ra, dec, radius
        out = ROOT/f"differential_{ra:g}_{dec:+g}_{radius:g}am"
        old = ROOT/f"field_{ra:.5f}_{dec:+.5f}_{radius:g}am"
        objects, raw, missed = ztf.fetch_field(*cap, screen.MIN_POINTS, tile)
        field = screen.Field(raw)
        if reuse:
            stats = json.loads((out/"stages.json").read_text())
            saved = {(int(r["oid"]), r["band"]): r for r in read(out/"screen.csv")}
            if (field.rows.keys() != saved.keys() or stats["objects"] != objects
                    or len(missed) != len(stats["missed_tiles"])):
                raise ValueError("Coverage changed, refit this field")
            for k, r in field.rows.items():
                result = saved[k]
                if any(int(result[col]) != r[col] for col in ("raw", "corrected", "used")):
                    raise ValueError(f"Curve changed for {k}, refit this field")
                r.update(status=result["status"], period=result["period"])
        else:
            field.screen()
            stats = screen.report(out, field, objects, missed, [cap], tile)
        negatives.extend(audit_negatives(raw, field))
        refs.extend(audit_reference(field, xmatch.vsx_cap(*cap)))
        prior = read(old/"completeness.csv")
        before = [r for r in read(old/"candidates.csv") if r["candidate"] == "True"]
        after = [r for r in read(out/"candidates.csv") if r["classification"] == "candidate"]
        if any(int(r["oid"]) not in NEGATIVES for r in before):
            raise ValueError("Unadjudicated legacy candidate")
        summary[int(ra)] = dict(periodic_vsx=len(prior), before=sum(
            r["reached"] == "g/r agree" and screen.harmonic_error(float(r["ztf_period"]),
                                                                  float(r["vsx_period"])) <= .001
            for r in prior), after=stats["recovered_vsx"], legacy_refuted=len(before),
            still_refuted=sum(int(r["oid"]) in NEGATIVES for r in after),
            candidates=[r["oid"] for r in after], unavailable=stats["catalogue"].get("catalogue unavailable", 0))
    screen.write(OUT/"negatives.csv", negatives, list(negatives[0]))
    screen.write(OUT/"reference_windows.csv", refs, list(refs[0]))
    if Counter(r["oid"] for r in negatives) != Counter(NEGATIVES.keys()) or any(
            r["any_pass_within_1p5"] for r in negatives):
        raise ValueError("A historical negative is missing or passed in at least one band")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-fields", action="store_true",
                        help="audit completed screen.csv files after checking cached coverage")
    args = parser.parse_args()
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {"targeted_without_ensemble": targets(), "fields": fields(args.reuse_fields)}
    (OUT/"summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
