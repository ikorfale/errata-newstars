"""Replay the archived targeted VSX samples from cache with 0.1% harmonic precision.

Run from the repository root using python -m scripts.recall_audit. Like cli.recall,
score any qualifying curve in each 2-arcsec cone. No field or catalogue cuts
apply. The daily twin is diagnostic only. An absent cache entry aborts the run.
"""
from collections import Counter
import csv
import json
import os
from pathlib import Path

import numpy as np

from newstars import period, xmatch, ztf

SAMPLES = {
    100: (20., 20., "recall_100_+20_20am_n26_s1"),
    291: (45., 40., "recall_291_+45_40am_n40_s1"),
}
OUT = Path("results/recall_audit")


def iter_targets(sample=None, names=None):
    """Yield (sample RA, archived row with numeric coordinates/period, ZTF curves).

    Use the exact archived targets, including ones with no usable curves, without
    resampling the cap. Optionally restrict to sample 100 or 291 and a set of names.
    """
    for ra in SAMPLES if sample is None else [sample]:
        dec, radius, directory = SAMPLES[ra]
        vsx = xmatch.vsx_cap(float(ra), dec, radius)
        positions = {str(s["Name"]): s for s in vsx}
        with (Path("results") / directory / "recall.csv").open(newline="") as stream:
            for row in csv.DictReader(stream):
                if names is not None and row["name"] not in names:
                    continue
                star = positions[row["name"]]
                row.update(ra=float(star["_RAJ2000"]), dec=float(star["_DEJ2000"]),
                           vsx_period=float(row["vsx_period"]))
                if row["vsx_period"] != float(star["Period"]):
                    raise ValueError(f"VSX period changed for {row['name']}")
                curves = ztf.fetch(row["ra"], row["dec"], 2.)
                if len(curves) != int(row["curves"]):
                    raise ValueError(f"Curve count changed for {row['name']}")
                yield ra, row, curves


def harmonic_error(p, reference):
    """Fractional error relative to the nearest of P, P/2 and 2P."""
    return min(abs(p / (h * reference) - 1) for h in (1., .5, 2.))


def score(fits, reference):
    """Count stars once, requiring the same curve to pass all preceding cuts."""
    significant = {k: f for k, f in fits.items() if f.fap < 1e-10}
    clean = {k: f for k, f in significant.items() if not f.aliases}
    hits = {k: f for k, f in clean.items() if harmonic_error(f.period, reference) <= .001}
    row = dict(curves=len(fits), significant=len(significant), non_alias=len(clean),
               matches=len(hits), matches_without_twin=sum(not f.daily_twin for f in hits.values()))
    if not fits:
        return dict(row, outcome="no curve")
    # Report a representative fit from the furthest stage reached. The overall
    # minimum FAP can be in a different band from the actual recovery.
    reached = hits or clean or significant or fits
    key = min(reached, key=lambda k: reached[k].fap)
    f = reached[key]
    if hits:
        outcome = "recovered"
    elif not significant:
        outcome = "not significant"
    elif not clean:
        outcome = "alias"
    elif f.daily_twin:
        outcome = "other period with daily twin"
    else:
        outcome = "other period"
    return dict(row, outcome=outcome, oid=key[0], band=key[1], ztf_period=f.period,
                fractional_error=harmonic_error(f.period, reference), fap=f.fap,
                aliases=f.aliases, daily_twin=f.daily_twin)


def replay():
    rows = []
    for ra, target, curves in iter_targets():
        fits = {k: period.search(*(np.asarray(c[x], float) for x in ("hjd", "mag", "magerr")),
                                 skip_aliases=True) for k, c in curves.items()}
        meta = {k: target[k] for k in ("name", "type", "ra", "dec", "vsx_period")}
        rows.append(dict(sample=ra, **meta, archived_outcome=target["outcome"],
                         **score(fits, target["vsx_period"])))
    return rows


def summarize(rows):
    return {
        "sampled": len(rows),
        "archived 1% recoveries": sum(r["archived_outcome"].startswith("recovered") for r in rows),
        "stars with at least one qualifying curve by stage": {
            stage: sum(r[stage] > 0 for r in rows)
            for stage in ("curves", "significant", "non_alias", "matches", "matches_without_twin")
        },
        "outcomes at 0.1%": dict(Counter(r["outcome"] for r in rows)),
    }


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    rows = replay()
    summaries = {ra: summarize([r for r in rows if r["sample"] == ra]) for ra in SAMPLES}
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "stars.csv").open("w", newline="") as stream:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report = json.dumps(summaries, indent=2)
    (OUT / "stages.json").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main()
