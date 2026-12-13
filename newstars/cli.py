"""Run the ZTF cone-search pipeline."""
import argparse
import csv
from dataclasses import asdict
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import period, xmatch, ztf

FIELDS = ("oid filter ra dec n median_mag period ls_period power fap doubled aliases skipped daily_twin "
          "known matches gaia_target blends").split()


def probe(ra, dec, radius):
    out = Path("results") / f"{ra:.7f}_{dec:+.7f}_{radius:g}as"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for (oid, band), curve in ztf.fetch(ra, dec, radius).items():
        time, mag, err = (np.asarray(curve[c]) for c in ("hjd", "mag", "magerr"))
        fit = period.search(time, mag, err)
        centre = tuple(float(np.median(curve[c])) for c in ("ra", "dec"))
        match, = xmatch.crossmatch([centre])
        row = dict(oid=oid, filter=band, ra=centre[0], dec=centre[1], n=len(time),
                   median_mag=np.median(mag), **asdict(fit), **match)
        for key in ("matches", "blends"):
            row[key] = json.dumps(row[key])
        rows.append(row)
        phase = ((time - time.min()) / fit.period) % 1
        fig, ax = plt.subplots()
        for offset in (0, 1):
            ax.errorbar(phase+offset, mag, err, fmt=".", ms=2, alpha=.45, color="tab:blue")
        ax.invert_yaxis()
        ax.set(xlabel="Phase (cycles)", ylabel=f"{band} magnitude",
               title=f"ZTF {oid}   P = {fit.period:.7g} d")
        fig.savefig(out / f"{oid}_{band}.png", bbox_inches="tight")
        plt.close(fig)
    with (out / "candidates.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} curves in {out}")


def plot(out, oid, band, time, mag, err, fit, note=""):
    phase = ((time - time.min()) / fit.period) % 1
    fig, ax = plt.subplots()
    for offset in (0, 1):
        ax.errorbar(phase+offset, mag, err, fmt=".", ms=2, alpha=.45, color="tab:blue")
    ax.invert_yaxis()
    ax.set(xlabel="Phase (cycles)", ylabel=f"{band} magnitude",
           title=f"ZTF {oid}   P = {fit.period:.7g} d {note}")
    fig.savefig(out / f"{oid}_{band}.png", bbox_inches="tight")
    plt.close(fig)


def same_period(p, q, tol=.01):
    return min(abs(p/q - r) for r in (1, 2, .5)) <= tol


def completeness(out, ra, dec, radius_arcmin, fits, stages, radius=2.):
    """For each VSX star with a period in the cap: did the screen find it, and at its period?"""
    vsx = xmatch.vsx_cap(ra, dec, radius_arcmin)
    rows = []
    keys = list(fits)
    if keys:
        coords = xmatch.SkyCoord([float(np.median(fits[k][1]["ra"])) for k in keys],
                                 [float(np.median(fits[k][1]["dec"])) for k in keys], unit="deg")
    for star in vsx:
        period_ = star["Period"]
        if np.ma.is_masked(period_) or not period_ > 0:
            continue
        pos = xmatch.SkyCoord(float(star["_RAJ2000"]), float(star["_DEJ2000"]), unit="deg")
        near = [keys[i] for i in np.flatnonzero(pos.separation(coords).arcsec <= radius)] if keys else []
        row = dict(name=str(star["Name"]), type=str(star["Type"]), vsx_period=float(period_),
                   curves=len(near), reached="no curve", period_match=False, ztf_period="", fap="")
        if near:
            best = min(near, key=lambda k: fits[k][0].fap)
            fit = fits[best][0]
            row.update(ztf_period=fit.period, fap=fit.fap,
                       period_match=any(same_period(fits[k][0].period, float(period_)) for k in near))
            row["reached"] = "below FAP"
            for name, kept in stages:
                if any(k in kept for k in near):
                    row["reached"] = name
        rows.append(row)
    with (out / "completeness.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, list(rows[0]) if rows else ["name"])
        writer.writeheader()
        writer.writerows(rows)
    summary = {"vsx with period": len(rows), "with ZTF curve": sum(r["curves"] > 0 for r in rows)}
    for name, _ in stages:
        order = [n for n, _ in stages]
        summary["reached " + name] = sum(r["reached"] in order[order.index(name):] for r in rows)
    summary["survivors at VSX period (x1, x2, x0.5, 1%)"] = sum(
        r["period_match"] and r["reached"] == stages[-1][0] for r in rows)
    (out / "completeness.json").write_text(json.dumps(summary, indent=1))
    for k, v in summary.items():
        print(f"{v:7d}  completeness: {k}")


def field(ra, dec, radius_arcmin, min_points=80, max_fap=1e-10, max_xmatch=40, top=10, tile=2.):
    """Screen every ZTF object/filter in a cap; print the count left after each stage."""
    out = Path("results") / f"field_{ra:.5f}_{dec:+.5f}_{radius_arcmin:g}am"
    out.mkdir(parents=True, exist_ok=True)
    n_obj, curves, missed = ztf.fetch_field(ra, dec, radius_arcmin, min_points, tile)
    stages = {"tiles IRSA did not serve (skipped)": len(missed),
              "objects in cap": n_obj, "object-filter curves >= %d good points" % min_points: len(curves)}
    fits = {}
    for (oid, band), curve in curves.items():
        time, mag, err = (np.asarray(curve[c], float) for c in ("hjd", "mag", "magerr"))
        fits[oid, band] = (period.search(time, mag, err, skip_aliases=True), curve)
    sig = {k: v for k, v in fits.items() if v[0].fap < max_fap}
    stages["FAP < %g" % max_fap] = len(sig)
    clean_ = {k: v for k, v in sig.items() if not v[0].aliases}
    stages["no alias (1 d, 0.5 d, 29.5 d, harmonics, day+-Moon combinations; alias peaks skipped, next peak kept)"] = len(clean_)
    clean_after_alias = dict(clean_)
    keys = list(clean_)
    # one label per sky position (1.5"), so g and r of one star count as one source
    centres = [np.array([float(np.median(clean_[k][1][x])) for x in ("ra", "dec")]) for k in keys]
    labels = []
    for i, c in enumerate(centres):
        same = [labels[j] for j in range(i) if np.hypot((centres[j][0]-c[0])*np.cos(np.radians(c[1])), centres[j][1]-c[1])*3600 <= 1.5]
        labels.append(same[0] if same else i)
    shared = period.shared_periods([clean_[k][0].period for k in keys], sources=labels)
    clean_ = {k: clean_[k] for i, k in enumerate(keys) if i not in shared}
    stages["period not shared by >= 3 sources (0.1 %) or by 2 (0.01 %)"] = len(clean_)
    # g/r consistency: an object seen in both bands must give the same period within 1% in both
    pos = {k: np.array([float(np.median(c[x])) for x in ("ra", "dec")]) for k, (f, c) in fits.items()}
    def consistent(k):
        fit = clean_[k][0]; p0 = pos[k]
        others = [fits[j][0] for j in fits if j[1] != k[1] and fits[j][0].fap < max_fap and np.hypot((pos[j][0]-p0[0])*np.cos(np.radians(p0[1])),
                                                                         pos[j][1]-p0[1])*3600 <= 1.5]
        return all(min(abs(f.period/fit.period - r) for r in (1, 2, .5)) <= .01 for f in others)
    cons = {k: v for k, v in clean_.items() if consistent(k)}
    stages["g/r periods agree (or one band only)"] = len(cons)
    completeness(out, ra, dec, radius_arcmin, fits, [("FAP", sig), ("no alias", clean_after_alias),
                 ("not shared", clean_), ("g/r agree", cons)])
    ranked = sorted(cons.items(), key=lambda kv: -kv[1][0].power)[:max_xmatch]
    rows = []
    for (oid, band), (fit, curve) in ranked:
        centre = tuple(float(np.median(curve[c])) for c in ("ra", "dec"))
        match, = xmatch.crossmatch([centre])
        time, mag = np.asarray(curve["hjd"], float), np.asarray(curve["mag"], float)
        row = dict(oid=oid, filter=band, ra=centre[0], dec=centre[1], n=len(time),
                   median_mag=float(np.median(mag)), **asdict(fit), **match)
        for key in ("matches", "blends"):
            row[key] = json.dumps(row[key])
        rows.append(row)
    stages["cross-matched (top %d by power)" % max_xmatch] = len(rows)
    unknown = [r for r in rows if not r["known"]]
    stages["no VSX/Gaia-var/Chen/ATLAS entry within 3 arcsec"] = len(unknown)
    lone = [r for r in unknown if r["gaia_target"] and r["blends"] == "[]"]
    stages["Gaia target found, no bright neighbour within 5 arcsec"] = len(lone)
    # A daily twin (f +- k/sidereal day) at >= 0.8 of the peak leaves the period ambiguous:
    # wrong period in 11/18 flagged recall rows (13 Dec). Such rows stay in the csv as "ambiguous".
    sure = [r for r in lone if not r["daily_twin"]]
    stages["no daily twin >= 0.8 of the peak (else: ambiguous)"] = len(sure)
    for r in lone[:top]:
        fit, curve = fits[r["oid"], r["filter"]]
        plot(out, r["oid"], r["filter"], *(np.asarray(curve[c], float) for c in ("hjd", "mag", "magerr")), fit)
    with (out / "candidates.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, FIELDS + ["candidate", "ambiguous"])
        writer.writeheader()
        for r in rows:
            writer.writerow(dict(r, candidate=r in sure, ambiguous=r in lone and r not in sure))
    (out / "stages.json").write_text(json.dumps(stages, indent=1))
    for k, v in stages.items():
        print(f"{v:7d}  {k}")
    print(f"candidates.csv and {min(top, len(lone))} plots in {out}")


def recall(ra, dec, radius_arcmin, n=40, seed=1, max_fap=1e-10, min_points=80):
    """Known VSX periodic stars in a cap (seeded sample): does the screen recover them?"""
    vsx = xmatch.vsx_cap(ra, dec, radius_arcmin)
    periodic = [s for s in vsx if not np.ma.is_masked(s["Period"]) and s["Period"] > 0]
    rng = np.random.default_rng(seed)
    sample = [periodic[i] for i in rng.choice(len(periodic), min(n, len(periodic)), replace=False)]
    out = Path("results") / f"recall_{ra:g}_{dec:+g}_{radius_arcmin:g}am_n{n}_s{seed}"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    stalls = 0
    for star in sample:
        if stalls >= 3:
            raise SystemExit("IRSA stalled on 3 small cones in a row; rerun later (cache keeps what came)")
        sra, sdec, P = float(star["_RAJ2000"]), float(star["_DEJ2000"]), float(star["Period"])
        row = dict(name=str(star["Name"]), type=str(star["Type"]), vsx_period=P, curves=0,
                   best_band="", n=0, ztf_period="", fap="", aliases="", daily_twin="", outcome="no ZTF curve >= %d pts" % min_points)
        try:
            curves = ztf.fetch(sra, sdec, 2.)
        except Exception as exc:  # counted, never silently dropped
            row["outcome"] = "fetch failed: " + type(exc).__name__
            stalls += 1
            rows.append(row); continue
        stalls = 0
        curves = {k: c for k, c in curves.items() if len(ztf.clean(c)) >= min_points}
        row["curves"] = len(curves)
        fits = {}
        for k, c in curves.items():
            t, m, e = (np.asarray(c[x], float) for x in ("hjd", "mag", "magerr"))
            fits[k] = period.search(t, m, e, skip_aliases=True)
        if fits:
            k = min(fits, key=lambda k: fits[k].fap)
            f = fits[k]
            row.update(best_band=k[1], n=len(curves[k]), ztf_period=f.period, fap=f.fap, aliases=f.aliases,
                       daily_twin=f.daily_twin)
            hit = any(same_period(fits[j].period, P) and fits[j].fap < max_fap and not fits[j].aliases
                      for j in fits)
            if hit:
                row["outcome"] = "recovered (P, 2P or P/2 within 1%)"
            elif f.fap >= max_fap:
                row["outcome"] = "not significant"
            elif f.aliases:
                row["outcome"] = "flagged as alias"
            elif f.daily_twin:
                row["outcome"] = "other period, daily twin flagged"
            else:
                row["outcome"] = "significant, other period"
        rows.append(row)
        print(row["name"], row["type"], P, row["outcome"], flush=True)
    with (out / "recall.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    from collections import Counter
    summary = {"periodic VSX in cap": len(periodic), "sampled": len(rows),
               "outcomes": dict(Counter(r["outcome"] for r in rows)),
               "by type (recovered/sampled)": {t: f"{sum(r['outcome'].startswith('recovered') for r in rows if r['type']==t)}/"
                                               f"{sum(r['type']==t for r in rows)}" for t in sorted({r['type'] for r in rows})}}
    (out / "recall.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    cmd = sub.add_parser("probe")
    for name in ("ra", "dec", "radius-arcsec"):
        cmd.add_argument("--"+name, required=True, type=float)
    f = sub.add_parser("field")
    for name in ("ra", "dec", "radius-arcmin"):
        f.add_argument("--"+name, required=True, type=float)
    f.add_argument("--max-xmatch", type=int, default=40)
    f.add_argument("--tile-arcmin", type=float, default=2.,
                   help="cone size per IRSA request; dense fields (Kepler, plane) need ~0.75 or IRSA times out")
    r = sub.add_parser("recall")
    for name in ("ra", "dec", "radius-arcmin"):
        r.add_argument("--"+name, required=True, type=float)
    r.add_argument("--n", type=int, default=40)
    r.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    if args.command == "recall":
        recall(args.ra, args.dec, args.radius_arcmin, args.n, args.seed)
    elif args.command == "probe":
        probe(args.ra, args.dec, args.radius_arcsec)
    else:
        field(args.ra, args.dec, args.radius_arcmin, max_xmatch=args.max_xmatch, tile=args.tile_arcmin)


if __name__ == "__main__":
    main()
