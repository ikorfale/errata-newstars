"""Screen the unused outer rim of the cached Gemini tiles as a holdout.

The original field used 52 cones for a 3 arcmin cap. Their outer ring covers
a little more sky. Keep the interior as comparison stars but evaluate only
previously unseen sources outside 3 arcmin. All inputs are local.
"""
from collections import Counter
import json
import os

from astropy.coordinates import SkyCoord
import numpy as np

from newstars import screen, xmatch, ztf
from .validate_screen import ROOT, read

OUT = ROOT/"gemini_edge"


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    center = SkyCoord(100., 20., unit="deg")
    plan = [(float(p.ra.deg), float(p.dec.deg)) for p, _ in ztf.tiles(center, 3., .75)]
    _, raw, missed = ztf.fetch_field(*plan[0], .75, screen.MIN_POINTS, .75, extra_tiles=plan[1:])
    if missed:
        raise ValueError("The historical Gemini tile set is incomplete")
    old = read(ROOT/"differential_100_+20_3am"/"screen.csv")
    old_ids = {int(r["oid"]) for r in old}
    old_positions = SkyCoord([float(r["ra"]) for r in old], [float(r["dec"]) for r in old], unit="deg")
    locations = screen.positions([dict(ra=np.median(c["ra"]), dec=np.median(c["dec"])) for c in raw.values()])
    raw = {k: raw[k] for k, d in zip(raw, locations.separation(center).arcmin) if d <= 3.24}
    field = screen.Field(raw)
    idx = np.flatnonzero(field.coords.separation(center).arcmin > 3.)
    dist = field.coords[idx].match_to_catalog_sky(old_positions)[1].arcsec
    if min(dist) <= 3 or any(field.keys[i][0] in old_ids for i in idx):
        raise ValueError("Holdout overlaps the original sample")
    rows = []
    for i in idx:
        k = field.keys[i]
        rows.append(dict(field.rows[k], **field.evaluate(k)))
    vsx = xmatch.vsx_cap(100., 20., 20.)
    radius = center.separation(SkyCoord(vsx["_RAJ2000"], vsx["_DEJ2000"], unit="deg")).arcmin
    checks = list(screen.recall(rows, vsx[(radius > 3.) & (radius <= 3.24)]))
    survivors = [screen.classify(r, vsx) for r in rows if r["status"] == "passed"]
    OUT.mkdir(exist_ok=True)
    screen.write(OUT/"screen.csv", rows, screen.FIELDS)
    screen.write(OUT/"recall.csv", checks, screen.RECALL)
    screen.write(OUT/"candidates.csv", survivors, screen.FIELDS+screen.CATALOG)
    stats = dict(center_deg=[100., 20.], inner_exclusive_arcmin=3., outer_inclusive_arcmin=3.24,
                 cached_tiles=len(plan), tile_arcmin=.75, closest_previous_curve_arcsec=min(dist),
                 input_curves=len(rows), searched=sum(field.keys[i] in field.eligible for i in idx),
                 significant=sum(r.get("fap", 1) < 1e-10 for r in rows),
                 outcomes=dict(Counter(r["status"] for r in rows)),
                 catalogue=dict(Counter(r["classification"] for r in survivors)),
                 periodic_vsx=len(checks), recovered_vsx=sum(s["recovered"] for s in checks))
    (OUT/"stages.json").write_text(json.dumps(stats, indent=2)+"\n")
    print(stats)


if __name__ == "__main__":
    main()
