"""Compare preprocessing choices at identical epochs before period selection."""
import json
import os

import numpy as np

from newstars import ensemble, screen, ztf
from .validate_screen import CAPS, NEGATIVES, OUT, read


def mad(c):
    values = np.asarray(c["mag"], float)
    return 1.4826*np.median(abs(values-np.median(values)))


def compare(raw, periods):
    # Carry row indices so that losing uncalibratable exposures by itself
    # cannot improve scatter or attenuate the frozen-period fit.
    indexed = {}
    for k, c in raw.items():
        indexed[k] = c.copy(copy_data=False)
        indexed[k]["raw_index"] = np.arange(len(c))
    corrected = ensemble.differential(indexed)
    ratios = {"all": [], "median_error_le_0.02": []}
    amplitudes = []
    for k, c in corrected.items():
        if len(c) < screen.MIN_POINTS:
            continue
        before = raw[k][c["raw_index"]]
        scatter = mad(before)
        if scatter > 0:
            ratio = mad(c)/scatter
            ratios["all"].append(ratio)
            if np.median(before["magerr"]) <= .02:
                ratios["median_error_le_0.02"].append(ratio)
        if k[0] not in periods:
            continue
        sample, p = periods[k[0]]
        row = dict(oid=k[0], band=k[1], sample=sample, period=p, common_epochs=len(c))
        for label, series in (("raw", before), ("correction_only", c),
                              ("robust_only", ensemble.robust_curve(before)),
                              ("both", ensemble.robust_curve(c))):
            row[label+"_mmag"] = 1000*ensemble.wave(series, p).amplitude
        amplitudes.append(row)
    summary = {label: dict(n=len(v), lower_scatter=int(sum(x < 1 for x in v)),
                           median_ratio=float(np.median(v))) for label, v in ratios.items() if v}
    return summary, amplitudes


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    groups, rows = {}, []
    for ra, dec, radius, tile in CAPS:
        directory = OUT.parent / f"differential_{ra:g}_{dec:+g}_{radius:g}am"
        periods = {oid: ("historical negative", p) for oid, p in NEGATIVES.items()}
        for r in read(directory/"candidates.csv"):
            periods[int(r["oid"])] = r["classification"], float(r["ls_period"])
        _, raw, _ = ztf.fetch_field(ra, dec, radius, screen.MIN_POINTS, tile)
        groups[int(ra)], sample = compare(raw, periods)
        rows.extend(sample)
    (OUT/"scatter.json").write_text(json.dumps(groups, indent=2)+"\n")
    screen.write(OUT/"preprocessing.csv", rows, list(rows[0]))


if __name__ == "__main__":
    main()
