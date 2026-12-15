"""Blind recovery of artificial sinusoids on the missed Kepler-cap light curves.

These are sensitivity checks, not additional VSX hits. The calibration is
leave-one-out. Inject after calibration and before robust cleaning, keeping
the other stars and the original sampling exactly as observed.
"""
from collections import Counter
import os

import numpy as np

from newstars import ensemble, screen, xmatch, ztf
from .validate_screen import OUT, read


def inject(c, p, amplitude, phase):
    mock = c.copy()
    cycles = (np.asarray(c["hjd"]) - 2458000.)/p + phase
    mock["mag"] = np.asarray(c["mag"]) + amplitude*np.sin(2*np.pi*cycles)
    return ensemble.robust_curve(mock)


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    cap = (291., 45., 2.14286)
    _, raw, _ = ztf.fetch_field(*cap, 80, .75)
    corrected = ensemble.differential(raw)
    field = screen.Field(raw)
    missed = {r["name"] for r in read(OUT.parent/"differential_291_+45_2.14286am"/"recall.csv")
              if r["recovered"] == "False"}
    checks = []
    for s in xmatch.vsx_cap(*cap):
        if str(s["Name"]) not in missed:
            continue
        p = float(s["Period"])
        pos = screen.SkyCoord(s["_RAJ2000"], s["_DEJ2000"], unit="deg")
        keys = [field.keys[i] for i in np.flatnonzero(pos.separation(field.coords).arcsec <= 2)]
        original = {k: field.curves[k] for k in keys}
        for mmag in (0, 2, 10, 40, 100):
            for phase in (np.arange(4)/4 if mmag else [0.]):
                for k in keys:
                    amplitude = mmag * .001 * (1.2 if k[1] == "zg" else 1.)
                    field.curves[k] = inject(corrected[k], p, amplitude, phase)
                field.eligible = {k for k, c in field.curves.items() if screen.usable(c)}
                rows = [dict(field.rows[k], **field.evaluate(k)) for k in keys]
                trial = next(screen.recall(rows, [s]))
                checks.append(dict(r_mmag=mmag, phase=phase, **trial))
        field.curves.update(original)
    screen.write(OUT/"injections.csv", checks, ["r_mmag", "phase"] + screen.RECALL)
    print(Counter((c["name"], c["r_mmag"], c["recovered"]) for c in checks))


if __name__ == "__main__":
    main()
