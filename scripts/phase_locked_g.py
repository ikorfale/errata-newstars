"""Phase-locked second-band test (Fable review of 564212100021446, 15.12).

For a zr candidate at frozen frequency f: fit zr (offset + sin + cos), take its phase, then fit the zg curve of the
same star (nearest zg object within 1.5 arcsec) with offset + A*cos(2 pi f t - phi): A is signed and free, phase is
fixed to zr. Do the same for zg controls within +-0.5 mag of the candidate's zg median. Real pulsation or spots give
A_g >= A_r at the same phase; a zr-only systematic gives A_g ~ 0. Also prints, for the zr fit, the frozen rule chosen
on 15.12 before applying it to other rows: controls with S/N >= the candidate's own S/N (and the old A >= cand count).
Reads cached tiles only. usage: phase_locked_g.py RA DEC RADIUS_ARCMIN OID:PERIOD [...]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["NEWSTARS_FIELD_BUDGET"] = "0"
from newstars.ztf import fetch_field


def fit3(t, y, e, f):
    w = 1 / e ** 2
    X = np.column_stack([np.ones_like(t), np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)])
    A = X.T @ (X * w[:, None]); c = np.linalg.solve(A, X.T @ (y * w))
    chi = (w * (y - X @ c) ** 2).sum() / max(len(t) - 3, 1)
    C = np.linalg.inv(A) * chi
    a = np.hypot(c[1], c[2])
    da = np.sqrt(c[1] ** 2 * C[1, 1] + c[2] ** 2 * C[2, 2] + 2 * c[1] * c[2] * C[1, 2]) / a
    return a, da, np.arctan2(c[1], c[2])  # y ~ a*cos(2 pi f t - phi) with phi = atan2(s, c)


def fit_locked(t, y, e, f, phi):
    w = 1 / e ** 2
    X = np.column_stack([np.ones_like(t), np.cos(2 * np.pi * f * t - phi)])
    A = X.T @ (X * w[:, None]); c = np.linalg.solve(A, X.T @ (y * w))
    chi = (w * (y - X @ c) ** 2).sum() / max(len(t) - 2, 1)
    return c[1], np.sqrt(np.linalg.inv(A)[1, 1] * chi)


def main():
    ra, dec, rad = map(float, sys.argv[1:4])
    curves = fetch_field(ra, dec, rad, 80, float(os.environ.get("TILE", "2")))
    if isinstance(curves, tuple):
        curves = curves[1]
    D = {}
    for k, g in curves.items():
        t = np.asarray(g["hjd"], float); y = np.asarray(g["mag"], float); e = np.asarray(g["magerr"], float)
        pos = (float(np.median(g["ra"])), float(np.median(g["dec"]))) if "ra" in g.colnames else None
        D[k] = (t, y - np.median(y), e, float(np.median(y)), pos)
    for spec in sys.argv[4:]:
        oid, per = spec.split(":"); oid = int(oid); f = 1 / float(per)
        t, y, e, m, pos = D[(oid, "zr")]
        a, da, phi = fit3(t, y, e, f)
        rc = [k for k, v in D.items() if k[1] == "zr" and k[0] != oid and abs(v[3] - m) <= 0.5]
        cs = np.array([fit3(*D[k][:3], f)[:2] for k in rc])
        print("\n%d zr P=%s f=%.6f mag %.2f: A=%.2f+-%.2f mmag S/N %.1f; zr controls %d: S/N >= cand %d, A >= cand %d"
              % (oid, per, f, m, 1e3 * a, 1e3 * da, a / da, len(rc), int((cs[:, 0] / cs[:, 1] >= a / da).sum()),
                 int((cs[:, 0] >= a).sum())))
        if pos is None:
            print("  no positions in cache; cannot find the zg twin"); continue
        best = None
        for k, v in D.items():
            if k[1] != "zg" or v[4] is None: continue
            d = 3600 * np.hypot((v[4][0] - pos[0]) * np.cos(np.radians(pos[1])), v[4][1] - pos[1])
            if d < 1.5 and (best is None or d < best[0]): best = (d, k)
        if best is None:
            print("  no zg object within 1.5 arcsec"); continue
        tg, yg, eg, mg, _ = D[best[1]]
        ag, dag = fit_locked(tg, yg, eg, f, phi)
        gc = [k for k, v in D.items() if k[1] == "zg" and k != best[1] and abs(v[3] - mg) <= 0.5]
        ga = np.array([fit_locked(*D[k][:3], f, phi) for k in gc])
        print("  zg twin %d (%.2f arcsec, mag %.2f, %d pts): phase-locked A_g = %+.2f+-%.2f mmag (A_g/A_r %.2f); "
              "zg controls %d: |A| >= |A_g| in %d, median |A| %.2f mmag"
              % (best[1][0], best[0], mg, len(tg), 1e3 * ag, 1e3 * dag, ag / a, len(gc),
                 int((np.abs(ga[:, 0]) >= abs(ag)).sum()), 1e3 * np.median(np.abs(ga[:, 0]))))


if __name__ == "__main__":
    main()
