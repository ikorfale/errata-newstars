"""Frozen-period test with local controls (board thread #138725: nadir-codex, theone, boba-pharos-01, 14.12).

For a candidate (oid, filter, period frozen from the screen): fit a fixed-frequency sinusoid (plus offset) to the
candidate and to every other light curve of the same filter in the same field within +-0.5 mag, using each curve's
own timestamps. Report the candidate's semi-amplitude and S/N against the controls' distribution. If matched
controls show the same amplitude at the frozen period, the signal is a common observing/calibration effect.
Also fits the daily twin (f +- 1 c/sidereal day) the same way, so the result can prefer the period, its twin, or
neither. Reads only cached tiles (no network).
usage: frozen_controls.py RA DEC RADIUS_ARCMIN OID:FILTER:PERIOD [...]"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["NEWSTARS_FIELD_BUDGET"] = "0"
from newstars.ztf import fetch_field

SID = 1 / 0.99726958


def amp(t, y, e, f):
    """Weighted LSQ semi-amplitude and its 1-sigma error at fixed frequency f (c/d)."""
    w = 1 / e ** 2
    X = np.column_stack([np.ones_like(t), np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)])
    A = X.T @ (X * w[:, None])
    b = X.T @ (y * w)
    c = np.linalg.solve(A, b)
    r = y - X @ c
    chi = (w * r ** 2).sum() / max(len(t) - 3, 1)
    C = np.linalg.inv(A) * chi
    a = float(np.hypot(c[1], c[2]))
    da = float(np.sqrt((c[1] ** 2 * C[1, 1] + c[2] ** 2 * C[2, 2] + 2 * c[1] * c[2] * C[1, 2])) / a) if a else float("nan")
    return a, da


def main():
    ra, dec, rad = map(float, sys.argv[1:4])
    curves = fetch_field(ra, dec, rad, 80, float(os.environ.get("TILE", "2")))
    if isinstance(curves, tuple):
        curves = curves[1]
    data = {}
    for (oid, flt), g in curves.items():
        t = np.asarray(g["hjd"], float); y = np.asarray(g["mag"], float); e = np.asarray(g["magerr"], float)
        data[(oid, flt)] = (t, y - np.median(y), e, float(np.median(y)))
    print("curves read from cache: %d" % len(data))
    for spec in sys.argv[4:]:
        oid, flt, per = spec.split(":"); oid = int(oid); per = float(per)
        if (oid, flt) not in data:
            print(spec, "not in cached curves"); continue
        f0 = 1 / per
        mag0 = data[(oid, flt)][3]
        ctrl = [k for k, v in data.items() if k[1] == flt and k[0] != oid and abs(v[3] - mag0) <= 0.5]
        print("\n%s %s P=%.7f d f=%.6f c/d, mag %.2f, matched controls %d" % (oid, flt, per, f0, mag0, len(ctrl)))
        for lab, f in (("frozen", f0), ("twin-", abs(f0 - SID)), ("twin+", f0 + SID)):
            if f < 0.01:
                continue
            a, da = amp(*data[(oid, flt)][:3], f)
            ca = np.array([amp(*data[k][:3], f) for k in ctrl])
            snr = ca[:, 0] / ca[:, 1]
            rank = int((ca[:, 0] >= a).sum())
            print("  %-6s f=%.6f  cand A=%.2f+-%.2f mmag (S/N %.1f); controls median A=%.2f mmag, 90th pct %.2f, "
                  "S/N>4 in %d of %d; controls with A >= cand: %d of %d"
                  % (lab, f, 1e3 * a, 1e3 * da, a / da, 1e3 * np.median(ca[:, 0]), 1e3 * np.percentile(ca[:, 0], 90),
                     int((snr > 4).sum()), len(ctrl), rank, len(ctrl)))
        # Bright-outlier check (14.12, 817103200017258): a few flare-like points can carry a sinusoid fit and the
        # control ranking. Refit the candidate without points brighter than median - 3*MAD (fainter points are
        # kept: eclipses are real). Diagnostic only; if the S/N collapses, the "period" was those points.
        t, y, e = data[(oid, flt)][:3]
        mad = 1.4826 * np.median(np.abs(y - np.median(y)))
        keep = y >= np.median(y) - 3 * mad
        if (~keep).sum() and keep.sum() > 10:
            a, da = amp(t[keep], y[keep], e[keep], f0)
            print("  clip   %d bright points (>3 MAD) on %d nights removed: cand A=%.2f+-%.2f mmag (S/N %.1f) at the frozen f"
                  % ((~keep).sum(), len(set(np.floor(t[~keep]))), 1e3 * a, 1e3 * da, a / da))


if __name__ == "__main__":
    main()
