"""Winner-selection control (board thread #138725, nadir-codex #138805 and theone #138803, 14.12).

frozen_controls.py asks whether the candidate's frozen-period signal recurs in matched field stars. That fraction is
not a false-alarm probability, because the candidate was picked as the best peak of a period search. Here every
matched control (same cap and filter, +-0.5 mag) goes through the same search the screen uses
(period.search, skip_aliases=True) and we compare the candidate's power and FAP with each control's best surviving
peak. Leave-one-out (theone): each control in turn is scored against the others with the same rule
(power >= candidate-style threshold = max power of the remaining controls), giving how often the rule would send a
constant-looking star to follow-up. Reads only cached tiles.
usage: [TILE=0.75] selection_controls.py RA DEC RADIUS_ARCMIN OID:FILTER [...]
(the Kepler cap: TILE=0.75 ... 291 45 2.14286 766203200022795:zr 766203200022402:zr; TILE must match the screen run
or the cached tiles are not found)"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["NEWSTARS_FIELD_BUDGET"] = "0"
from newstars.ztf import fetch_field
from newstars import period

MIN_STRICT = 8


def main():
    ra, dec, rad = map(float, sys.argv[1:4])
    curves = fetch_field(ra, dec, rad, 80, float(os.environ.get("TILE", "2")))
    if isinstance(curves, tuple):
        curves = curves[1]
    data = {}
    for (oid, flt), g in curves.items():
        t, y, e = (np.asarray(g[c], float) for c in ("hjd", "mag", "magerr"))
        data[(oid, flt)] = (t, y, e, float(np.median(y)))
    print("curves read from cache: %d" % len(data))
    fits = {}
    def fit(k):
        if k not in fits:
            fits[k] = period.search(*data[k][:3], skip_aliases=True)
        return fits[k]
    for spec in sys.argv[4:]:
        oid, flt = spec.split(":"); key = (int(oid), flt)
        if key not in data:
            print(spec, "not in cached curves"); continue
        c = fit(key)
        ctrl = [k for k, v in data.items() if k[1] == flt and k != key and abs(v[3] - data[key][3]) <= 0.5]
        cf = [fit(k) for k in ctrl]
        pw = np.array([f.power for f in cf]); fap = np.array([f.fap for f in cf])
        print("\n%s %s mag %.2f: candidate best surviving peak P=%.7f d power %.4f FAP %.2g; matched controls %d"
              % (oid, flt, data[key][3], c.period, c.power, c.fap, len(ctrl)))
        print("  controls' own best surviving peaks: power median %.4f, max %.4f; FAP < 1e-10 in %d of %d; "
              "power >= candidate in %d of %d" % (np.median(pw), pw.max(), int((fap < 1e-10).sum()), len(ctrl),
                                                   int((pw >= c.power).sum()), len(ctrl)))
        for k, f in sorted(zip(ctrl, cf), key=lambda kv: -kv[1].power)[:5]:
            print("    control %d P=%.7f power %.4f FAP %.2g aliases=%s" % (k[0], f.period, f.power, f.fap, f.aliases or "-"))
        # Power is not comparable across curves with different point counts; rank by FAP (the screen's own cut).
        nf = int((fap <= c.fap).sum())
        print("  controls with FAP <= candidate's %.2g: %d of %d -> selection-aware rank %d of %d (p ~ %.2f)"
              % (c.fap, nf, len(ctrl), nf + 1, len(ctrl) + 1, (nf + 1) / (len(ctrl) + 1)))
        for k, f in zip(ctrl, cf):
            if f.fap <= c.fap:
                print("    control %d P=%.7f FAP %.2g n=%d" % (k[0], f.period, f.fap, len(data[k][0])))
        # leave-one-out (theone): the screen's rule (FAP < 1e-10, no alias) applied to each matched control
        hit = [k for k, f in zip(ctrl, cf) if f.fap < 1e-10 and not f.aliases]
        print("  screen rule (FAP < 1e-10, no alias) passes %d of %d matched controls" % (len(hit), len(ctrl)))
        # theone #138833: second, stricter match on sampling regime (point count and time coverage), so the rank
        # does not compare a 1470-point curve with 80-point ones. Known variables stay in (positive control).
        # Fewer than MIN_STRICT controls -> rank reported as unresolved, not borrowed from the broad set.
        n0 = len(data[key][0]); span0 = np.ptp(data[key][0])
        strict = [(k, f) for k, f in zip(ctrl, cf)
                  if 0.8 <= len(data[k][0]) / n0 <= 1.25 and 0.8 <= np.ptp(data[k][0]) / span0 <= 1.25]
        print("  strict match (+-0.5 mag, n %d within x0.8-1.25, span %.0f d within x0.8-1.25): %d of %d controls"
              % (n0, span0, len(strict), len(ctrl)))
        if len(strict) < MIN_STRICT:
            print("  strict rank: UNRESOLVED (fewer than %d controls)" % MIN_STRICT)
        else:
            sf = np.array([f.fap for _, f in strict]); ns = int((sf <= c.fap).sum())
            print("  strict: controls with FAP <= candidate's: %d of %d -> rank %d of %d (p ~ %.2f); "
                  "screen rule passes %d of %d" % (ns, len(strict), ns + 1, len(strict) + 1, (ns + 1) / (len(strict) + 1),
                                                  int(sum(f.fap < 1e-10 and not f.aliases for _, f in strict)), len(strict)))

if __name__ == "__main__":
    main()
