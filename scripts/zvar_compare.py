#!/usr/bin/env python3
"""Compare ZVAR DR1 frequency excisions (arXiv:2611.16166, Appendix B, Table 8) with
newstars.period.alias_flags: how much of the frequency axis each removes, and how many
known periodic variables (VSX periods from the recall samples) each would remove.

Usage: python3 scripts/zvar_compare.py results/recall_*/recall.csv
"""
import csv, sys
import numpy as np
sys.path.insert(0, ".")
from newstars.period import alias_flags

FD, FL, FY = 1.0027372, 0.036601, 0.0027378
ZVAR = ([(FD, 5e-2), (FD/2, 2e-2), (FD/3, 1e-2), (FD/4, 1e-2), (FD/5, 1e-2), (2*FD/3, 2e-2),
         (3*FD/2, 2e-2), (4*FD/3, 2e-2), (5*FD/2, 2e-2), (7*FD/2, 2e-2)]
        + [(k*FD, 5e-2) for k in range(2, 11)]
        + [(FY, 2.5e-4), (FY/2, 1.25e-4), (FY/3, 8.35e-5), (FY/4, 6.25e-5), (FY/5, 5e-5),
           (2*FY, 2.5e-4), (3*FY, 2.5e-4), (4*FY, 2.5e-4), (FL, 5e-3)])

def zvar_cut(f):
    return any(abs(f - f0) <= df for f0, df in ZVAR)

def mine_cut(f):
    return bool(alias_flags(1 / f))

# 1. share of the frequency axis removed, 0.1-10 c/d (periods 0.1-10 d), and 1-10 c/d
for lo, hi in [(0.1, 10.0), (1.0, 10.0), (0.1, 1.0)]:
    g = np.linspace(lo, hi, 200001)
    z = np.fromiter((zvar_cut(f) for f in g), bool, len(g))
    m = np.fromiter((mine_cut(f) for f in g), bool, len(g))
    print("%.1f-%.1f c/d: ZVAR removes %.2f%%, mine %.2f%%, both %.2f%%, only mine %.2f%%" % (
        lo, hi, 100*z.mean(), 100*m.mean(), 100*(z & m).mean(), 100*(m & ~z).mean()))

# 2. the systematic that fooled me: 5 f_sid - 2 f_yr
f = 1 / 0.1996745
print("0.1996745 d (5 f_sid - 2 f_yr = %.6f c/d): ZVAR cut %s, mine %s" % (f, zvar_cut(f), mine_cut(f)))

# 3. known variables: VSX period P, and P/2 (where ZTF often lands for eclipsing binaries)
rows = [r for p in sys.argv[1:] for r in csv.DictReader(open(p))]
seen, n, zc, mc = set(), 0, [], []
for r in rows:
    try:
        P = float(r["vsx_period"])
    except ValueError:
        continue
    if r["name"] in seen or not 0.05 <= P <= 1000:
        continue
    seen.add(r["name"]); n += 1
    for lab, cut, acc in [("zvar", zvar_cut, zc), ("mine", mine_cut, mc)]:
        hit = [x for x in (P, P/2) if cut(1/x)]
        if hit:
            acc.append("%s %s P=%.6g" % (r["name"], r["type"], P))
print("known periodic variables (unique VSX names, 0.05-1000 d): %d" % n)
print("  removed at P or P/2 by ZVAR: %d" % len(zc)); [print("    " + s) for s in zc]
print("  removed at P or P/2 by mine: %d" % len(mc)); [print("    " + s) for s in mc]
