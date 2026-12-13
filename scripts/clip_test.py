"""#1071: does a candidate's FAP survive 5-sigma (MAD) clipping of outlier epochs?"""
import sys
import numpy as np
from newstars import ztf, period
for arg in sys.argv[1:]:
    ra, dec, oid = arg.split(","); ra, dec, oid = float(ra), float(dec), int(oid)
    for (o, b), c in ztf.fetch(ra, dec, 2.).items():
        if o != oid:
            continue
        t, m, e = (np.asarray(c[x], float) for x in ("hjd", "mag", "magerr"))
        f = period.search(t, m, e, skip_aliases=True)
        med = np.median(m); mad = 1.4826*np.median(abs(m-med)); keep = abs(m-med) < 5*mad
        g = period.search(t[keep], m[keep], e[keep], skip_aliases=True)
        print(oid, b, len(t), "clipped", int((~keep).sum()),
              "P %.5f fap %.1e -> P %.5f fap %.1e  change %.1f dex" % (f.period, f.fap, g.period, g.fap,
                                                                     np.log10(g.fap)-np.log10(f.fap)), flush=True)
