"""Account for all fresh 0.75 arcmin pilot requests, including missing tiles."""
import os

from astropy.coordinates import SkyCoord
import numpy as np

from newstars import screen, ztf
from .validate_screen import OUT

PILOTS = [(75., 30.), (75., 30.0225), (75.0225, 30.), (75.023, 30.012), (310., 28.)]


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    coverage = []
    for ra, dec in PILOTS:
        center = SkyCoord(ra, dec, unit="deg")
        info = dict(ra=ra, dec=dec, radius_arcmin=.75,
                    galactic_lat=center.galactic.b.deg,
                    ecliptic_lat=center.barycentrictrueecliptic.lat.deg,
                    cached=ztf.is_cached(ra, dec, 45.))
        coverage.append(info)
        if not info["cached"]:
            continue
        raw = ztf.read_cone(ra, dec, 45.)
        clean = ztf.clean(raw)
        info.update(measurements=len(raw), clean=len(clean), oids=len(set(raw["oid"])))
        for band in ("zg", "zr"):
            band_data = clean[clean["filtercode"] == band]
            curves = list(band_data.group_by("oid").groups)
            info[band+"_max_points"] = max(map(len, curves), default=0)
            info[band+"_curves"] = sum(len(c) >= screen.MIN_POINTS for c in curves)
            info[band+"_quiet"] = sum(len(c) >= screen.MIN_POINTS
                                      and np.median(c["magerr"]) <= .05
                                      and np.median(abs(c["mag"]-np.median(c["mag"]))) <= .05
                                      for c in curves)
    screen.write(OUT/"pilot_coverage.csv", coverage, list(coverage[0]))
    # Supplement the differential search with the same no-ensemble check
    # used for the narrow VSX cones. This tests how much the first g-band
    # reference shortage might hide without changing the field rules.
    _, raw, _ = ztf.fetch_field(75., 30., .75, screen.MIN_POINTS, .75)
    rows = screen.Field(raw, calibrate=False).screen()
    screen.write(OUT/"pilot_without_ensemble.csv", rows, screen.FIELDS)


if __name__ == "__main__":
    main()
