"""IRSA ZTF light curves grouped by catalogue object and filter."""
import math
import os
import sys
import time
import astropy.units as u
from astropy.coordinates import SkyCoord
import numpy as np
from astropy.table import Table
import requests
from .cache import download, cached

URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def _params(ra, dec, radius_arcsec):
    return {"POS": f"CIRCLE {ra} {dec} {radius_arcsec/3600:.8f}",
            "BANDNAME": "g,r", "FORMAT": "csv", "BAD_CATFLAGS_MASK": "32768"}


def is_cached(ra, dec, radius_arcsec):
    return cached(URL, _params(ra, dec, radius_arcsec), kind="csv")


def read_cone(ra, dec, radius_arcsec):
    if not (0 <= ra < 360 and -90 <= dec <= 90 and 0 < radius_arcsec):
        raise ValueError("Invalid cone centre or radius")
    path = download(URL, _params(ra, dec, radius_arcsec), kind="csv")
    return Table.read(path, format="ascii.csv")


def clean(table):
    good = (table["catflags"] == 0) & (table["magerr"] > 0)
    for column in ("hjd", "mag", "magerr", "ra", "dec"):
        good &= np.isfinite(table[column])
    return table[np.ma.filled(good, False)]


def fetch(ra, dec, radius_arcsec):
    table = clean(read_cone(ra, dec, radius_arcsec))
    return {(int(group["oid"][0]), str(group["filtercode"][0])): group
            for group in table.group_by(["oid", "filtercode"]).groups if len(group) >= 80}


def tiles(centre, radius, limit=2.):
    """Cover a cap with concentric rings of cones (angles in arcminutes)."""
    if radius <= limit:
        yield centre, radius
        return
    rings = math.ceil(radius / limit)
    width = radius / rings
    for i in range(rings):
        distance = (i + .5) * width
        # At most half a tile radius radially and half along the ring.
        count = math.ceil(2 * math.pi * distance / limit)
        for j in range(count):
            yield centre.directional_offset_by(360*j/count*u.deg, distance*u.arcmin), limit


def fetch_field(ra, dec, radius, min_points, tile=2., *, extra_tiles=()):
    if not (0 <= ra < 360 and -90 <= dec <= 90 and 0 < radius <= 10800):
        raise ValueError("Invalid field centre or radius")
    centre = SkyCoord(ra, dec, unit="deg")
    seen = set()
    curves = {}
    missed = []
    # NEWSTARS_FIELD_BUDGET: wall seconds for network fetches; after it, uncached tiles are skipped
    # and counted (13.12: 12 stalled tiles x ~17 min of retries outlived a 3 h job with no output).
    budget = float(os.environ.get("NEWSTARS_FIELD_BUDGET", "inf"))
    start = time.monotonic()
    if tile <= 0 or (extra_tiles and radius != tile):
        raise ValueError("Use a positive tile size and equal-radius cones for a mosaic")
    plan = list(tiles(centre, radius, tile))
    plan.extend((SkyCoord(x, y, unit="deg"), tile) for x, y in extra_tiles)
    for i, (pos, size) in enumerate(plan, 1):
        ra_, dec_ = float(pos.ra.deg), float(pos.dec.deg)
        hit = is_cached(ra_, dec_, size*60)
        if not hit and time.monotonic() - start > budget:
            missed.append((ra_, dec_))
            print("tile %d/%d %.5f %+.5f skipped: field budget %.0f s spent" % (i, len(plan), ra_, dec_, budget),
                  file=sys.stderr, flush=True)
            continue
        t0 = time.monotonic()
        try:
            table = read_cone(ra_, dec_, size*60)
        except (requests.Timeout, requests.ConnectionError) as error:
            # A tile IRSA will not serve after the retries is counted, not fatal.
            missed.append((ra_, dec_))
            print("tile %d/%d %.5f %+.5f missed after %.0f s: %s" % (i, len(plan), ra_, dec_,
                  time.monotonic() - t0, type(error).__name__), file=sys.stderr, flush=True)
            continue
        print("tile %d/%d %.5f %+.5f %s %d rows %.0f s" % (i, len(plan), ra_, dec_, "cached" if hit else "fetched",
              len(table), time.monotonic() - t0), file=sys.stderr, flush=True)
        for group in table.group_by(["oid", "filtercode"]).groups:
            if not len(group):
                continue
            key = int(group["oid"][0]), str(group["filtercode"][0])
            if key in seen:
                continue
            if size < radius:
                coords = SkyCoord(group["ra"], group["dec"], unit="deg")
                if not np.nanmedian(centre.separation(coords).arcmin) <= radius:
                    continue
            seen.add(key)
            curve = clean(group)
            if len(curve) >= min_points:
                curves[key] = curve
    return len({oid for oid, band in seen}), curves, missed
