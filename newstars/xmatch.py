"""VizieR cone matches in J2000 coordinates."""
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.io.votable import parse
import numpy as np
from .cache import download

CATALOGS = {"B/vsx/vsx": "Name", "I/358/vclassre": "Source",
            "J/ApJS/249/18/table2": "ID", "J/ApJS/249/18/table3": "ID",
            "J/AJ/156/241/table4": "ATOID"}
GAIA = "I/355/gaiadr3"


def query(table, ra, dec, radius):
    fields = "Source,Gmag" if table == GAIA else CATALOGS[table]
    params = {"-source": table, "-c": f"{ra:.7f}{dec:+.7f}", "-c.rs": radius,
              "-out": fields, "-out.add": "_RAJ2000,_DEJ2000", "-out.max": "unlimited"}
    for host in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr"):
        path = download(f"https://{host}/viz-bin/votable", params, kind="xml")
        doc = parse(path)
        error = next((info for info in doc.iter_info() if info.name == "Error" or
                      (info.name == "QUERY_STATUS" and info.value != "OK")), None)
        if error is None:
            break
        path.replace(path.with_suffix(".error.xml"))
    else:
        raise RuntimeError(f"VizieR query failed for {table}: {error.value}")
    tables = list(doc.iter_tables())
    if len(tables) != 1 or tables[0].name != table:
        raise RuntimeError(f"Missing VizieR table {table} in {path}")
    return tables[0].to_table(use_names_over_ids=True)


def nearby(rows, position, radius):
    if not len(rows):
        return []
    coords = SkyCoord(rows["_RAJ2000"], rows["_DEJ2000"], unit="deg")
    distances = position.separation(coords).arcsec
    return [(rows[i], float(distances[i])) for i in np.argsort(distances) if distances[i] <= radius]


def crossmatch(positions, radius=3., lookup=query):
    results = []
    for ra, dec in positions:
        position = SkyCoord(ra*u.deg, dec*u.deg)
        matches = []
        for catalog, field in CATALOGS.items():
            for row, dist in nearby(lookup(catalog, ra, dec, radius), position, radius):
                matches.append(dict(catalog=catalog, id=str(row[field]), arcsec=dist))
        sources = nearby(lookup(GAIA, ra, dec, 5.), position, 5.)
        blends = []
        target = None
        if sources and sources[0][1] <= radius:
            nearest = sources[0][0]
            if not np.ma.is_masked(nearest["Gmag"]) and np.isfinite(nearest["Gmag"]):
                target = str(nearest["Source"])
                blends = [dict(id=str(row["Source"]), g=float(row["Gmag"]), arcsec=dist)
                          for row, dist in sources[1:] if row["Gmag"] < nearest["Gmag"]+2.5]
        results.append(dict(known=bool(matches), matches=matches, gaia_target=target, blends=blends))
    return results


def vsx_cap(ra, dec, radius_arcmin):
    """Every VSX entry in a cap with its period (days, masked when unknown) and type."""
    params = {"-source": "B/vsx/vsx", "-c": f"{ra:.7f}{dec:+.7f}", "-c.rm": radius_arcmin,
              "-out": "Name,Period,Type", "-out.add": "_RAJ2000,_DEJ2000", "-out.max": "unlimited"}
    path = download("https://vizier.cfa.harvard.edu/viz-bin/votable", params, kind="xml")
    tables = list(parse(path).iter_tables())
    if len(tables) != 1:
        raise RuntimeError(f"VSX cap query returned {len(tables)} tables: {path}")
    return tables[0].to_table(use_names_over_ids=True)
