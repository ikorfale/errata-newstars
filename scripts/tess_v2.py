"""TESS aperture check across cadences, plus Gaia DR3 astrometry and crowding."""
import json

from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
import numpy as np

from .followup import get
from .tess_check import TESS, amplitude_grid, prepare, read_cutout


def gaia_field(ra, dec, gid):
    """Keep neighbouring source brightnesses as context, not an aperture model."""
    url = "https://vizier.cfa.harvard.edu/viz-bin/votable"
    params = {"-source": "I/355/gaiadr3", "-c": f"{ra:.7f}{dec:+.7f}", "-c.rs": 60,
              "-out": ("Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,Plx,e_Plx,pmRA,e_pmRA,"
                       "pmDE,e_pmDE,pmRApmDEcor,RUWE,VarFlag"), "-out.max": "unlimited"}
    path = get(url, params, "xml")
    table, = parse(path).iter_tables()
    if table.name != params["-source"]:
        raise ValueError("Wrong Gaia catalogue")
    c = table.to_table(use_names_over_ids=True)
    pos = SkyCoord(ra, dec, unit="deg")
    sep = pos.separation(SkyCoord(c["RA_ICRS"], c["DE_ICRS"], unit="deg")).arcsec
    i = int(np.argmin(sep))
    if sep[i] > 1.5 or str(c["Source"][i]) != str(gid):
        raise ValueError("Wrong Gaia counterpart")
    row = c[i]
    corr = row["pmRApmDEcor"]
    pm = np.array([row["pmRA"], row["pmDE"]])
    errors = np.array([row["e_pmRA"], row["e_pmDE"]], float)
    cov = np.outer(errors, errors) * [[1, corr], [corr, 1]]
    mu = np.linalg.norm(pm)
    neighbors = [dict(id=str(c["Source"][j]), G=float(c["Gmag"][j]), arcsec=sep[j],
                      G_flux_ratio=10**(.4*(row["Gmag"]-c["Gmag"][j])))
                 for j in np.argsort(sep) if j != i and not np.ma.is_masked(c["Gmag"][j])]
    return dict(url=url, params=params, cache=path.name, id=str(gid), arcsec=sep[i],
                fields={k: float(row[k]) for k in c.colnames if k not in ("Source", "VarFlag")},
                flag=str(row["VarFlag"]), pm_mas_yr=mu, pm_error=np.sqrt(pm @ cov @ pm)/mu,
                galactic_b_deg=pos.galactic.b.deg, neighbors=neighbors)


def sector_grid(part, period):
    """Aperture amplitude relative to the surrounding noise in this sector."""
    t = part[0]
    span = np.ptp(t)
    cadence = np.median(np.diff(t))
    if span <= 0 or 1/period + 18/span >= .5/cadence:
        raise ValueError("Comparison extends above the cadence Nyquist frequency")
    amps = amplitude_grid([part], 1/period + np.arange(-18, 19)/span)
    background = np.median(np.delete(amps**2, 18))
    if not background > 0:
        raise ValueError("No measurable background")
    # A rectangular integration of one cadence would attenuate the amplitude
    # by this factor. Do not apply a guessed correction for aperture losses.
    return dict(amplitude_e_per_s=amps[18], cadence_s=cadence*86400,
                boxcar_response=np.sinc(cadence/period), span_d=span,
                controls_ge=int(sum(amps >= amps[18]))-1,
                median_control_power=background), amps**2 / background


def coverage(record, periods):
    """Stack local powers, allowing phase and sensitivity to differ by sector."""
    ra, dec = record["ra"], record["dec"]
    sectors = json.loads(get(TESS+"sector", dict(ra=ra, dec=dec), "v2sector").read_text())
    parts = []
    detail = []
    for entry in sectors["results"]:
        sector = int(entry["sector"])
        time, pixels, xy, name = read_cutout(ra, dec, sector)
        part = prepare(time, pixels, xy)
        parts.append(part)
        detail.append(dict(sector=sector, file=name, xy=xy, quality_zero=len(time),
                           used=len(part[0]), aperture_pixels=part[-1], aliases=[]))
    if not parts:
        raise ValueError("No TESS coverage")
    rows = []
    for p in periods:
        scores = []
        for part, info in zip(parts, detail):
            measurement, power = sector_grid(part, p)
            info["aliases"].append(dict(period_days=p, **measurement))
            scores.append(power)
        # At each offset k compare the sum of powers k resolution elements
        # from each sector's test frequency. Correlated ranks, not a p-value.
        stack = np.sum(scores, axis=0)
        rows.append(dict(period_days=p, score=stack[18], controls_ge=int(sum(stack >= stack[18]))-1,
                         control_count=len(stack)-1, scores_by_offset=stack.tolist()))
    return dict(sectors=detail, stacked=rows)
