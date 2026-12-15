"""Test candidate frequencies with independent Pan-STARRS DR2 measurements.

Run python -m scripts.followup after screening. Catalogue and PS1 queries are
serial cached GETs. No PS1 frequency scan or tuning of periods to those data.
"""
import csv
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import f as f_distribution
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import Table
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers

from newstars import cache, ensemble, period, screen, ztf

OUT = Path("results/followup")
PS1 = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def get(url, params, kind):
    if not cache.cached(url, params, kind=kind):
        time.sleep(2)
    return cache.download(url, params, kind=kind)


def independent(row):
    ra, dec = float(row["ra"]), float(row["dec"])
    gid = int(row["gaia_target"])
    query = ("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,"
             f"phot_variable_flag,has_epoch_photometry FROM gaiadr3.gaia_source WHERE source_id={gid}")
    path = get(GAIA, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), "gaia")
    with path.open() as f:
        gaia, = csv.DictReader(f)
    if int(gaia["source_id"]) != gid:
        raise ValueError("Gaia source mismatch")
    columns = "[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag]"
    path = get(PS1+"mean.csv", dict(ra=ra, dec=dec, radius=2/3600, columns=columns), "ps1")
    with path.open() as f:
        sources = list(csv.DictReader(f))
    pos = SkyCoord(ra, dec, unit="deg")

    def distance(s):
        return pos.separation(SkyCoord(float(s["raMean"]), float(s["decMean"]), unit="deg")).arcsec

    best = min(sources, key=distance)
    if distance(best) > 1.5:
        raise ValueError("No close PS1 counterpart")
    columns = "[objID,filterID,obsTime,ra,dec,psfFlux,psfFluxErr,psfQfPerfect,infoFlag,infoFlag2,infoFlag3]"
    det = get(PS1+"detection.csv", dict(objID=best["objID"], columns=columns), "ps1")
    detections = Table.read(det, format="ascii.csv")
    return gaia, best, distance(best), detections


def photometry(c, pos):
    """Convert positive, good PSF detections to HJD and AB magnitudes."""
    coords = SkyCoord(c["ra"], c["dec"], unit="deg")
    # PS1 DetectionFlags: reject failed, poor, paired, saturated, blended,
    # bad-PSF, defective, cosmic-ray, bad-sky, and off-chip measurements.
    bad = 8 | 16 | 32 | 128 | 256 | 1024 | 2048 | 4096 | 8192 | 65536 | 0xe0000000
    c = c[(pos.separation(coords).arcsec < 1.5) & ((c["infoFlag"].astype(np.int64) & bad) == 0)
          & (c["psfQfPerfect"] >= .85) & (c["psfFluxErr"] > 0)
          & (c["psfFlux"] >= 5*c["psfFluxErr"])]
    mjd = np.asarray(c["obsTime"], float)
    with iers.conf.set_temp("auto_download", False):
        date = Time(mjd, format="mjd", scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
        hjd = date.jd + date.light_travel_time(pos, "heliocentric").to_value("day")
    flux = np.asarray(c["psfFlux"], float)
    mag = 8.90 - 2.5*np.log10(flux)
    err = np.hypot(2.5/np.log(10)*np.asarray(c["psfFluxErr"])/flux, .01)
    return hjd, mag, err, np.asarray(c["filterID"]), np.floor(mjd).astype(int)


def fixed_fit(t, y, err, band, night, p, draws=20000):
    """Common sine/cosine with a separate intercept for each passband.

    Randomize the phase origin independently per night, preserving real
    within-night spacing, residuals, filters and uncertainties. The empirical
    tail is conditional on this period. It is not a blind search probability.
    """
    _, nights = np.unique(night, return_inverse=True)
    theta = 2*np.pi*(t-2450000.)/p
    weights = 1/err**2
    groups = [band == b for b in np.unique(band)]
    dof = len(y)-len(groups)-2
    if dof <= 0 or len(set(night)) < 3:
        raise ValueError("Insufficient independent photometry")

    def center(value):
        for mask in groups:
            w = weights[mask]
            value[..., mask] -= (value[..., mask] @ w / w.sum())[..., None]
        return value

    response = center(y.copy())
    null = np.sum(weights*response**2)

    def gain(phases):
        x = center(np.stack((np.sin(phases), np.cos(phases)), axis=-2))
        gram = (x*weights) @ x.swapaxes(-2, -1)
        rhs = x @ (weights*response)
        coef = np.linalg.solve(gram, rhs[..., None])[..., 0]
        return (rhs*coef).sum(axis=-1), coef, gram

    delta, coeff, gram = gain(theta)
    amp = np.linalg.norm(coeff)
    chi = null-delta
    unit = coeff/amp
    se = np.sqrt((unit @ np.linalg.inv(gram) @ unit) * max(1., chi/dof))
    # Check that one densely observed night cannot carry the amplitude.
    leave_out = []
    for n in np.unique(nights):
        keep = nights != n
        intercepts = [g for g in groups if g[keep].any()]
        design = np.column_stack([*intercepts, np.sin(theta), np.cos(theta)])
        betas = np.linalg.lstsq(design[keep]/err[keep, None], y[keep]/err[keep], rcond=None)[0]
        leave_out.append(np.linalg.norm(betas[-2:]))
    rng = np.random.default_rng(4107)
    exceed = 0
    for start in range(0, draws, 1000):
        offsets = rng.uniform(0, 2*np.pi, (min(1000, draws-start), max(nights)+1))
        random_gain, _, _ = gain(theta + offsets[:, nights])
        exceed += int(np.count_nonzero(random_gain >= delta))
    return dict(period=p, amplitude_mag=amp, error_mag=se, phase_rad=np.arctan2(*coeff),
                null_chi2=null, fit_chi2=chi, dof=dof,
                omit_one_night_amplitude_range=[min(leave_out), max(leave_out)],
                nominal_f_tail=f_distribution.sf(delta/2/(chi/dof), 2, dof),
                night_draws=draws, night_exceed=exceed, night_tail=(1+exceed)/(draws+1))


def twins(curves, p):
    """Check both sides of the search boundary using only ZTF for ranking."""
    models = [LombScargle(np.asarray(c["hjd"])-2450000., np.asarray(c["mag"]), np.asarray(c["magerr"])) for c in curves]
    span = max(np.ptp(c["hjd"]) for c in curves)
    candidates = []
    offsets = [(0, "none", 0.)]
    for label, day in (("sidereal", period.SIDEREAL_DAY), ("solar", 1.)):
        offsets.extend((k, label, k/day) for k in (-1, 1, -2, 2))
    for k, label, offset in offsets:
        center = abs(1/p + offset)
        if center < .01:
            continue

        def score(freq):
            return sum(len(c)*ls.power(freq) for c, ls in zip(curves, models))

        f = minimize_scalar(lambda x: -score(x), bounds=(center-.5/span, center+.5/span),
                            method="bounded", options={"xatol": 1e-11}).x
        candidates.append(dict(shift=k, day=label, period=1/f, score=score(f),
                               powers=[float(ls.power(f)) for ls in models]))
    return sorted(candidates, key=lambda r: -r["score"])


def follow(field, row):
    key = int(row["oid"]), row["band"]
    pos = SkyCoord(float(row["ra"]), float(row["dec"]), unit="deg")
    keys = [k for k, sep in zip(field.keys, pos.separation(field.coords).arcsec)
            if sep <= 1.5 and k in field.eligible]
    keys.sort(key=lambda k: (k != key, k[1] == key[1], -len(field.curves[k])))
    curves = [field.curves[k] for k in keys]
    p = float(row["ls_period"])
    trials = twins(curves, p)
    # Show all three highest-ranked ZTF fits plus the original nomination.
    # These are correlated hypotheses. Report every test, including misses.
    periods = [p] + [t["period"] for t in trials[:3]]
    preferred = trials[0]["period"] if trials[0]["shift"] else p
    phase = ensemble.wave(curves[0], preferred).phase
    checks = []
    for k, c in zip(keys, curves):
        wave = ensemble.wave(c, preferred)
        locked = ensemble.wave(c, preferred, phase)
        measures = field.measure(k, preferred)
        seasons = np.floor((np.asarray(c["hjd"])-2458270)/365.25)
        annual = {}
        for s in np.unique(seasons):
            part = c[seasons == s]
            if len(part) >= 10:
                v = ensemble.wave(part, preferred, phase)
                annual[int(s)] = [len(part), v.amplitude, v.error]
        checks.append(dict(oid=k[0], band=k[1], n=len(c), amplitude=wave.amplitude,
                           error=wave.error, phase_rad=wave.phase, locked_snr=locked.snr,
                           controls=measures["controls"], above=measures["at_least_as_large"],
                           season_n_amplitude_error=annual))
    gaia, source, distance, det = independent(row)
    data = photometry(det, pos)
    return dict(oid=key[0], ra=float(row["ra"]), dec=float(row["dec"]),
                ztf_screen_period=p, ztf_preferred_period=preferred, ztf_curves=checks,
                ztf_daily_comparison=trials, gaia_dr3=gaia, ps1_dr2=source,
                ps1_arcsec=distance, ps1_raw=len(det), ps1_used=len(data[0]),
                ps1_nights=len(set(data[-1])), ps1_span_days=np.ptp(data[0]),
                ps1_fits=[fixed_fit(*data, trial) for trial in periods])


def main():
    OUT.mkdir(exist_ok=True)
    for path in sorted(Path("results").glob("differential_*/candidates.csv")):
        with path.open() as f:
            rows = [r for r in csv.DictReader(f) if r["classification"] == "candidate"]
        if not rows:
            continue
        stats = json.loads(path.with_name("stages.json").read_text())
        cap, *rest = stats["caps"]
        _, raw, _ = ztf.fetch_field(*cap, 80, stats["tile_arcmin"], extra_tiles=[c[:2] for c in rest])
        field = screen.Field(raw)
        for row in rows:
            result = follow(field, row)
            (OUT/f"{row['oid']}.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
            print(row["oid"], result["ps1_fits"], flush=True)


if __name__ == "__main__":
    main()
