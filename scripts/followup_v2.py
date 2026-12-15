"""Re-test the three published ZTF alternatives without tuning on other surveys.

Run after scripts.photometry_v2. NEWSTARS_CACHE_ONLY=1 prevents requests.
"""
import json

from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
from astropy.time import Time
import numpy as np

from newstars import ensemble
from .alias_test import compare, shape
from .followup import OUT, get, independent, photometry, fixed_fit
from .tess_v2 import coverage, gaia_field

OID = 817103200000099
PTF = "https://irsa.ipac.caltech.edu/TAP/sync"
QUERY = ("SELECT * FROM ptf_lightcurves WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         "CIRCLE('ICRS',149.8367535,60.0697774,0.001388889))")


def frozen():
    first = json.loads((OUT/f"{OID}.json").read_text())
    periods = sorted(row["period"] for row in first["ztf_daily_comparison"][:3])
    return first, periods


def ptf_data(table, pos):
    """Use calibrated PTF photometry with the survey's good-source flag."""
    coords = SkyCoord(table["ra"], table["dec"], unit="deg")
    sep = pos.separation(coords).arcsec
    good = ((sep <= 1.5) & (table["goodflag"] == 1) & (table["photcalflag"] == 1)
            & (table["magerr_auto"] > 0) & (table["qaflags"] == 0))
    for k in ("hmjd", "mag_autocorr", "magerr_auto"):
        good &= np.isfinite(table[k])
    c = table[np.ma.filled(good, False)]
    if len(set(c["pid"])) != len(c) or not set(c["fid"]) <= {1, 2}:
        raise ValueError("Duplicate PTF image or unknown filter")
    bands = np.where(c["fid"] == 1, "g", "R")
    data = (np.asarray(c["hmjd"])+2400000.5, np.asarray(c["mag_autocorr"]),
            np.asarray(c["magerr_auto"]), bands, np.asarray(c["nid"]))
    return data, dict(raw=len(table), used=len(c), max_object_arcsec=max(sep[good]),
                      oids=[str(s) for s in np.unique(c["oid"])], url=PTF, query=QUERY)


def ps1_data(det, pos):
    # MAST's PS1 FAQ specifies TAI midpoint MJDs. The v1 helper expects
    # UTC and then applies the heliocentric light-travel correction.
    det = det.copy()
    det["obsTime"] = Time(det["obsTime"], format="mjd", scale="tai").utc.mjd
    return photometry(det, pos)


def table_data(c):
    return (*(np.asarray(c[k]) for k in ("hjd", "mag", "magerr", "filtercode")),
            np.floor(c["mjd"]).astype(int))


def survey(data, periods):
    report = compare(*data, periods)
    for trial in report["trials"]:
        check = fixed_fit(*data, trial["period_days"])
        trial["night_phase_tail_against_constant"] = check["night_tail"]
        trial["phase_draws"] = check["night_draws"]
        trial["drop_night_range_mag"] = check["omit_one_night_amplitude_range"]
    return report


def ztf_fit(raw, periods, mean):
    """Share a frequency, give each filter a waveform and each OID a mean."""
    c = vstack([ensemble.robust_curve(group) for group in raw.group_by("oid").groups])
    data = table_data(c)
    oid = np.asarray(c["oid"])
    report = compare(*data, periods, groups=oid, split=True)
    report["before_clipping"] = len(raw)
    report["used_by_oid"] = {str(k): int(sum(oid == k)) for k in np.unique(oid)}
    best = min(report["trials"], key=lambda r: r["fit_chi2"])
    report["shape"] = shape(*data, best["period_days"], groups=oid)
    g, r = (best["amplitudes"][k] for k in ("zg", "zr"))
    amp = g["semi_mag"]/r["semi_mag"]
    report["g_over_r"] = amp
    report["g_over_r_error"] = amp*np.hypot(g["error_mag"]/g["semi_mag"], r["error_mag"]/r["semi_mag"])
    report["g_full_sinusoid_mag"] = 2*g["semi_mag"]
    report["phase_difference_cycles"] = ((g["phase_rad"]-r["phase_rad"])/(2*np.pi)+.5) % 1 - .5
    # A sensitivity check retains brightenings and takes quoted errors literally.
    uncut = compare(*table_data(raw), periods, groups=raw["oid"], split=True)
    report["no_robust_cleaning"] = uncut
    # Detection near the flux limit can preferentially select bright phases.
    # Restrict by image depth, independently of the observed target magnitude.
    reference = np.where(raw["filtercode"] == "zg", float(mean["gMeanPSFMag"]),
                         float(mean["rMeanPSFMag"]))
    deep = raw[raw["limitmag"] >= reference+.30]
    report["depth_margin_mag"] = .30
    report["deeper_images"] = compare(*table_data(deep), periods, groups=deep["oid"], split=True)
    return report


def sx_phe(periods, g, mu, latitude):
    """Conditional predictions, assuming fundamental pulsation and zero extinction."""
    rows = []
    for p in periods:
        color = .247*np.log10(p)+.342
        absolute = -2.719*np.log10(p)-.529
        kpc = 10**((g-absolute)/5-2)
        rows.append(dict(period_days=p, predicted_g_minus_r=color, absolute_g=absolute,
                         kpc=kpc, z_kpc=kpc*np.sin(np.deg2rad(latitude)),
                         transverse_km_s=4.74047*mu*kpc))
    return dict(source="https://arxiv.org/pdf/2303.07554", equations=[1, 6],
                assumptions="fundamental mode, zero extinction, PS1 mean g",
                rms_color_mag=.049, rms_absolute_g_mag=.135, trials=rows)


def main():
    first, periods = frozen()
    ra, dec = first["ra"], first["dec"]
    pos = SkyCoord(ra, dec, unit="deg")
    gid = first["gaia_dr3"]["source_id"]
    gaia, mean, distance, det = independent(dict(ra=ra, dec=dec, gaia_target=gid))
    ps1 = ps1_data(det, pos)
    path = get(PTF, dict(QUERY=QUERY, FORMAT="csv"), "ptf")
    ptf, meta = ptf_data(Table.read(path, format="ascii.csv"), pos)
    css = Table.read(OUT/"photometry_v2_crts.csv", format="ascii.csv")
    ztf = Table.read(OUT/"photometry_v2.csv", format="ascii.csv")
    report = dict(oid=OID, ra=ra, dec=dec, periods_days=periods, periods_min=[1440*p for p in periods],
                  gaia=gaia_field(ra, dec, gid), has_epoch_photometry=gaia["has_epoch_photometry"],
                  ps1_mean=mean, ps1_raw=len(det), ps1_arcsec=distance,
                  ps1_g_minus_r=float(mean["gMeanPSFMag"])-float(mean["rMeanPSFMag"]),
                  ztf=ztf_fit(ztf, periods, mean), ps1=survey(ps1, periods),
                  crts=survey(table_data(css), periods), ptf=survey(ptf, periods),
                  ptf_source=dict(meta, cache=path.name), tess=coverage(first, periods))
    # Compare the same colours as ZTF without adding independent votes.
    gr = np.isin(ps1[3], [1, 2])
    report["ps1_gr_only"] = survey(tuple(x[gr] for x in ps1), periods)
    report["sx_phe_hypothesis"] = sx_phe(periods, float(mean["gMeanPSFMag"]),
                                          report["gaia"]["pm_mas_yr"], report["gaia"]["galactic_b_deg"])
    (OUT/f"{OID}_v2.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for key in ("ztf", "ps1", "crts", "ptf"):
        print(key, [(round(t["minutes"], 2), round(t["delta_to_best"], 2), round(t["alias_tail"], 5))
                    for t in report[key]["trials"]])


if __name__ == "__main__":
    main()
