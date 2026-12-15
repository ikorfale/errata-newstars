"""Assemble independent Catalina epochs and the union of public ZTF light curves.

Run with NEWSTARS_CACHE_ONLY=1 to reproduce the recorded queries without network
access. The photometry CSVs retain survey uncertainties, before any error floors
or differential corrections used to check period sensitivity.
"""
import hashlib
import json
import os
from pathlib import Path
import re

from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import Table
from astropy.time import Time
from astropy.utils import iers
import numpy as np
import requests

from newstars import cache, ztf

RA, DEC = 149.8367535, 60.0697774
POS = SkyCoord(RA, DEC, unit="deg")
OUT = Path("results/followup")
CSS = "http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_imgN.cgi"


def css_curve(data):
    """Select one master source. Do not treat its noisy positions as new objects."""
    if not len(data) or len(set(data["MasterID"])) != 1:
        raise ValueError("Expected one Catalina counterpart")
    centroid = SkyCoord(np.median(data["RA"]), np.median(data["Dec"]), unit="deg")
    sep = POS.separation(centroid).arcsec
    if not sep <= 2:
        raise ValueError("Distant Catalina counterpart")
    good = ((data["Blend"] == 0) & (data["Flags"] == 0) & (data["FWHM"] > 0)
            & (data["Magerr"] > 0))
    for col in ("MJD", "RA", "Dec", "Mag", "Magerr", "FWHM"):
        good &= np.isfinite(data[col])
    c = data[np.ma.filled(good, False)]
    if not len(c) or len(set(c["FrameID"])) != len(c):
        raise ValueError("Empty or duplicate Catalina exposures")
    c.sort("MJD")
    # CSDR3 labels its timestamp MJD. As in the PS1 check, treat that as
    # observed UTC at the geocentre and use a heliocentric light-time correction.
    with iers.conf.set_temp("auto_download", False):
        t = Time(c["MJD"], format="mjd", scale="utc",
                 location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
        hjd = t.jd + t.light_travel_time(POS, "heliocentric").to_value("day")
    coords = SkyCoord(c["RA"], c["Dec"], unit="deg")
    curve = Table(dict(oid=c["MasterID"], expid=c["FrameID"], hjd=hjd, mjd=c["MJD"],
                       mag=c["Mag"], magerr=c["Magerr"], filtercode=["CSS"] * len(c),
                       ra=c["RA"], dec=c["Dec"], separation_arcsec=POS.separation(coords).arcsec,
                       fwhm=c["FWHM"], exptime=c["exposure"]))
    stats = dict(master_id=int(c["MasterID"][0]), median_position_arcsec=sep, raw=len(data),
                 usable=len(c), nights=len(set(np.floor(c["MJD"]))),
                 median_error_mag=np.median(c["Magerr"]), first_mjd=min(c["MJD"]),
                 last_mjd=max(c["MJD"]), median_epoch_offset_arcsec=np.median(curve["separation_arcsec"]))
    return curve, stats


def ztf_union(releases):
    """A repeated exposure is one vote. Use the most recent cataloguing and flags."""
    by_exposure = {}
    inventory = {}
    for dr, table in sorted(releases.items(), reverse=True):
        raw = len(table)
        before = len(by_exposure)
        for row in table:
            key = int(row["expid"])
            if key in by_exposure:
                other = by_exposure[key]
                if (abs(row["hjd"]-other["hjd"]) > 1e-5 or row["filtercode"] != other["filtercode"]):
                    raise ValueError("Exposure ID reused at another time or filter")
            else:
                by_exposure[key] = {**dict(row), "release": dr}
        inventory[dr] = dict(raw=raw, clean=len(ztf.clean(table)),
                             absent_in_newer=len(by_exposure)-before)
    result = ztf.clean(Table(rows=list(by_exposure.values())))
    result.sort(["oid", "hjd"])
    kept = set(map(int, result["expid"]))
    reflagged = sorted({int(exp) for c in releases.values() for exp in ztf.clean(c)["expid"]} - kept)
    stats = []
    for c in result.group_by("oid").groups:
        pos = SkyCoord(np.median(c["ra"]), np.median(c["dec"]), unit="deg")
        sep = POS.separation(pos).arcsec
        if not sep <= 1.5:
            raise ValueError("Distant ZTF counterpart")
        stats.append(dict(oid=int(c["oid"][0]), band=str(c["filtercode"][0]),
                          median_position_arcsec=sep, clean=len(c),
                          first_mjd=min(c["mjd"]), last_mjd=max(c["mjd"])))
    return result, dict(releases=inventory, distinct_before_quality=len(by_exposure),
                        clean_in_older_release_but_rejected_now=[
                            dict(expid=exp, latest_flags=int(by_exposure[exp]["catflags"]))
                            for exp in reflagged],
                        usable=len(result), curves=stats)


def fetch(url, params=None, *, payload=None):
    """Cache a public query, including a separate record of unsuccessful attempts.

    Unlike successful downloads, failures are only reused when offline. The
    ASAS-SN V2 cone is a read-only POST. Include its payload in the cache key.
    """
    url = requests.Request("GET", url, params=params).prepare().url
    meta = dict(method="GET" if payload is None else "POST", url=url)
    key = url
    if payload is not None:
        meta["json"] = payload
        key += "\n" + json.dumps(payload, sort_keys=True)
    stem = Path("data/cache") / hashlib.sha256(key.encode()).hexdigest()
    path = stem.with_suffix(".photo-v2")
    error = stem.with_suffix(".photo-v2-failure")
    if not path.exists():
        if os.environ.get("NEWSTARS_CACHE_ONLY") == "1":
            if not error.exists():
                raise FileNotFoundError(f"No cached record for {url}")
            return None, dict(**meta, failure=error.read_text().strip())
        path.parent.mkdir(exist_ok=True, parents=True)
        try:
            if payload is None:
                cache.download(url, {}, kind="photo-v2")
            else:
                r = requests.post(url, json=payload, timeout=(20, 60))
                r.raise_for_status()
                path.write_bytes(r.content)
        except requests.RequestException as exc:
            cause = (type(exc).__name__ if exc.response is None
                     else f"HTTP {exc.response.status_code}")
            error.write_text(cause + "\n")
            return None, dict(**meta, failure=cause)
    return path, dict(**meta, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def css_result_url(html):
    # Only follow data downloads on the original public survey host.
    match = re.search(r'href=["\']?(http://nunuku\.caltech\.edu/DataRelease/upload/'
                      r'result_web_file\w+\.csv)[\s>"\']', html)
    if not match or "Photcat DB query" not in html:
        raise ValueError("No CSDR3 Photcat download. Check response before interpreting.")
    return match[1]


def catalina():
    params = dict(RADec=f"{RA} +{DEC}", Rad="0.08333333", IMG="nun", DB="photcat",
                  **{".submit": "Submit"}, OUT="csv", SHORT="long")
    page, search = fetch(CSS, params)
    if not page:
        raise RuntimeError(search)
    data, result = fetch(css_result_url(page.read_text()))
    if not data:
        raise RuntimeError(result)
    curve, stats = css_curve(Table.read(data, format="ascii.csv", exclude_names=["ID"]))
    stats.update(cone_arcsec=5, query=search, download=result,
                 passband="unfiltered, approximately calibrated to V",
                 selection="One MasterID within 2 arcsec by median position. Flags=Blend=0, "
                           "positive FWHM and uncertainty, finite times, coordinates and magnitudes.",
                 time="Archive midpoint MJD taken as UTC, geocentric to heliocentric correction",
                 timing_documentation="http://nunuku.caltech.edu/DataRelease/schema.html",
                 documentation="http://nunuku.caltech.edu/DataRelease/usage_cone.html")
    orphan, extra = fetch(CSS, {**params, "DB": "orphancat"})
    if orphan and "result_web_file" in orphan.read_text():
        raise ValueError("Check additional unmatched CSS detections")
    extra["status"] = "unknown (no usable response)"
    stats["orphancat"] = extra
    return curve, stats


def api_releases():
    # The field search applies BAD_CATFLAGS_MASK=32768 at IRSA. That hides
    # later flag changes, so request every row of the five live collections.
    releases, attempts = {}, {}
    for dr in (24, 23, 22, 21, 20, 19, 18, 25):
        params = dict(POS=f"CIRCLE {RA} {DEC} 0.00055556", BANDNAME="g,r", FORMAT="csv",
                      COLLECTION=f"ztf_dr{dr}")
        if dr not in range(20, 25):
            params = {**ztf._params(RA, DEC, 2), "COLLECTION": f"ztf_dr{dr}"}
        data, attempts[dr] = fetch(ztf.URL, params)
        if data:
            releases[dr] = Table.read(data, format="ascii.csv")
    if not set(range(20, 25)) <= releases.keys():
        raise RuntimeError(f"Incomplete DR20–24 inventory: {attempts}")
    return releases, attempts


def ztf_curves():
    releases, attempts = api_releases()
    curve, stats = ztf_union(releases)
    stats.update(queries=attempts, cone_arcsec=2,
                 documentation="https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html",
                 release_notes="https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf",
                 selection="Retain newest record per expid before ztf.clean. Median positions within 1.5 arcsec. "
                           "All OIDs, including short curves in the secondary grid.")
    return curve, stats


def availability():
    """Distinguish unsuccessful requests, real zero results and access gates."""
    guide, atlas = fetch("https://fallingstar-data.com/forcedphot/apiguide/")
    atlas["status"] = ("account and API token required, no photometry requested"
                       if guide and "token from our username and password" in guide.read_text()
                       else "unknown")
    payload = dict(catalog="master_list", cols=["asas_sn_id", "ra_deg", "dec_deg", "catalog_sources"],
                   format="arrow", download=False)
    url = f"http://asassn-lb01.ifa.hawaii.edu:9006/lookup_cone/radius{5/3600}_ra{RA}_dec{DEC}"
    cone, v2 = fetch(url, payload=payload)
    v2.update(cone_arcsec=5, status="unknown",
              documentation="https://asas-sn.github.io/skypatrol/queries.html")
    if cone:
        import pyarrow.parquet as pq
        v2["rows"] = pq.ParquetFile(cone).metadata.num_rows
        if v2["rows"]:
            raise ValueError("New Sky Patrol results require source matching and photometry download")
        v2["status"] = "empty"
    form, web = fetch("https://asas-sn.osu.edu/")
    web["status"] = ("on-demand form requires reCAPTCHA" if form and "g-recaptcha" in form.read_text()
                     else "unknown")
    alt, database = fetch("https://asas-sn.osu.edu/photometry", dict(ra=RA, dec=DEC, radius="0.10"))
    database.update(cone_arcsec=6, status="unknown")
    if alt and re.search(r"Sources Found:\s*<strong>0</strong>", alt.read_text()):
        database.update(status="empty", rows=0)
    return dict(atlas_forced=atlas, asas_sn_sky_patrol_v2=v2,
                asas_sn_on_demand=web, asas_sn_osu_photometry_database=database)


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    z, z_meta = ztf_curves()
    c, c_meta = catalina()
    report = dict(ra_deg=RA, dec_deg=DEC, ztf=z_meta, crts=c_meta, **availability())
    z.write(OUT/"photometry_v2.csv", format="ascii.csv", overwrite=True)
    c.write(OUT/"photometry_v2_crts.csv", format="ascii.csv", overwrite=True)
    (OUT/"photometry_v2.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
