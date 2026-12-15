"""Five-arcsecond catalogue audit of 817103200000099. Use python -m scripts.novelty_v2.

Queries are serial GETs. Keep failed attempts as separate receipts so that
offline replay distinguishes an unavailable catalogue from a lost cache file.
The check of the eight shortlisted Ofek candidates uses pdftotext (Poppler).
"""
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
import requests

from newstars import cache

RA, DEC, RADIUS = 149.8367535, 60.0697774, 5
POS = SkyCoord(RA, DEC, unit="deg")
CIRCLE = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},{RADIUS}./3600.))"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/votable"
OUT = Path("results/followup/novelty_v2.json")
GAIA_FIELDS = ("source_id,ra,dec,ref_epoch,phot_g_mean_mag,bp_rp,phot_bp_mean_flux_over_error,"
               "phot_rp_mean_flux_over_error,phot_bp_rp_excess_factor,parallax,parallax_error,"
               "pmra,pmra_error,pmdec,pmdec_error,pmra_pmdec_corr,ruwe,phot_variable_flag,"
               "has_epoch_photometry")


def checked(url, params, reader):
    """Return a reproducible result including the exact URL, response hash or failure."""
    request = requests.Request("GET", url, params=params).prepare().url
    record = dict(url=request)
    failure = Path("data/cache") / (sha256(request.encode()).hexdigest() + ".novelty-failure")
    if not cache.cached(url, params, kind="novelty"):
        if os.environ.get("NEWSTARS_CACHE_ONLY") == "1":
            # A missing response *and* missing receipt should abort the replay.
            receipt = json.loads(failure.read_text())
            if receipt.get("url") != request or receipt.get("status") != "unknown":
                raise ValueError("Wrong failure receipt")
            return receipt
        time.sleep(3)
    try:
        path = cache.download(url, params, kind="novelty")
    except requests.RequestException as exc:
        reason = type(exc).__name__
        if exc.response is not None:
            reason = f"HTTP {exc.response.status_code}"
        elif "Connection reset" in str(exc):
            reason = "Connection reset"
        record.update(status="unknown", reason=reason, cache=str(failure),
                      fetched_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"))
        failure.write_text(json.dumps(record))
        return record

    record.update(cache=str(path), sha256=sha256(path.read_bytes()).hexdigest(),
                  fetched_utc=datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)
                  .isoformat(timespec="seconds"))
    try:
        if reader is None:
            raise ValueError("Access probe only, no catalogue rows verified")
        record.update(status="ok", data=reader(path))
    except (ValueError, KeyError, TypeError, csv.Error, OSError, subprocess.CalledProcessError) as exc:
        record.update(status="unknown", reason=str(exc)[:200])
    return record


def cone(rows, ra="ra", dec="dec"):
    """Report offsets from the fixed ZTF position. Reject inconsistent server responses."""
    for row in rows:
        coord = SkyCoord(float(row[ra]), float(row[dec]), unit="deg")
        sep = float(POS.separation(coord).arcsec)
        if not sep <= RADIUS + 1e-5:
            raise ValueError("Invalid coordinate or row outside requested cone")
        row["arcsec"] = sep
    return rows


def csv_rows(path, columns):
    with path.open() as stream:
        reader = csv.DictReader((s for s in stream if s.strip() != "#Table1"), strict=True)
        if reader.fieldnames != columns.split(","):
            raise ValueError(f"Unexpected CSV header {reader.fieldnames}")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError("Truncated or malformed CSV")
    return rows


def votables(path, required):
    """VizieR can omit one requested table or return an error inside an HTTP 200."""
    doc = parse(path)
    status = [i.value for i in doc.iter_info() if i.name == "QUERY_STATUS"]
    if any(v != "OK" for v in status) or any(i.name == "Error" for i in doc.iter_info()):
        raise ValueError("VOTable error or overflow")
    result = {}
    for t in doc.iter_tables():
        name = t.name or "LAMOST"
        if name in result:
            raise ValueError("Duplicate table")
        coords = ("_RAJ2000", "_DEJ2000") if t.name else ("ra", "dec")
        table = t.to_table(use_names_over_ids=True)
        if not set(coords) <= set(table.colnames) or (not t.name and not status):
            raise ValueError("Missing coordinates or spectrum query status")
        rows = [{k: str(row[k]) for k in table.colnames} for row in table]
        result[name] = dict(description=t.description, rows=cone(rows, *coords))
    if not set(required) <= result.keys():
        raise ValueError(f"Missing requested table(s) {sorted(set(required)-result.keys())}")
    return result


def vizier(sources, fields="*", required=None):
    params = {"-source": sources, "-c": f"{RA}{DEC:+}", "-c.rs": RADIUS,
              "-out": fields, "-out.add": "_RAJ2000,_DEJ2000", "-out.max": "unlimited"}
    return checked(VIZIER, params, lambda p: votables(p, required or sources.split(",")))


def tap(query):
    return dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)


def joined_ids(path, tables, ids):
    """A null result is valid only if the left join retained every cone source."""
    columns = [name.split(".")[-1] for name in tables]
    rows = csv_rows(path, ",".join(["source_id", *columns]))
    if {r["source_id"] for r in rows} != set(ids):
        raise ValueError("Gaia outer join lost a source")
    if any(r[k] not in ("", r["source_id"]) for r in rows for k in columns):
        raise ValueError("Inconsistent Gaia source ID")
    return {k: sorted({r[k] for r in rows if r[k]}) for k in columns}


def gaia(log):
    for key, source in (("tables", "tables"), ("source_tables", "columns")):
        query = f"SELECT table_name FROM tap_schema.{source} WHERE table_name LIKE 'gaiadr3.vari%'"
        if source == "columns":
            query += " AND column_name='source_id'"
        log[key] = checked(GAIA, tap(query+" ORDER BY table_name"),
                           lambda p: [r["table_name"] for r in csv_rows(p, "table_name")])
    query = f"SELECT {GAIA_FIELDS} FROM gaiadr3.gaia_source WHERE {CIRCLE}"
    log["cone"] = checked(GAIA, tap(query), lambda p: cone(csv_rows(p, GAIA_FIELDS)))
    tables = log["source_tables"].get("data", [])
    ids = [r["source_id"] for r in log["cone"].get("data", [])]
    if not ids or not tables:
        log["variability"] = dict(status="unknown", reason="Missing Gaia IDs or table list")
        return
    if not all(re.fullmatch(r"gaiadr3\.vari_\w+", t) for t in tables) or not all(s.isdigit() for s in ids):
        raise ValueError("Invalid Gaia schema or identifier")
    # Small batches keep the GET below service limits. Multiple rows per source
    # are possible in epoch products, so collapse the matches by source ID.
    for start in range(0, len(tables), 6):
        group = tables[start:start+6]
        query = "SELECT g.source_id" + "".join(
            f",v{i}.source_id AS {t.split('.')[-1]}" for i, t in enumerate(group))
        query += " FROM gaiadr3.gaia_source AS g" + "".join(
            f" LEFT OUTER JOIN {t} AS v{i} ON v{i}.source_id=g.source_id" for i, t in enumerate(group))
        query += f" WHERE g.source_id IN ({','.join(ids)})"
        log[f"join{start//6+1}"] = checked(GAIA, tap(query), lambda p: joined_ids(p, group, ids))


def galex(path):
    result = json.loads(path.read_text())
    rows = result["data"]
    if (result["status"] != "COMPLETE" or not isinstance(rows, list)
            or result["paging"]["rowsTotal"] != len(rows)
            or not {"nuv_mag", "ra", "dec"} <= {f["name"] for f in result["fields"]}):
        raise ValueError("Incomplete GALEX response")
    return cone(rows)


def vsx(path):
    rows = json.loads(path.read_text())["VSXObjects"]
    if not isinstance(rows, list):
        raise ValueError("Invalid VSX list")
    return cone(rows, "RA2000", "Declination2000")


def ofek_shortlist(path):
    text = subprocess.run(["pdftotext", "-layout", str(path), "-"], text=True,
                          capture_output=True, check=True).stdout
    before, marker, _ = text.partition("Table 5. List of selected short-period")
    coords = re.findall(r"^\s*(\d+\.\d{5})\s+([−-]?\d+\.\d{5})\s+[gr]\s+", before, re.M)
    if not marker or len(coords) != 8:
        raise ValueError("Unrecognized Ofek Table 5")
    positions = SkyCoord([(float(a), float(d.replace("−", "-"))) for a, d in coords], unit="deg")
    sep = POS.separation(positions).arcsec
    return dict(checked=len(sep), within_radius=int(sum(sep <= RADIUS)), nearest_arcsec=float(min(sep)))


def diagnostics(gaia_row, image_rows):
    """First-order random errors only. Include the Gaia PM covariance."""
    pm_ra, pm_dec = (float(gaia_row[k]) for k in ("pmra", "pmdec"))
    pm = math.hypot(pm_ra, pm_dec)
    a = pm_ra * float(gaia_row["pmra_error"])
    b = pm_dec * float(gaia_row["pmdec_error"])
    pm_error = math.sqrt(a*a + b*b + 2*a*b*float(gaia_row["pmra_pmdec_corr"])) / pm
    inv_snr = [1 / float(gaia_row[f"phot_{band}_mean_flux_over_error"]) for band in ("bp", "rp")]
    result = dict(pm_mas_yr=pm, pm_error_mas_yr=pm_error,
                  bp_rp_error_mag=2.5/math.log(10)*math.hypot(*inv_snr))
    clean = [row for row in image_rows if row["clean"] == "1"]
    if len(clean) == 1:
        row = clean[0]
        result["sdss_objID"] = row["objID"]
        for x, y in ("ug", "gr"):
            result[f"{x}_{y}"] = float(row[x+"mag"]) - float(row[y+"mag"])
            result[f"{x}_{y}_error"] = math.hypot(float(row["e_"+x+"mag"]), float(row["e_"+y+"mag"]))
    return result


def ps1_target(rows):
    # ZVAR uses PS1 DR1 IDs. Require repeat detections and a unique close counterpart.
    stars = [row for row in rows if int(row["nDetections"]) > 1 and row["arcsec"] <= 1.5]
    if len(stars) != 1:
        return None
    star = stars[0]
    return dict(objID=star["objID"],
                g_r=float(star["gMeanPSFMag"])-float(star["rMeanPSFMag"]),
                g_r_error=math.hypot(float(star["gMeanPSFMagErr"]), float(star["rMeanPSFMagErr"])))


def collect():
    log = dict(ra_deg=RA, dec_deg=DEC, radius_arcsec=RADIUS,
               galactic_longitude_deg=float(POS.galactic.l.deg), gaia_dr3={})
    gaia(log["gaia_dr3"])
    for host in ("cds.unistra.fr", "cfa.harvard.edu"):
        params = tap(f"SELECT main_id,otype,ra,dec FROM basic WHERE {CIRCLE}")
        log["simbad."+host] = checked(f"https://simbad.{host}/simbad/sim-tap/sync", params,
                                     lambda p: cone(csv_rows(p, "main_id,otype,ra,dec")))
    for host in ("www.aavso.org/vsx", "vsx.aavso.org"):
        params = dict(view="api.list", ra=RA, dec=DEC, radius=RADIUS/3600, format="json")
        log[host] = checked(f"https://{host}/index.php", params, vsx)
    log["vizier"] = vizier("B/vsx/vsx,J/AJ/156/241/table4,J/ApJS/249/18/table2,"
                           "J/ApJS/249/18/table3,J/ApJS/213/9/table3,II/335/galex_ais,V/164/dr5")
    log["xray"] = vizier("J/A+A/588/A103/cat2rxs,J/A+A/682/A34/erass1-m,"
                         "J/A+A/682/A34/erass1-s,J/A+A/682/A34/erass1-h")
    if 0 <= log["galactic_longitude_deg"] < 179.9442:
        log["erosita_de"] = dict(status="unknown", reason="Outside western Galactic hemisphere",
                                 source="https://erosita.mpe.mpg.de/dr2/AllSkySurveyData_dr2/")
    log["specialized"] = vizier(
        "V/162,J/ApJS/273/7,J/MNRAS/524/3769,J/AJ/159/198,J/AJ/162/94,J/ApJS/259/11",
        required=["V/162/dr11l", "V/162/dr11m", "J/ApJS/273/7/table4", "J/MNRAS/524/3769/table1",
                  "J/AJ/159/198/table2", "J/AJ/162/94/table2", "J/ApJS/259/11/table4"])
    for name, prefix in (("lrs", ""), ("mrs", "med")):
        url = f"https://www.lamost.org/dr12/v2.0/{prefix}voservice/conesearch"
        log["lamost_dr12_"+name] = checked(url, dict(RA=RA, DEC=DEC, SR=RADIUS/3600),
                                           lambda p: votables(p, ["LAMOST"]))
    query = ("SELECT s.specObjID,s.ra,s.dec,s.class,s.subclass,s.z FROM "
             f"dbo.fGetNearbySpecObjEq({RA},{DEC},{RADIUS/60}) AS n "
             "JOIN SpecObjAll AS s ON s.specObjID=n.specObjID")
    log["sdss_dr17_spec"] = checked(
        "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch", dict(cmd=query, format="csv"),
        lambda p: cone(csv_rows(p, "specObjID,ra,dec,class,subclass,z")))
    # DR20 ALLSPEC includes SDSS-V. The bounding box encloses this target's
    # 5″ cone and limits the work before the exact spherical distance test.
    query = ("SELECT sdss_id,ra,dec FROM allspec WHERE ra BETWEEN 149.8339 AND 149.8396 "
             f"AND dec BETWEEN 60.0683 AND 60.0712 AND dbo.fDistanceArcMinEq(ra,dec,{RA},{DEC})<={RADIUS/60}")
    log["sdss_dr20_allspec"] = checked(
        "https://skyserver.sdss.org/dr20/SkyServerWS/SearchTools/SqlSearch", dict(cmd=query, format="csv"),
        lambda p: cone(csv_rows(p, "sdss_id,ra,dec")))
    log["sdss_dr16_image"] = vizier("V/154/sdss16", "objID,RA_ICRS,DE_ICRS,SDSS16,SpecObjID,class,"
                                    "umag,e_umag,gmag,e_gmag,rmag,e_rmag,imag,e_imag,zmag,e_zmag,clean")
    gaia_rows = log["gaia_dr3"]["cone"].get("data", [])
    if len(gaia_rows) == 1:
        image = log["sdss_dr16_image"].get("data", {}).get("V/154/sdss16", {})
        log["diagnostics"] = diagnostics(gaia_rows[0], image.get("rows", []))
    request = dict(service="Mast.Galex.Catalog", params=dict(ra=RA, dec=DEC, radius=RADIUS/3600),
                   format="json")
    log["galex"] = checked("https://mast.stsci.edu/api/v0/invoke",
                           dict(request=json.dumps(request, separators=(",", ":"))), galex)
    log["ofek_table5"] = checked("https://arxiv.org/pdf/2007.01537", {}, ofek_shortlist)
    log["ofek_full"] = checked("https://euler1.weizmann.ac.il/catsHTM/", {}, None)
    query = ("SELECT ivoid,res_title FROM rr.resource WHERE 1=ivo_nocasematch(res_title,'%ZTF%') AND "
             "(1=ivo_nocasematch(res_title,'%SRS%') OR 1=ivo_nocasematch(res_title,'%Ofek%') OR "
             "1=ivo_nocasematch(res_title,'%million variable%'))")
    log["registry_titles"] = checked("https://dc.g-vo.org/tap/sync", tap(query),
                                     lambda p: csv_rows(p, "ivoid,res_title"))
    log["irsa_tables"] = checked(
        "https://irsa.ipac.caltech.edu/TAP/sync", tap("SELECT table_name,description FROM tap_schema.tables "
                                                      "WHERE table_name LIKE '%ztf%' OR table_name LIKE '%srs%'"),
        lambda p: csv_rows(p, "table_name,description"))
    log["ztf_srs"] = dict(status="unknown", reason="No separate catalogue endpoint identified")
    columns = "objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr"
    log["ps1_dr1"] = checked("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr1/mean.csv",
                             dict(ra=RA, dec=DEC, radius=RADIUS/3600, columns=f"[{columns}]"),
                             lambda p: cone(csv_rows(p, columns), "raMean", "decMean"))
    source = ps1_target(log["ps1_dr1"].get("data", []))
    if source:
        log["ps1_target"] = source
        log["zvar"] = checked(f"https://api.zvar.caltech.edu/imdiff/object/{source['objID']}", {}, None)
    else:
        log["zvar"] = dict(status="unknown", reason="No unique PS1 DR1 counterpart")
    return log


if __name__ == "__main__":
    os.environ.setdefault("NEWSTARS_ATTEMPTS", "1")
    os.environ.setdefault("NEWSTARS_READ_TIMEOUT", "60")
    OUT.write_text(json.dumps(collect(), indent=2, allow_nan=False)+"\n")
