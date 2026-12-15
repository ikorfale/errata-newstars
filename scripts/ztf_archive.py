"""Audit superseded IRSA bulk light curves against the five live API releases.

Run python -m scripts.ztf_archive after scripts.photometry_v2. The initial
download needs pyarrow for DR5–19. Offline replay uses only the small target
extracts and the API CSV. The early compressed text files have no index, so
read the tar member sequentially and stop once both bands have been found.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import tarfile
from tempfile import NamedTemporaryFile

import numpy as np
import requests

from newstars import cache
from .photometry_v2 import RA, DEC, OUT, api_releases

ROOT = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr"
FIELDS = {817: "c03_q2", 1821: "c11_q1"}


def near(ra, dec):
    # Tiny-angle cut on master-source positions in the two known fields.
    return np.hypot((ra-RA)*np.cos(np.deg2rad(DEC)), dec-DEC)*3600 <= 1.5


def text_curves(file):
    """Return nearby g and r records from a block stream, preserving full rows."""
    tail = b""
    curves = []
    while True:
        chunk = file.read(1 << 20)
        records = (tail + chunk).split(b"\n#")
        if chunk:
            tail = records.pop()
        for record in records:
            head, _, epochs = record.partition(b"\n")
            fields = head.lstrip(b"# ").split()
            if not fields:
                continue
            oid, n, fid, field, _, ra, dec = fields
            if fid not in (b"1", b"2") or not near(float(ra), float(dec)):
                continue
            values = [row.split() for row in epochs.splitlines() if row.strip()]
            if len(values) != int(n):
                raise ValueError("Incorrect epoch count in archived light curve")
            curves.append(dict(oid=int(oid), field=int(field), band="zg" if fid == b"1" else "zr",
                               ra=float(ra), dec=float(dec), hmjd=[float(r[0]) for r in values],
                               mag=[float(r[1]) for r in values], magerr=[float(r[2]) for r in values],
                               flags=[int(r[-1]) for r in values], low_precision=False))
            if len({c["band"] for c in curves}) == 2:
                return curves
        if not chunk:
            return curves


def download_text(url):
    with requests.get(url, stream=True, timeout=(15, 90)) as response:
        response.raise_for_status()
        with tarfile.open(fileobj=response.raw, mode="r|gz", bufsize=1 << 18) as tar:
            member = tar.next()
            if not member or not member.isfile() or not member.name.endswith(".txt"):
                raise ValueError(f"Unexpected archive format at {url}")
            with tar.extractfile(member) as f:
                curves = text_curves(f)
        return dict(curves=curves, bytes_read=response.raw.tell(),
                    archive_bytes=int(response.headers["Content-Length"]))


def download_parquet(url):
    import pyarrow.parquet as pq
    try:
        path = cache.download(url, {}, kind="parquet")
    except requests.HTTPError as exc:
        if exc.response.status_code != 404:
            raise
        directory, name = url.rsplit("/", 1)
        files = cache.download(directory+"/", {}, kind="ztflist").read_text()
        if ".parquet" not in files or name in files:
            raise
        return dict(curves=[], status="absent from directory", listing=directory+"/")
    t = pq.read_table(path)
    selected = np.flatnonzero(near(np.asarray(t["objra"], float), np.asarray(t["objdec"], float)))
    if len(selected) > 1:
        raise ValueError(f"Ambiguous archive counterpart in {url}")
    low_precision = t["hmjd"].type.value_type.bit_width == 32
    curves = []
    for i in selected:
        c = t.slice(int(i), 1).to_pylist()[0]
        curves.append(dict(oid=c["objectid"], field=c["fieldid"], band={1: "zg", 2: "zr"}[c["filterid"]],
                           ra=c["objra"], dec=c["objdec"], hmjd=c["hmjd"], mag=c["mag"],
                           magerr=c["magerr"], flags=c["catflags"], low_precision=low_precision))
    return dict(curves=curves, archive_bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def extract(url):
    """Only persist a complete extraction. Failed calls remain retryable."""
    path = Path("data/cache") / (hashlib.sha256(url.encode()).hexdigest() + ".ztftarget")
    if not path.exists():
        if os.environ.get("NEWSTARS_CACHE_ONLY") == "1":
            raise FileNotFoundError(f"Missing cached target extract from {url}")
        result = (download_text if url.endswith(".tar.gz") else download_parquet)(url)
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
            json.dump(dict(url=url, **result), f, allow_nan=False)
        os.replace(f.name, path)
    return json.loads(path.read_text())


def sources(dr):
    directory = f"{ROOT}{dr}/"
    if dr < 5:
        page = cache.download(directory, {}, kind="ztflist").read_text()
        # The early tar filenames encode field footprints. Search all whose
        # bounding rectangles include this target, even if an OID changed.
        pattern = (r'href="(field\d+_ra([-\d.]+)to([-\d.]+)_dec'
                   r'([-\d.]+)to([-\d.]+)\.tar\.gz)"')
        matches = [name for name, x0, x1, y0, y1 in re.findall(pattern, page)
                   if float(x0) <= RA <= float(x1) and float(y0) <= DEC <= float(y1)]
        if not matches:
            raise ValueError(f"No matching fields at {directory}")
        for name in matches:
            yield directory+name
    else:
        for field, sensor in FIELDS.items():
            folder = f"{field//1000}/field{field:0{4 if dr < 8 else 6}d}/"
            for band in ["zg", "zr"]:
                yield f"{directory}{folder}ztf_{field:06d}_{band}_{sensor}_dr{dr}.parquet"


def compare_curve(curve, latest, dr):
    """Require a distinct later observation for every usable historical point.

    DR1 times here are half an exposure earlier than the current HJD. DR5–7
    have float32 HMJD and cannot resolve some close pairs by time alone.
    Compare magnitudes as well. The first text releases used a different
    photometric calibration, so demand a tight time match there.
    """
    band, field = curve["band"], curve["field"]
    current = latest[(latest["filtercode"] == band) & (latest["field"] == field)]
    times = np.asarray(current["hjd"]) - 2400000.5
    if dr == 1:
        times -= np.asarray(current["exptime"]) / 172800
    t, m, err, flags = (np.asarray(curve[k]) for k in ("hmjd", "mag", "magerr", "flags"))
    good = (flags == 0) & (err > 0) & np.isfinite(t) & np.isfinite(m) & np.isfinite(err)
    dt = abs(t[good, None] - times)
    dm = abs(m[good, None] - np.asarray(current["mag"]))
    # Five decimal places in HMJD, plus half a float32 unit where applicable.
    tol = .000006 + (float(np.spacing(np.float32(58000))) / 2 if curve["low_precision"] else 0)
    mag_tol = .05 if dr == 1 else (.00051 if dr < 5 else .00001)
    matches = (dt <= tol) & (dm <= mag_tol)
    if not np.all(matches.sum(axis=1) == 1) or np.any(matches.sum(axis=0) > 1):
        raise ValueError(f"New or ambiguous epoch in DR{dr}, {field} {band}. Inspect before fitting.")
    row, col = np.nonzero(matches)
    flagged = current[col][current["catflags"][col] != 0]
    info = dict(oid=curve["oid"], field=field, band=band, raw=len(t), clean=int(good.sum()),
                matched=len(row), now_flagged=len(flagged),
                max_abs_time_residual_seconds=float(np.max(dt[row, col], initial=0.)*86400),
                max_abs_magnitude_change=float(np.max(dm[row, col], initial=0.)))
    return info, set(map(int, flagged["expid"]))


def audit(latest):
    requests_log, newly_flagged = [], set()
    additional = 0
    for dr in range(1, 20):
        for url in sources(dr):
            response = extract(url)
            curves = response.pop("curves")
            rows = []
            for curve in curves:
                stats, flagged = compare_curve(curve, latest, dr)
                additional += stats["clean"] - stats["matched"]
                newly_flagged |= flagged
                rows.append(stats)
            requests_log.append(dict(release=dr, **response, curves=rows))
    return dict(ra_deg=RA, dec_deg=DEC, master_radius_arcsec=1.5,
                fields=FIELDS, api_reference="DR24 before flag cuts (photometry_v2.json)",
                comparison="One-to-one, same field and band, flags=0 with finite measurements "
                           "and positive errors. HMJD within 0.000006 d, allowing the measured "
                           "half-exposure offset in DR1 and half a float32 step in DR5–7. "
                           "Magnitude tolerance 0.05 in DR1, 0.00051 in DR2–4, 0.00001 otherwise.",
                additional_clean_epochs=additional, earlier_clean_now_flagged=sorted(newly_flagged),
                files=requests_log)


def main():
    tables, _ = api_releases()
    report = audit(tables[24])
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT/"photometry_v2_archive.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
