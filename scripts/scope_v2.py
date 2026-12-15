"""Read just the matching SCoPe field from the public RA-binned Zenodo ZIP."""
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
import os
from pathlib import Path
from tempfile import TemporaryFile, NamedTemporaryFile
import time
from zipfile import ZipFile

import requests

from .followup import get, OUT

RECORD = "https://zenodo.org/api/records/19135641"
FIELDS = "https://zenodo.org/records/19135641/files/fields.json"


def byte_range(url, start, stop, size):
    """An HTTP range is part of the cache key. Reject ignored or truncated ranges."""
    key = f"bytes={start}-{stop-1}"
    path = Path("data/cache") / (sha256((url+key).encode()).hexdigest()+".scope")
    if not path.exists():
        if os.environ.get("NEWSTARS_CACHE_ONLY") == "1":
            raise FileNotFoundError(f"Missing {key} of {url}")
        time.sleep(2)
        with requests.get(url, headers={"Range": key}, stream=True, timeout=(15, 90)) as r:
            r.raise_for_status()
            if r.status_code != 206 or r.headers.get("Content-Range") != f"bytes {start}-{stop-1}/{size}":
                raise ValueError("Invalid range from Zenodo")
            with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
                for chunk in r.iter_content(1 << 17):
                    temp.write(chunk)
            if os.stat(temp.name).st_size != stop-start:
                os.unlink(temp.name)
                raise ValueError("Incomplete response")
            os.replace(temp.name, path)
    return path.read_bytes()


def field_file(z, url, size, field, fetch=byte_range):
    """Populate a sparse file with the central directory and one compressed CSV."""
    start = max(0, size - 65536)
    z.seek(start)
    z.write(fetch(url, start, size, size))
    with ZipFile(z) as archive:
        info, = (m for m in archive.infolist() if m.filename.endswith(f"/field_{field}.csv"))
        start = info.header_offset
        stop = min([m.header_offset for m in archive.infolist() if m.header_offset > start] + [size])
    z.seek(start)
    z.write(fetch(url, start, stop, size))
    return info.filename


def source():
    fields = json.loads(get(FIELDS, {}, "scope").read_text())
    record = json.loads(get(RECORD, {}, "scope").read_text())
    group, = (k for k, ids in fields.items() if 817 in ids)
    info, = (f for f in record["files"] if f["key"] == group+".zip")
    return info, [k for k, ids in fields.items() if 1821 in ids]


def cone(stream, ra, dec, radius=5.):
    """Parse every field row and retain positions within the spherical cone."""
    from astropy.coordinates import SkyCoord

    target = SkyCoord(ra, dec, unit="deg")
    rows = csv.reader(stream)
    header = next(rows)
    ira, idec = header.index("ra"), header.index("dec")
    matches = []
    scanned = 0
    for row in rows:
        scanned += 1
        y = float(row[idec])
        if abs(y-dec) > radius/3600:
            continue
        sep = target.separation(SkyCoord(float(row[ira]), y, unit="deg")).arcsec
        if sep <= radius:
            entry = dict(zip(header, row, strict=True))
            matches.append(dict(arcsec=sep, minutes=1440*float(entry["period"]), **entry))
    if not scanned:
        raise ValueError("Empty SCoPe member")
    return dict(ra=ra, dec=dec, radius_arcsec=radius, scanned=scanned, matches=matches)


def main():
    info, secondary = source()
    url = info["links"]["self"]
    with TemporaryFile() as z:
        member = field_file(z, url, info["size"], 817)
        with ZipFile(z) as archive, archive.open(member) as data:
            result = cone(TextIOWrapper(data), 149.8367535, 60.0697774)
            result.update(record=RECORD, fields=FIELDS, archive_url=url, member=member,
                          crc32=hex(archive.getinfo(member).CRC), field_1821_archives=secondary)
    (OUT/"scope_v2.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(result["scanned"], [(m["_id"], m["arcsec"], m["minutes"]) for m in result["matches"]])


if __name__ == "__main__":
    main()
