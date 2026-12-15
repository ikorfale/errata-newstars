from io import BytesIO, StringIO
from zipfile import ZipFile

import pytest

from scripts.scope_v2 import byte_range, cone, field_file


def test_partial_zip_and_spherical_cone():
    archive = BytesIO()
    with ZipFile(archive, "w") as z:
        z.writestr("group/field_1.csv", "x"*100000)
        z.writestr("group/field_817.csv", "ra,dec,period\n150.002,60,.05\n150.003,60,.06\n")
        z.writestr("group/field_821.csv", "x"*100000)
    data = archive.getvalue()
    requests = []

    def fetch(url, start, end, size):
        requests.append((start, end))
        return data[start:end]

    sparse = BytesIO()
    member = field_file(sparse, "mock", len(data), 817, fetch)
    with ZipFile(sparse) as z:
        result = cone(StringIO(z.read(member).decode()), 150., 60.)
    assert sum(b-a for a, b in requests) < len(data)//2
    assert result["scanned"] == 2 and len(result["matches"]) == 1
    assert result["matches"][0]["arcsec"] == pytest.approx(3.6)
    assert result["matches"][0]["minutes"] == 72.


def test_range_cannot_fetch_offline(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("NEWSTARS_CACHE_ONLY", "1")
    with pytest.raises(FileNotFoundError, match="Missing bytes"):
        byte_range("https://example.invalid", 0, 2, 10)
