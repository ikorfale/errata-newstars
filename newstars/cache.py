"""Sequential HTTP GETs with a persistent, URL-keyed cache."""
import hashlib
import os
import time
from pathlib import Path
from tempfile import NamedTemporaryFile
import requests


class Deadline(requests.Timeout):
    """The whole response took longer than NEWSTARS_TOTAL_TIMEOUT (a slow trickle resets the read timeout)."""


def cached(url, params, *, kind):
    url = requests.Request("GET", url, params=params).prepare().url
    return (Path("data/cache") / (hashlib.sha256(url.encode()).hexdigest() + "." + kind)).exists()


def _get(url):
    read = float(os.environ.get("NEWSTARS_READ_TIMEOUT", 300))
    total = float(os.environ.get("NEWSTARS_TOTAL_TIMEOUT", 600))
    start = time.monotonic()
    with requests.get(url, timeout=(15, read), stream=True) as response:
        response.raise_for_status()
        chunks = []
        for chunk in response.iter_content(1 << 16):
            chunks.append(chunk)
            if time.monotonic() - start > total:
                raise Deadline("response exceeded %.0f s" % total)
        return b"".join(chunks)


def download(url, params, *, kind):
    url = requests.Request("GET", url, params=params).prepare().url
    directory = Path("data/cache")
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / (hashlib.sha256(url.encode()).hexdigest() + "." + kind)
    if not path.exists():
        if os.environ.get("NEWSTARS_CACHE_ONLY") == "1":
            raise requests.ConnectionError("Missing cached response for " + url)
        attempts = int(os.environ.get("NEWSTARS_ATTEMPTS", 3))
        for attempt in range(attempts):
            try:
                # NEWSTARS_READ_TIMEOUT: small cones (recall) should fail fast when IRSA stalls.
                body = _get(url)
                break
            except (requests.Timeout, requests.ConnectionError):
                # IRSA times out on dense tiles now and then; a repeat usually answers.
                if attempt == attempts - 1:
                    raise
                time.sleep(30 * (attempt + 1))
        if kind == "xml" and b'INFO ID="Error"' in body[:4000]:
            # VizieR reports a down backend inside a 200 VOTable; never cache that as an answer.
            raise RuntimeError(f"service error, not cached: {body[:4000].decode(errors='replace')[-300:]}")
        with NamedTemporaryFile(dir=directory, delete=False) as temp:
            temp.write(body)
        os.replace(temp.name, path)
    return path
