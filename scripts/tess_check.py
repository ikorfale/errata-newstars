"""Inspect independent TESSCut images at periods selected solely from ZTF.

Run after scripts.followup. Use the two consecutive 200-second sectors for
each of the two archived candidates. Save per-sector and combined results.
"""
from io import BytesIO
import json
from zipfile import ZipFile

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from .followup import OUT, get

TESS = "https://mast.stsci.edu/tesscut/api/v0.1/"
SECTORS = {564212100019929: (71, 72), 817103200000099: (74, 75)}


def read_cutout(ra, dec, sector):
    path = get(TESS+"astrocut", dict(ra=ra, dec=dec, y=7, x=7, sector=sector), "zip")
    with ZipFile(path) as z:
        name, = [n for n in z.namelist() if n.endswith(".fits")]
        with fits.open(BytesIO(z.read(name))) as hdus:
            xy = WCS(hdus[2].header).world_to_pixel(SkyCoord(ra, dec, unit="deg"))
            data = hdus[1].data
            ok = data["QUALITY"] == 0
            return (np.asarray(data["TIME"][ok], float), np.asarray(data["FLUX"][ok], float),
                    tuple(map(float, xy)), name)


def prepare(t, pixels, xy):
    """Small fixed sky aperture and nuisance regressors from outside it."""
    y, x = np.indices(pixels.shape[1:])
    r = np.hypot(x-xy[0], y-xy[1]).ravel()
    inside, outer = r <= 1.1, r >= 2.5
    if not inside.any() or outer.sum() < 5:
        raise ValueError("Target outside the cutout")
    flux = pixels.reshape(len(t), -1)
    good = np.isfinite(t) & np.isfinite(flux).all(axis=1)
    t, flux = t[good], flux[good]
    flux = flux - np.median(flux, axis=0)
    # Remove sky motion using the median change in distant pixels. Further
    # regressions project the same design out of flux AND trial waveforms.
    flux -= np.median(flux[:, outer], axis=1)[:, None]
    aperture = flux[:, inside].sum(axis=1)
    delta = aperture - np.median(aperture)
    good = abs(delta) <= 6*1.4826*np.median(abs(delta))
    t, flux = t[good], flux[good]
    ref = flux[:, outer]
    ref -= np.mean(ref, axis=0)
    ref /= np.maximum(np.std(ref, axis=0), 1e-8)
    u, _, _ = np.linalg.svd(ref, full_matrices=False)
    block = np.floor((t-t.min())/3)
    design = np.column_stack((block[:, None] == np.unique(block), u[:, :3]))
    q = np.linalg.qr(design, mode="reduced")[0]
    signal = flux[:, inside].sum(axis=1)
    return t, signal - q @ (q.T @ signal), q, int(inside.sum())


def amplitude_grid(parts, freq):
    """Fit the aperture at each frequency after projecting off nuisance terms."""
    gram = np.zeros((len(freq), 2, 2))
    rhs = np.zeros((len(freq), 2))
    for t, response, q, _ in parts:
        theta = t[:, None]*(2*np.pi*freq)
        wave = np.column_stack((np.sin(theta), np.cos(theta)))
        wave -= q @ (q.T @ wave)
        wave = wave.reshape(len(t), 2, len(freq)).transpose(2, 0, 1)
        gram += wave.swapaxes(1, 2) @ wave
        rhs += wave.swapaxes(1, 2) @ response
    beta = np.linalg.solve(gram, rhs[..., None])[..., 0]
    return np.linalg.norm(beta, axis=1)


def evaluate(parts, period):
    """Compare at a frozen frequency to local noise one Rayleigh bin apart."""
    span = np.ptp(np.concatenate([p[0] for p in parts]))
    if 1/period < 1/3:
        return dict(period=period, status="outside detrended band")
    amps = amplitude_grid(parts, 1/period + np.arange(-18, 19)/span)
    local = np.delete(amps, 18)
    return dict(period=period, status="tested", amplitude_e_per_s=amps[18],
                nearby_median_e_per_s=np.median(local), ratio=amps[18]/np.median(local),
                nearby_at_least_as_large=int((local >= amps[18]).sum()), nearby_bins=len(local))


def main():
    for oid, sectors in SECTORS.items():
        row = json.loads((OUT/f"{oid}.json").read_text())
        ra, dec = row["ra"], row["dec"]
        coverage = json.loads(get(TESS+"sector", dict(ra=ra, dec=dec), "sector").read_text())
        available = [int(r["sector"]) for r in coverage["results"]]
        periods = [r["period"] for r in row["ps1_fits"]]
        report = dict(oid=oid, available=available, sectors=[])
        parts = []
        for sector in sectors:
            if sector not in available:
                raise ValueError(f"No coverage for {oid} in sector {sector}")
            t, pixels, xy, name = read_cutout(ra, dec, sector)
            part = prepare(t, pixels, xy)
            parts.append(part)
            report["sectors"].append(dict(sector=sector, file=name, xy=xy,
                quality_zero=len(t), used=len(part[0]), pixels=part[-1],
                cadence_s=float(np.median(np.diff(t))*86400),
                tests=[evaluate([part], p) for p in periods]))
        report["combined"] = [evaluate(parts, p) for p in periods]
        (OUT/f"{oid}_tess.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(oid, report["combined"])


if __name__ == "__main__":
    main()
