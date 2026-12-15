"""Differential ZTF field screen. Run with python -m newstars.screen RA DEC RADIUS."""
import argparse
from collections import Counter
import csv
from dataclasses import asdict
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
import numpy as np
import requests

from . import ensemble, period, xmatch, ztf

MIN_POINTS = 80
FIELDS = ("oid band ra dec raw corrected used median_mag period ls_period power fap "
          "doubled aliases daily_twin amplitude snr controls at_least_as_large "
          "control_median time_snr local_snr other_oid locked_amplitude locked_snr retry_period retry_status status").split()
CATALOG = "classification gaia_target matches blends".split()
RECALL = "name type vsx_period curves passed recovered period fractional_error stages".split()


def write(path, rows, fields):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def harmonic_error(p, reference):
    return min(abs(p/(h*reference)-1) for h in (.5, 1., 2.))


def positions(rows):
    return SkyCoord([r["ra"] for r in rows], [r["dec"] for r in rows], unit="deg")


def detector(c):
    return tuple(c[x][0] for x in ("field", "ccdid", "qid", "filtercode"))


def usable(c):
    return len(c) >= MIN_POINTS and np.ptp(c["hjd"]) >= 1 and np.ptp(c["mag"]) > 0


def blind_fit(c, skip_aliases=False):
    return period.search(*(np.asarray(c[x], float) for x in ("hjd", "mag", "magerr")),
                         skip_aliases=skip_aliases, fast_grid=True)


class Field:
    """Photometry only. The search has no access to catalogue or verdict data."""

    def __init__(self, raw, calibrate=True):
        calibrated = ensemble.differential(raw) if calibrate else raw
        self.curves = {k: ensemble.robust_curve(c) for k, c in calibrated.items()}
        self.rows = {}
        self.detectors = {}
        for k, c in raw.items():
            self.detectors[k] = detector(c)
            self.rows[k] = dict(oid=k[0], band=k[1], ra=float(np.median(c["ra"])),
                                dec=float(np.median(c["dec"])), raw=len(c),
                                corrected=len(calibrated[k]), used=len(self.curves[k]),
                                median_mag=float(np.median(c["mag"])))
        self.keys = list(raw)
        self.coords = positions(self.rows.values())
        self.eligible = {k for k, c in self.curves.items() if usable(c)}

    def measure(self, key, p):
        """Test the LS frequency, even when alternate eclipses double the period."""
        primary = self.curves[key]
        idx = self.keys.index(key)
        dist = self.coords[idx].separation(self.coords).arcsec
        target = ensemble.wave(primary, p)
        mag = self.rows[key]["median_mag"]
        # Same sampling regime and readout channel, with no duplicate target.
        controls = [ensemble.wave(self.curves[k], p).amplitude
                    for j, k in enumerate(self.keys)
                    if k in self.eligible and dist[j] > 2
                    and self.detectors[k] == self.detectors[key]
                    and abs(self.rows[k]["median_mag"] - mag) <= .5
                    and .8 <= len(self.curves[k])/len(primary) <= 1.25]
        amps = np.asarray(controls)
        amps = amps[np.isfinite(amps)]
        data = dict(amplitude=target.amplitude, snr=target.snr,
                    controls=len(amps), at_least_as_large=int(sum(amps >= target.amplitude)),
                    control_median=np.median(amps) if len(amps) else "",
                    time_snr=ensemble.time_replication(primary, p),
                    local_snr=ensemble.local_snr(primary, p, target.phase))
        other = [j for j in np.flatnonzero(dist <= 1.5)
                 if self.keys[j][1] != key[1] and self.keys[j] in self.eligible]
        if other:
            # Prefer the longest curve for repeat detections of the same star.
            nearest = min(other, key=lambda j: dist[j])
            same = [self.keys[j] for j in other
                    if self.coords[j].separation(self.coords[nearest]).arcsec < .5]
            second = max(same, key=lambda k: len(self.curves[k]))
            locked = ensemble.wave(self.curves[second], p, target.phase)
            data.update(other_oid=second[0], locked_amplitude=locked.amplitude,
                        locked_snr=locked.snr)
        return data

    def assess(self, key, fit):
        measurements = asdict(fit)
        del measurements["skipped"]
        if not fit.fap < 1e-10:
            return dict(measurements, status="below significance")
        measurements.update(self.measure(key, fit.ls_period))
        return dict(measurements, status=decision(measurements))

    def evaluate(self, key, fit_curve=blind_fit):
        """Blind decision for one primary, retaining the full comparison field."""
        if key not in self.eligible:
            return dict(status="insufficient data")
        curve = self.curves[key]
        fit = fit_curve(curve)
        best = self.assess(key, fit)
        # A rejected cadence peak may hide a second signal. Try the legacy
        # non-alias nomination once, with exactly the same evidence tests.
        if fit.aliases and fit.fap < 1e-10 and best["status"] != "passed":
            alternate = blind_fit(curve, skip_aliases=True)
            if not alternate.aliases:
                trial = self.assess(key, alternate)
                if trial["status"] == "passed":
                    trial.update(retry_period=alternate.period,
                                 retry_status=f"accepted after {fit.period:.8g} d ({best['status']})")
                    return trial
                best.update(retry_period=alternate.period, retry_status=trial["status"])
        return best

    def screen(self, fit_curve=blind_fit):
        for key, row in self.rows.items():
            row.update(self.evaluate(key, fit_curve))
        return list(self.rows.values())


def decision(row):
    """Return the first failed test. Sparse controls cannot establish rarity."""
    if not row["snr"] >= 6:
        return "low amplitude significance"
    n = row["controls"]
    if n >= 8 and (row["at_least_as_large"] > .1*n
                   or row["amplitude"] < 2*row["control_median"]):
        return "common in controls"
    if not row["time_snr"] >= 3:
        return "unstable phase"
    if "other_oid" in row:
        # The other band need never have passed a blind search.
        if not row["locked_snr"] >= (4 if n >= 8 else 5):
            return "no replication"
        if row["locked_amplitude"] < .25*row["amplitude"]:
            return "weak counterpart"
    elif not (row["power"] >= .25 and row["fap"] < 1e-20 and row["time_snr"] >= 5):
        return "unconfirmed single band"
    # A strong coherent signal in both bands can fall on a cadence flag by
    # chance. Keep the flag for inspection instead of substituting a lower peak.
    if (row["aliases"] or row["daily_twin"]) and not (
            row["local_snr"] >= 6 and row["time_snr"] >= 5 and row.get("locked_snr", 0) >= 6):
        return "ambiguous cadence"
    return "passed"


def recall(rows, vsx):
    coords = positions(rows)
    for s in vsx:
        p = s["Period"]
        if np.ma.is_masked(p) or not p > 0:
            continue
        pos = SkyCoord(float(s["_RAJ2000"]), float(s["_DEJ2000"]), unit="deg")
        near = [rows[i] for i in np.flatnonzero(pos.separation(coords).arcsec <= 2)]
        passed = [r for r in near if r["status"] == "passed"]
        best = min(passed, key=lambda r: harmonic_error(r["period"], p), default=None)
        error = harmonic_error(best["period"], p) if best else None
        yield dict(name=str(s["Name"]), type=str(s["Type"]), vsx_period=float(p),
                   curves=len(near), passed=bool(passed),
                   recovered=bool(best and error <= .001),
                   period=best["period"] if best else "", fractional_error=error if best else "",
                   stages=" | ".join(r["status"] for r in near) or "no curve")


def classify(row, vsx=()):
    """Fail closed on unavailable catalogue information."""
    position = SkyCoord(row["ra"], row["dec"], unit="deg")
    matches = [dict(catalog="B/vsx/vsx", id=str(s["Name"]), arcsec=dist)
               for s, dist in xmatch.nearby(vsx, position, 3.)]
    if matches:
        return dict(row, classification="known", matches=json.dumps(matches))
    try:
        match, = xmatch.crossmatch([(row["ra"], row["dec"])])
    except (requests.RequestException, RuntimeError) as exc:
        print(exc, flush=True)
        return dict(row, classification="catalogue unavailable")
    status = ("known" if match["known"] else
              "candidate" if match["gaia_target"] and not match["blends"] else "unclear counterpart")
    return dict(row, classification=status, gaia_target=match["gaia_target"],
                matches=json.dumps(match["matches"]), blends=json.dumps(match["blends"]))


def report(out, field, objects, missed, caps, tile):
    out.mkdir(parents=True, exist_ok=True)
    rows = list(field.rows.values())
    write(out/"screen.csv", rows, FIELDS)
    vsx = {}
    failed = []
    for cap in caps:
        try:
            for s in xmatch.vsx_cap(*cap):
                vsx[str(s["Name"])] = s
        except (requests.RequestException, RuntimeError) as exc:
            failed.append(cap)
            print(exc, flush=True)
    # A VSX cap identification is sufficient to exclude a known variable,
    # including OIDs with no cached per-object cone.
    from astropy.table import Table
    catalog = Table(rows=list(vsx.values())) if vsx else []
    survivors = [classify(r, catalog) for r in rows if r["status"] == "passed"]
    write(out/"candidates.csv", survivors, FIELDS + CATALOG)
    checks = list(recall(rows, vsx.values()))
    write(out/"recall.csv", checks, RECALL)
    summary = dict(caps=caps, tile_arcmin=tile, missed_tiles=missed, objects=objects,
                   input_curves=len(rows), searched=len(field.eligible),
                   significant=sum(r.get("fap", 1) < 1e-10 for r in rows),
                   outcomes=dict(Counter(r["status"] for r in rows)),
                   catalogue=dict(Counter(r["classification"] for r in survivors)),
                   unavailable_vsx_caps=failed, periodic_vsx=len(checks),
                   passed_vsx=sum(r["passed"] for r in checks),
                   recovered_vsx=sum(r["recovered"] for r in checks))
    report_text = json.dumps(summary, indent=2)
    (out/"stages.json").write_text(report_text + "\n")
    print(out, report_text, flush=True)
    if missed and not rows:
        raise RuntimeError("No usable field coverage")
    return summary


def run(ra, dec, radius, tile=.75, extra_tile=()):
    caps = [(ra, dec, radius)] + [(x, y, tile) for x, y in extra_tile]
    out = Path("results") / f"differential_{ra:g}_{dec:+g}_{radius:g}am"
    objects, raw, missed = ztf.fetch_field(ra, dec, radius, MIN_POINTS, tile, extra_tiles=extra_tile)
    field = Field(raw)
    field.screen()
    return report(out, field, objects, missed, caps, tile)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ra", "dec", "radius"):
        parser.add_argument(name, type=float)
    parser.add_argument("--tile", type=float, default=.75)
    parser.add_argument("--extra-tile", nargs=2, type=float, action="append", default=[],
                        metavar=("RA", "DEC"), help="pool another adjacent cone in the same field")
    run(**vars(parser.parse_args()))
