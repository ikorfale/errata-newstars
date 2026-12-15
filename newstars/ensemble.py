"""Exposure-level calibration and fixed-frequency replication tests."""
from collections import defaultdict
from dataclasses import dataclass

import numpy as np


def exposure_keys(c):
    return zip(*(np.asarray(c[x]) for x in ("field", "ccdid", "qid", "filtercode", "expid")))


def differential(curves, minimum=5):
    """Subtract the median residual of at least minimum *other* reference stars.

    An exposure is local to a field, detector quadrant and filter. A star has
    one vote per exposure, even if an input record was repeated. Observations
    with no reliable correction are excluded, never assigned a zero shift.
    """
    exposures = defaultdict(dict)
    for key, c in curves.items():
        y = np.asarray(c["mag"], float)
        residual = y - np.median(y)
        if np.median(c["magerr"]) > .05 or np.median(abs(residual)) > .05:
            continue
        for exp, delta in zip(exposure_keys(c), residual):
            members = exposures[exp]
            members.setdefault(key, []).append(delta)

    offsets = {}
    for exp, members in exposures.items():
        n = len(members)
        if n < minimum:
            continue
        residuals = {k: v[0] if len(v) == 1 else np.median(v) for k, v in members.items()}
        keys = sorted(residuals, key=residuals.get)
        values = [residuals[k] for k in keys]
        # When rank i is removed, each index at or above it advances by one.
        lo, hi = (n-2)//2, (n-1)//2
        loo = {k: (values[lo + (i <= lo)] + values[hi + (i <= hi)]) / 2
               if n > minimum else np.nan for i, k in enumerate(keys)}
        offsets[exp] = np.median(values), loo
    result = {}
    for key, c in curves.items():
        shifts = []
        for exp in exposure_keys(c):
            med, members = offsets.get(exp, (np.nan, {}))
            shifts.append(members.get(key, med))
        good = np.isfinite(shifts)
        corrected = c[good]
        corrected["mag"] = np.asarray(corrected["mag"], float) - np.asarray(shifts)[good]
        result[key] = corrected
    return result


def robust_curve(c):
    """Drop extreme brightenings, retain eclipses, cap excessive point weights."""
    if not len(c):
        return c
    y = np.asarray(c["mag"], float)
    residual = y - np.median(y)
    mad = 1.4826 * np.median(abs(residual))
    typical = np.median(c["magerr"])
    out = c[residual >= -3 * max(mad, typical)]
    out["magerr"] = np.maximum(out["magerr"], typical)
    return out


@dataclass(frozen=True)
class Wave:
    amplitude: float
    error: float
    phase: float

    @property
    def snr(self):
        return self.amplitude / self.error


def wave(c, period, phase=None):
    """Weighted semi-amplitude, signed when phase is fixed by another curve.

    Use a common HJD origin, including for disjoint dates. Inflate covariance
    for excess residual scatter, never shrink the supplied photometric errors.
    """
    invalid = Wave(np.nan, np.nan, np.nan)
    if len(c) <= 3 or not np.isfinite(period) or period <= 0:
        return invalid
    theta = 2*np.pi*(np.asarray(c["hjd"], float)-2450000.)/period
    terms = [np.ones(len(c))]
    if phase is None:
        terms.extend([np.sin(theta), np.cos(theta)])
    elif np.isfinite(phase):
        terms.append(np.cos(theta-phase))
    else:
        return invalid
    err = np.asarray(c["magerr"], float)
    x = np.column_stack(terms) / err[:, None]
    mag = np.asarray(c["mag"], float)
    y = (mag - np.median(mag)) / err
    beta, _, rank, singular = np.linalg.lstsq(x, y, rcond=None)
    if rank != len(terms) or singular[-1] < 1e-8 * singular[0]:
        return invalid
    variance = max(1., np.sum((y-x@beta)**2)/(len(y)-rank))
    cov = np.linalg.inv(x.T@x)[1:, 1:] * variance
    if phase is None:
        amplitude = np.linalg.norm(beta[1:])
        if not amplitude:
            return invalid
        phase = np.arctan2(beta[1], beta[2])
        unit = beta[1:] / amplitude
        return Wave(amplitude, np.sqrt(unit @ cov @ unit), phase)
    return Wave(beta[1], np.sqrt(cov[0, 0]), phase)


def locked_snr(primary, secondary, period):
    """Second-band S/N at the first band's LS phase, with no peak selection."""
    return wave(secondary, period, wave(primary, period).phase).snr


def time_replication(c, period):
    """Check for phase coherence across time halves at the full-data frequency.

    Each half supplies the phase for the other. This is a stability diagnostic,
    not an independent false-alarm probability.
    """
    early, late = np.array_split(np.argsort(c["hjd"]), 2)
    return np.minimum(locked_snr(c[early], c[late], period),
                      locked_snr(c[late], c[early], period))


def local_snr(c, period, phase):
    """Test a frozen phase allowing a different zero point in each time block.

    Nightly sampling can turn slow, correlated drift into coherent daily peaks
    in *both* filters. Project both the signal template and data off the same
    weighted block means, so only variation inside blocks supplies evidence.
    """
    t, y, e = (np.asarray(c[col], float) for col in ("hjd", "mag", "magerr"))
    block = np.floor((t - t.min()) / max(10., 5*period)).astype(int)
    w = 1/e**2
    totals = np.bincount(block, weights=w)

    def residual(z):
        return z - np.bincount(block, weights=w*z)[block]/totals[block]

    x = residual(np.cos(2*np.pi*(t-2450000.)/period - phase))
    y = residual(y)
    denom = np.sum(w*x**2)
    dof = len(y) - np.count_nonzero(totals) - 1
    if dof <= 0 or denom <= 1e-12 * w.sum():
        return np.nan
    amplitude = np.sum(w*x*y)/denom
    variance = max(1., np.sum(w*(y-amplitude*x)**2)/dof)
    return amplitude * np.sqrt(denom/variance)
