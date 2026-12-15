"""Estimate periods of already detected variables whose waveforms evolve.

Detection and its diagnostics stay at the coherent search peak. The optional
estimator below returns at most one replacement period for a passing curve.
"""
import numpy as np
from scipy.optimize import minimize_scalar


def _center(x, weight):
    return x - np.average(x, weights=weight, axis=0)


def _terms(t, frequency):
    phase = 2*np.pi*t*frequency
    return np.column_stack((np.sin(phase), np.cos(phase)))


def _seasons(primary, other, origin):
    """Common observing years. Each fit needs an offset, sine and cosine."""

    def split(c):
        t = np.asarray(c["hjd"], float) - origin
        y = np.asarray(c["mag"], float)
        w = np.asarray(c["magerr"], float)**-2
        year = np.floor(t/365.25)
        for i in np.unique(year):
            use = year == i
            if use.sum() >= 6:
                yield i, (t[use], _center(y[use], w[use]), w[use])

    secondary = dict(split(other))
    return [(segment, secondary[i]) for i, segment in split(primary) if i in secondary]


def _fit(seasons, frequency, varying):
    """Profile out the yearly constants in both models, then fit the wave."""
    design, data = [], []
    for (t, y, w), _ in seasons:
        design.append(_center(_terms(t, frequency), w) * np.sqrt(w[:, None]))
        data.append(y*np.sqrt(w))
    if not varying:
        design, data = [np.vstack(design)], [np.concatenate(data)]
    coeffs = []
    rss = 0.
    for x, y in zip(design, data):
        beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
        if rank < 2:
            return np.inf, []
        rss += np.sum((y-x@beta)**2)
        coeffs.append(beta)
    return rss, coeffs if varying else coeffs*len(seasons)


def _transfer(seasons, frequency, coeffs):
    """Only the offsets and one signed scale are free in the other band."""
    xx = xy = yy = 0.
    n = 0
    for (_, (t, y, w)), beta in zip(seasons, coeffs):
        x = _center(_terms(t, frequency)@beta, w)
        xx += w @ (x*x)
        xy += w @ (x*y)
        yy += w @ (y*y)
        n += len(t)
    if xx <= 0:
        return np.nan, np.nan
    scale = xy/xx
    variance = max(1., (yy-xy*scale)/(n-len(seasons)-1))
    return scale, scale*np.sqrt(xx/variance)


def estimate(primary, other, ls_period, *, origin=None):
    """Compare fixed and yearly waveforms within one resolution element.

    Both models fit the same epochs and estimate one frequency. The additional
    sine and cosine coefficients cost two degrees of freedom per extra year.
    The second band tests predictions at its own epochs, with no phase refit.
    """
    if origin is None:
        origin = np.min(primary["hjd"])
    seasons = _seasons(primary, other, origin)
    data = dict(years=len(seasons))
    if len(seasons) < 2:
        return dict(data, choice="too few shared years")
    n = sum(len(a[0]) for a, _ in seasons)
    baseline = np.ptp(primary["hjd"])
    f0 = 1/ls_period
    lo, hi = max(.01, f0-1/baseline), min(20., f0+1/baseline)
    grid = np.linspace(lo, hi, 17)

    def optimum(varying):
        def rss(f):
            return _fit(seasons, f, varying)[0]

        i = np.argmin([rss(f) for f in grid])
        if i == 0 or i == len(grid)-1:
            return None
        f = minimize_scalar(rss, bounds=(grid[i-1], grid[i+1]), method="bounded",
                            options={"xatol": 1e-5/baseline}).x
        residual, coefficients = _fit(seasons, f, varying)
        if not np.isfinite(residual) or residual <= 0:
            return None
        scale, snr = _transfer(seasons, f, coefficients)
        return f, residual, scale, snr

    fixed, variable = optimum(False), optimum(True)
    if fixed is None or variable is None:
        return dict(data, choice="no interior fit")
    f, rss, scale, snr = variable
    delta = n*np.log(fixed[1]/rss) - 2*(len(seasons)-1)*np.log(n)
    data.update(trial_ls_period=1/f, delta_bic=delta, fixed_snr=fixed[3],
                seasonal_snr=snr, seasonal_scale=scale)
    if not delta > 10:
        return dict(data, choice="coherent fit sufficient")
    if not (scale >= .25 and snr >= 6 and snr > fixed[3]):
        return dict(data, choice="no transfer improvement")
    return dict(data, choice="seasonal")


def refine(field, *, joint_origin=False):
    """Return new screen rows. Never change membership or duplicate a fit."""
    rows = []
    for key, row in field.rows.items():
        result = row.copy()
        if row["status"] == "passed":
            result.update(original_period=row["period"], choice="single band")
            if "other_oid" in row:
                primary = field.curves[key]
                other = next(c for (oid, band), c in field.curves.items()
                             if oid == row["other_oid"] and band != key[1])
                # Joint origin is a sensitivity check only. Never select a
                # boundary from the resulting scores or catalogue periods.
                origin = min(np.min(primary["hjd"]), np.min(other["hjd"])) if joint_origin else None
                result.update(estimate(primary, other, row["ls_period"], origin=origin))
                if result["choice"] == "seasonal":
                    result["period"] = result["trial_ls_period"] * (2 if row["doubled"] else 1)
        rows.append(result)
    return rows
