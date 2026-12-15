"""Compare predefined, non-nested sinusoid models using nights as clusters."""
import numpy as np


def orthogonal(x, nuisance):
    """Orthonormal basis for x after a common, already orthonormal model."""
    residual = x - nuisance @ (nuisance.T @ x)
    q, r = np.linalg.qr(residual, mode="reduced")
    if np.linalg.matrix_rank(r) < x.shape[1] or np.linalg.norm(r) < 1e-10*np.linalg.norm(x):
        raise ValueError("Insufficient phase coverage for this model")
    return q


def waves(t, period):
    theta = 2*np.pi*t/period
    return np.column_stack((np.sin(theta), np.cos(theta)))


def night_draws(residual, night, bases, draws, rng):
    """Wild cluster bootstrap. Each night gets a single random sign.

    Accumulate inner products before resampling. The result contains the
    projections of synthetic noise on every model, without a draws x epochs
    array. Shared signs preserve cross-filter correlations within each night.
    """
    _, cluster = np.unique(night, return_inverse=True)
    products = np.column_stack(bases)*residual[:, None]
    nightly = np.zeros((cluster.max()+1, products.shape[1]))
    np.add.at(nightly, cluster, products)
    for start in range(0, draws, 500):
        signs = 2*rng.integers(2, size=(min(500, draws-start), len(nightly))) - 1.
        yield signs @ nightly


def compare(t, mag, error, band, night, periods, *, split=False, groups=None,
            draws=20000, seed=827):
    """Fit all periods to exactly the same data, with an intercept per band.

    split=True allows independent ZTF g and r waveforms at one frequency.
    groups can give each field/filter its own intercept.
    For a sparse survey, share one waveform across filters. A tail tests how
    readily a competing frequency can beat this fitted one by the observed
    margin under that hypothesis. It is conditional on the selected periods.
    """
    t, mag, error, band, night = map(np.asarray, (t, mag, error, band, night))
    if (not np.all(np.isfinite([t, mag, error])) or np.any(error <= 0)
            or len(np.unique(night)) < 3 or draws < 1 or len(periods) < 2):
        raise ValueError("Need finite data with positive errors over multiple nights and trials")
    t = t - 2450000.
    masks = band[:, None] == np.unique(band)
    groups = band if groups is None else np.asarray(groups)
    offsets = groups[:, None] == np.unique(groups)
    nuisance = np.linalg.qr(offsets/error[:, None], mode="reduced")[0]
    y = (mag - np.median(mag)) / error
    y -= nuisance @ (nuisance.T @ y)

    def design(period):
        x = waves(t, period)/error[:, None]
        return np.column_stack([x*m[:, None] for m in masks.T]) if split else x

    bases = [orthogonal(design(p), nuisance) for p in periods]
    dof = len(t) - nuisance.shape[1] - bases[0].shape[1]
    if dof <= 0:
        raise ValueError("No residual degrees of freedom")
    gains = np.array([np.sum((y @ q)**2) for q in bases])
    rng = np.random.default_rng(seed)
    rows = []
    for i, (period, q, gain) in enumerate(zip(periods, bases, gains)):
        fitted = q @ (q.T @ y)
        residual = y - fitted
        gap = np.max(gains) - gain
        exceed = 0
        if gap > 0:
            signal = fitted @ np.column_stack(bases)
            for noise in night_draws(residual, night, bases, draws, rng):
                scores = np.sum((signal + noise).reshape(len(noise), len(periods), -1)**2, axis=2)
                exceed += int(np.sum(scores.max(axis=1) - scores[:, i] >= gap - 1e-9))
        else:
            exceed = draws
        x = design(period)
        x -= nuisance @ (nuisance.T @ x)
        coefs = np.linalg.lstsq(x, y, rcond=None)[0]
        cov = np.linalg.inv(x.T @ x) * max(1., (residual @ residual)/dof)
        amplitudes = {}
        for j, b in enumerate(np.unique(band) if split else ["common"]):
            pair = slice(2*j, 2*j+2)
            a = np.linalg.norm(coefs[pair])
            unit = coefs[pair]/a if a else np.zeros(2)
            amplitudes[str(b)] = dict(semi_mag=a, error_mag=np.sqrt(unit @ cov[pair, pair] @ unit),
                                      phase_rad=np.arctan2(*coefs[pair]))
        rows.append(dict(period_days=period, minutes=period*1440, gain_chi2=gain,
                         fit_chi2=residual @ residual, delta_to_best=gap,
                         amplitudes=amplitudes,
                         alias_exceed=exceed, alias_tail=(1+exceed)/(draws+1)))

    return dict(epochs=len(mag), nights=len(np.unique(night)), span_days=float(np.ptp(t)),
                bands={str(b): int(sum(band == b)) for b in np.unique(band)},
                median_error=float(np.median(error)), null_chi2=y @ y, dof=dof,
                waveform="per band" if split else "shared", draws=draws, seed=seed, trials=rows)


def shape(t, mag, error, band, night, period, *, groups=None, draws=20000):
    """Test for waveform distortion or unequal consecutive cycles in both bands."""
    t = np.asarray(t) - 2450000.
    masks = band[:, None] == np.unique(band)

    def design(p):
        wave = waves(t, p) / error[:, None]
        return np.column_stack([wave*m[:, None] for m in masks.T])

    groups = band if groups is None else np.asarray(groups)
    offsets = groups[:, None] == np.unique(groups)
    x = np.column_stack((offsets/error[:, None], design(period)))
    base = np.linalg.qr(x, mode="reduced")[0]
    y = (mag - np.median(mag)) / error
    residual = y - base @ (base.T @ y)
    results = {}
    for label, p in [("twice_frequency", period/2), ("half_frequency", 2*period)]:
        q = orthogonal(design(p), base)
        gain = np.sum((residual @ q)**2)
        noise = night_draws(residual, night, [q], draws, np.random.default_rng(711))
        count = sum(int(np.sum(np.sum(a*a, axis=1) >= gain - 1e-9)) for a in noise)
        results[label] = dict(extra_chi2_gain=gain, terms=q.shape[1], draws=draws,
                              night_tail=(count+1)/(draws+1))
    return results
