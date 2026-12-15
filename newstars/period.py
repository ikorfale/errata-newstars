"""Weighted Lomb–Scargle search and doubled-period diagnostic."""
from dataclasses import dataclass
import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar


@dataclass(frozen=True)
class Result:
    period: float
    ls_period: float
    power: float
    fap: float
    doubled: bool
    aliases: str
    skipped: str = ""
    daily_twin: str = ""


SIDEREAL_DAY = .99726958   # d
SIDEREAL_MONTH = 27.321661  # d
SYNODIC_MONTH = 29.530589   # d
SIDEREAL_YEAR = 365.25636   # d


def alias_flags(period, tol=.0015):
    """Flag periods tied to the observing cadence or the Moon.

    Besides 1 d, 0.5 d and 29.5 d with their harmonics, this checks
    combination frequencies n*f_day + m*f_moon (solar day with synodic month,
    sidereal day with sidereal month). Moonlight that scatters into faint
    photometry on a fixed sidereal schedule gives peaks such as
    f_sid_day - f_sid_month = 1/1.0351 d, which the plain list misses.
    """
    labels = []
    for base, label in [(1., "daily"), (.5, "half-day"), (29.5, "lunar"), (SIDEREAL_MONTH, "lunar-sidereal")]:
        if any(abs(period / (base * factor) - 1) <= .01
               for n in range(1, 5) for factor in (n, 1/n)):
            labels.append(label)
    f = 1 / period
    # Mixed pairs too: 0.9647 d = 1/(1/1 d + 1/27.32 d) passed as the next peak after the
    # sidereal pairs were skipped (field 150,+60, 13 Dec).
    for day, month in [(1., SYNODIC_MONTH), (SIDEREAL_DAY, SIDEREAL_MONTH),
                       (1., SIDEREAL_MONTH), (SIDEREAL_DAY, SYNODIC_MONTH)]:
        if any(abs(f - (n/day + m/month)) <= tol
               for n in range(1, 5) for m in range(-3, 4) if m):
            labels.append("lunar-combination")
            break
    # Sidereal-day harmonics shifted by the yearly window: 5 f_sid - 2 f_year = 1/0.1996745 d came
    # out in two unrelated 13.7-mag KIC stars 2' apart (twins at 3 and 4 f_sid - 2 f_year), and
    # Kepler shows < 0.003 ppt there (13 Dec). Tight tolerance: 24 grid points over 0-6 c/d at
    # +-1e-4 c/d hit a random period ~0.1 % of the time; 0 of 26 right-period recall rows hit.
    if any(abs(f - (k/SIDEREAL_DAY + m/SIDEREAL_YEAR)) <= 1e-4
           for k in range(1, 7) for m in (-2, -1, 1, 2)):
        labels.append("annual-combination")
    return "|".join(labels)


def shared_periods(periods, rel=.001, min_count=3, pair_rel=1e-4, sources=None):
    """Indices of periods that several sources in one field share.

    A real variable star rarely has the same period (to 0.1 %) as two
    unrelated neighbours; a field-wide systematic does. Two sources agreeing
    to 0.01 % count too: in the Kepler field 291,+45 two 13.7-mag stars 2'
    apart both gave 0.199675 d, and Kepler's own light curves show < 0.003 ppt
    there against 5 ppt in ZTF (13 Dec). By chance, 25 log-uniform periods
    over 0.1-10 d give such a pair with probability ~1 %.
    `sources` gives one label per period (a star seen in g and r is one source): counts are of
    distinct sources, else the same star in two bands is a "pair" (it removed a known EA, 13 Dec).
    """
    p = np.asarray(periods, dtype=float)
    src = list(range(len(p))) if sources is None else list(sources)
    def count(i, tol):
        return len({src[j] for j in np.flatnonzero(np.abs(p / p[i] - 1) <= tol)})
    return {i for i in range(len(p)) if count(i, rel) >= min_count or count(i, pair_rel) >= 2}


def folded_scatter(t, y, period):
    order = np.argsort(t % period)
    # Circular string length in magnitude, robust to isolated bad epochs.
    return np.mean(np.abs(np.diff(y[order], append=y[order[0]])))


def search(t, mag, err, skip_aliases=False, max_peaks=40, *, fast_grid=False):
    """Best Lomb-Scargle peak; with skip_aliases, the best peak that is not an alias.

    Moonlight and the nightly cadence put strong peaks into faint curves. Dropping
    the whole object for that also drops any real signal underneath, so with
    skip_aliases the search walks down the local maxima (strongest first) and
    keeps the first one whose period (after the doubling check) is not an alias.
    The periods it passed over are listed in `skipped`.

    For a large field, fast_grid uses a coarse Press-Rybicki scan and re-ranks
    the leading peaks by exact local fits. The legacy grid remains the default.
    """
    t = np.asarray(t, dtype=float)
    t = t - t.min()
    y = np.asarray(mag, dtype=float)
    ls = LombScargle(t, y, np.asarray(err, dtype=float))
    options = {}
    if fast_grid:
        # Astropy <8 only implements fasper and lacks the algorithm keyword.
        from astropy import version
        options["trig_sum_kwds"] = {"oversampling": 3, "Mfft": 12}
        if version.major >= 8:
            options["algorithm"] = "fasper"
    freq, powers = ls.autopower(minimum_frequency=.01, maximum_frequency=20.,
                               samples_per_peak=3 if fast_grid else 8, method="fast",
                               method_kwds=options)
    step = freq[1] - freq[0]
    powers = np.nan_to_num(powers, nan=-1.)
    interior = np.r_[False, (powers[1:-1] >= powers[:-2]) & (powers[1:-1] >= powers[2:]), False]
    candidates = np.flatnonzero(interior)
    limit = max_peaks if skip_aliases else (5 if fast_grid else 1)
    candidates = candidates[np.argsort(-powers[candidates])][:limit]
    if not len(candidates):
        candidates = [int(np.argmax(powers))]
    def refine(index):
        lo, hi = max(.01, freq[index]-step), min(20., freq[index]+step)
        peak = minimize_scalar(lambda f: -ls.power(f), bounds=(lo, hi),
                               method="bounded", options={"xatol": step/10000}).x
        return float(ls.power(peak)), peak

    peaks = (refine(i) for i in candidates)
    if fast_grid:
        peaks = sorted(peaks, reverse=True)
    skipped = []
    for power, peak in peaks:
        p = 1 / peak
        doubled = bool(2*p <= 100 and folded_scatter(t, y, 2*p) < .94*folded_scatter(t, y, p))
        period = 2*p if doubled else p
        # Check the raw peak too: a doubled moonlight peak (0.5086 d -> 1.0173 d) is no longer
        # near any alias after doubling, but its origin still is (field 150,+60, 13 Dec).
        flags = "|".join(dict.fromkeys(x for f in (alias_flags(period), alias_flags(p)) for x in f.split("|") if x))
        if not (skip_aliases and flags):
            break
        skipped.append(f"{period:.5f}")
    fap = ls.false_alarm_probability(power, minimum_frequency=.01, maximum_frequency=20.)
    return Result(period, p, power, float(fap), doubled, flags, " ".join(skipped),
                  daily_twin(ls, peak, power, step))


def daily_twin(ls, peak, power, step, ratio=.8):
    """Diagnostic, not a filter: the strongest peak at f +- 1 or 2 cycles per sidereal day, if it
    reaches `ratio` of the chosen power ("period:power ratio"). Nightly sampling makes these twins;
    when one is nearly as strong, the period is ambiguous. In the recall test a 105.4 d SR came out
    as 0.988 d (f + 1/sidereal day) and a 0.952 d binary as 0.2437 d (2f + 2/sidereal day), and the
    fixed-period alias list flagged neither (recall, 13 Dec)."""
    best = None
    for k in (-2, -1, 1, 2):
        c = peak + k / SIDEREAL_DAY
        if not .01 <= c <= 20.:
            continue
        lo, hi = max(.01, c - 3*step), min(20., c + 3*step)
        f = minimize_scalar(lambda x: -ls.power(x), bounds=(lo, hi), method="bounded",
                            options={"xatol": step/10000}).x
        pw = float(ls.power(f))
        if best is None or pw > best[1]:
            best = (f, pw)
    if best and power > 0 and best[1] >= ratio * power:
        return f"{1/best[0]:.5f}:{best[1]/power:.2f}"
    return ""
