import numpy as np
import pytest
from newstars.period import alias_flags, search


@pytest.mark.parametrize("eclipsing,p", [(False, .63821), (True, .37347)])
def test_recovery(eclipsing, p):
    rng = np.random.default_rng(413)
    nights = np.concatenate([year*365 + rng.choice(170, 75, replace=False) for year in range(4)])
    t = np.repeat(nights+rng.uniform(0, .25, len(nights)), 2) + np.tile([0, .024], len(nights))
    phase = t/p % 1
    if eclipsing:
        primary = np.exp(-.5*(np.minimum(phase, 1-phase)/.055)**2)
        secondary = np.exp(-.5*((phase-.5)/.055)**2)
        signal = .55*primary + .29*secondary
    else:
        signal = .25*np.sin(2*np.pi*phase)
    err = rng.uniform(.01, .035, len(t))
    fit = search(t, 16+signal+rng.normal(0, err), err)
    assert abs(fit.period/p-1) < .001
    assert fit.doubled == eclipsing
    assert fit.power > .25 and fit.fap < .001


@pytest.mark.parametrize("period,label", [(1.002, "daily"), (.5, "half-day"),
                                          (29.55, "lunar"), (29.5/3, "lunar")])
def test_alias(period, label):
    assert label in alias_flags(period)
    assert not alias_flags(.63821)


def test_search_reports_daily_alias():
    rng = np.random.default_rng(761)
    t = np.sort(rng.choice(900, 350, replace=False) + rng.uniform(0, .35, 350))
    y = 16 + .3*np.sin(2*np.pi*t/1.003) + rng.normal(0, .015, len(t))
    fit = search(t, y, np.full(len(t), .015))
    assert abs(fit.period/1.003 - 1) < .001
    assert "daily" in fit.aliases


@pytest.mark.parametrize("period", [1.0351064875804898, 0.5079205602419236])
def test_moon_combination_alias(period):
    # Both peaks were shared by 17 faint sources in field 150,+60 (2026-12-12).
    assert "lunar-combination" in alias_flags(period)


def test_real_periods_not_combination():
    for p in (.63821, .37347, 2.71, 5.366):
        assert "lunar-combination" not in alias_flags(p)


def test_shared_periods():
    from newstars.period import shared_periods
    assert shared_periods([1.0351, 1.03508, 1.03512, .63821, 2.5]) == {0, 1, 2}
    assert shared_periods([1.0351, 1.0354, .63821]) == set()
    # a pair to 0.01 % is a systematic too (Kepler 291,+45: 0.1996745 / 0.1996747)
    assert shared_periods([.1996745, .1996747, .26485, .26516]) == {0, 1}
    # the same star in g and r is one source, not a pair
    assert shared_periods([.3594771, .3594761, .5], sources=[0, 0, 2]) == set()


def test_skip_aliases_finds_signal_under_moon_peak():
    # A strong 1.0351 d (sidereal day - sidereal month) systematic on top of a
    # weaker real 0.3712 d variable: the default search reports the alias,
    # skip_aliases must return the real period and list the alias as skipped.
    rng = np.random.default_rng(5)
    t = np.sort(rng.choice(900, 400, replace=False) + rng.uniform(0, .3, 400))
    y = (17 + .25*np.sin(2*np.pi*t/1.0351064875804898)
         + .08*np.sin(2*np.pi*t/.3712) + rng.normal(0, .02, len(t)))
    err = np.full(len(t), .02)
    assert search(t, y, err).aliases
    fit = search(t, y, err, skip_aliases=True)
    assert abs(fit.period/.3712 - 1) < .001 or abs(fit.period/(2*.3712) - 1) < .001
    assert not fit.aliases and fit.skipped


def test_sidereal_month_alias():
    # Field 150,+60 (2026-12-12): a 20.99 mag source passed every stage at 27.335 d.
    assert "lunar-sidereal" in alias_flags(27.335336718223573)


def test_doubled_alias_is_still_an_alias():
    # Field 150,+60: the LS peak 0.50864 d (sidereal day/month combination) doubled to 1.01728 d,
    # which no alias rule catches by itself, and passed as a candidate.
    import numpy as np
    from newstars.period import search
    rng = np.random.default_rng(3)
    t = np.sort(rng.uniform(0, 900, 400))
    p_raw = 0.5086376538972845
    phase = (t / (2 * p_raw)) % 1
    # unequal minima so the folded-scatter test prefers the doubled period
    y = 0.3 * np.exp(-((phase - .25) / .05) ** 2) + 0.15 * np.exp(-((phase - .75) / .05) ** 2)
    y += rng.normal(0, .01, len(t))
    r = search(t, y, np.full(len(t), .01))
    assert r.doubled and abs(r.period - 2 * p_raw) < 1e-3
    assert "lunar-combination" in r.aliases


def test_mixed_day_month_combination_is_alias():
    from newstars.period import alias_flags
    assert "lunar-combination" in alias_flags(0.9647095777023909)
    assert alias_flags(0.33683768100181194) == ""


def test_annual_combination():
    from newstars.period import alias_flags
    assert "annual-combination" in alias_flags(.1996745)   # Kepler 291,+45, refuted by Kepler
    assert alias_flags(.33304)  # its 3 f_sid twin is flagged too
    assert "annual-combination" not in alias_flags(.4827420)  # RRab recovered from VSX
    assert "annual-combination" not in alias_flags(.2778958)  # EW


def test_fast_grid_refines_daily_competitors():
    rng = np.random.default_rng(104)
    t = np.arange(0, 900, 2) + rng.uniform(0, .19, 450)
    p = .0642971
    y = .05*np.sin(2*np.pi*t/p) + rng.normal(0, .012, len(t))
    r = search(t, y, np.full(len(y), .012), fast_grid=True)
    assert abs(r.ls_period / p - 1) < 1e-5
    assert r.fap < 1e-20 and r.power > .8
