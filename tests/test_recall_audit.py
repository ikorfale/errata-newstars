import pytest

from newstars.period import Result
from scripts.recall_audit import harmonic_error, score


@pytest.mark.parametrize("factor", [.5, 1., 2.])
def test_harmonic_tolerance_is_relative_to_the_harmonic(factor):
    assert harmonic_error(factor * 3.2 * 1.0009, 3.2) < .001
    assert harmonic_error(factor * 3.2 * .9989, 3.2) > .001


def test_recall_requires_all_cuts_on_one_curve():
    def fit(p, fap, aliases="", twin=""):
        return Result(p, p, .6, fap, False, aliases, daily_twin=twin)

    fits = {(1, "zg"): fit(.72, 1e-100),
            (2, "zr"): fit(.31, 1e-50, aliases="daily"),
            (3, "zr"): fit(.31, 1e-10)}
    row = score(fits, .31)
    assert (row["curves"], row["significant"], row["non_alias"], row["matches"]) == (3, 2, 1, 0)
    # A lower-ranked clean curve is sufficient, even with a daily twin.
    fits[(4, "zr")] = fit(.155, 1e-20, twin="0.134:0.92")
    row = score(fits, .31)
    assert (row["matches"], row["matches_without_twin"], row["oid"]) == (1, 0, 4)
    assert score({}, .31)["outcome"] == "no curve"
