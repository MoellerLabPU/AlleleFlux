"""Tests for the shared "one p-value rule" helpers in utilities.py.

The rule (decided 2026-12-10): a test always runs and its own p-value is always
kept.  A p-value is written by rule ONLY when the test comes back empty (NaN) or
raises its known error, and only when the data explain why:

    nothing changed at all                              -> p = 1, label "flat"
    no spread inside the groups, and the groups differ  -> p = 0, label "zero_spread"
    anything else                                       -> no p-value; the step stops

The two "explain" helpers are checked against scipy's own arithmetic on EVERY
small vector of a grid (brute force), so their words are not a matter of opinion:
"flat" must be exactly the cases where scipy returns no p-value (0 / 0), and
"zero_spread" exactly the cases where scipy's statistic is infinite (x / 0).
"""

import itertools
import math
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from alleleflux.scripts.utilities import utilities as u

# Values a made-up site can take: a drop, no change, a rise.
GRID = (-1.0, 0.0, 1.0)


def _scipy_word(result):
    """Translate a scipy t-test result into the word the helpers must return.

    NaN p-value          -> the test had nothing to divide (0 / 0): "flat"
    infinite statistic   -> a real difference divided by zero spread: "zero_spread"
    anything else        -> scipy answered by itself: no word needed (None)
    """
    if math.isnan(result.pvalue):
        return "flat"
    if math.isinf(result.statistic):
        return "zero_spread"
    return None


def test_one_sample_label_matches_scipy_on_every_vector():
    # All 81 vectors of length 4 over the grid.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # scipy warns on the degenerate vectors
        for v in itertools.product(GRID, repeat=4):
            want = _scipy_word(stats.ttest_1samp(np.array(v), 0.0))
            assert u.explain_empty_one_sample(v) == want, v


def test_two_sample_label_matches_scipy_on_every_pair():
    # All 64 pairs of length-3 vectors over {0, 1}, Welch's t-test.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for a in itertools.product((0.0, 1.0), repeat=3):
            for b in itertools.product((0.0, 1.0), repeat=3):
                want = _scipy_word(
                    stats.ttest_ind(np.array(a), np.array(b), equal_var=False)
                )
                assert u.explain_empty_two_sample(a, b) == want, (a, b)


def test_labels_ignore_dust_and_reject_missing_values():
    # Rounding dust (values around a billionth) does not change the word ...
    assert u.explain_empty_one_sample([2e-9, 0, -1e-9, 0]) == "flat"
    assert u.explain_empty_one_sample([1.0, 1.0 + 2e-9, 1.0, 1.0]) == "zero_spread"
    assert (
        u.explain_empty_two_sample([0, 1e-9, 0], [1.0, 1.0, 1.0 - 1e-9])
        == "zero_spread"
    )
    # ... and a missing value explains nothing (the caller must stop, not fill).
    assert u.explain_empty_one_sample([0.0, np.nan, 0.0]) is None
    assert u.explain_empty_two_sample([0.0, 0.0], [np.nan, 1.0]) is None


def test_p_value_or_rule_keeps_the_tests_own_number():
    called = []
    p, status, note = u.p_value_or_rule(
        lambda: 0.03, lambda: called.append(1) or "flat", (ValueError,)
    )
    # The test answered, so its number stands and the data are never consulted.
    assert (p, status, note, called) == (0.03, "ok", "", [])


def test_p_value_or_rule_fills_only_empty_results():
    assert u.p_value_or_rule(lambda: float("nan"), lambda: "flat", (ValueError,))[
        :2
    ] == (1.0, "flat")
    assert u.p_value_or_rule(
        lambda: float("nan"), lambda: "zero_spread", (ValueError,)
    )[:2] == (0.0, "zero_spread")

    # Older scipy versions REFUSE (raise) instead of returning NaN when every
    # paired difference is zero; that counts as an empty result too.
    def refuses():
        raise ValueError("zero_method 'wilcox' ... x - y is zero for all elements")

    p, status, note = u.p_value_or_rule(refuses, lambda: "flat", (ValueError,))
    assert (p, status) == (1.0, "flat")
    assert "p-value set to 1" in note


def test_p_value_or_rule_marks_what_it_cannot_explain():
    def refuses():
        raise ValueError("The input contains nan values")

    p, status, note = u.p_value_or_rule(refuses, lambda: None, (ValueError,))
    assert math.isnan(p)
    assert status == "unexplained"
    assert "The input contains nan values" in note  # the reason is kept


def test_p_value_or_rule_lets_other_errors_through():
    # Only the test's KNOWN error counts as "empty"; a programming error must surface.
    with pytest.raises(KeyError):
        u.p_value_or_rule(lambda: {}["x"], lambda: "flat", (ValueError,))


def test_combine_base_statuses():
    assert u.combine_base_statuses(["flat"] * 4) == "flat"
    assert u.combine_base_statuses(["flat", "ok", "flat", "flat"]) == "ok"
    assert (
        u.combine_base_statuses(["flat", "zero_spread", "ok", "flat"]) == "zero_spread"
    )
    assert (
        u.combine_base_statuses(["ok", "unexplained", "zero_spread", "flat"])
        == "unexplained"
    )


def test_stop_on_unexplained_lists_every_site():
    df = pd.DataFrame(
        {
            "contig": ["c1", "c1", "c2"],
            "position": [5, 9, 7],
            "notes": ["", "boom", "bang"],
            "A_p_value_LMM": [0.5, np.nan, np.nan],
            "status_LMM": ["ok", "unexplained", "unexplained"],
        }
    )
    with pytest.raises(u.UnexplainedEmptyPValueError) as err:
        u.stop_on_unexplained(df, ["contig", "position"], "mixed model")
    msg = str(err.value)
    # Names the test, the count, and every site with its reason.
    assert "mixed model" in msg and "2" in msg
    assert "c1" in msg and "9" in msg and "boom" in msg
    assert "c2" in msg and "7" in msg and "bang" in msg
    # A clean table passes silently.
    assert u.stop_on_unexplained(df.iloc[[0]], ["contig", "position"], "x") is None


def test_stop_on_unexplained_catches_an_empty_p_value_without_a_marker():
    # Belt and braces: an empty p-value cell stops the step even if nobody marked it.
    df = pd.DataFrame(
        {
            "contig": ["c1"],
            "position": [5],
            "notes": [""],
            "p_value_CMH": [np.nan],
            "status_CMH": ["ok"],
        }
    )
    with pytest.raises(u.UnexplainedEmptyPValueError):
        u.stop_on_unexplained(df, ["contig", "position"], "CMH")


# ---------------------------------------------------------------------------
# Final-review fixes, 2026-12-10
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("values", [[0.5], [0.0]])
def test_one_value_explains_nothing_one_sample(values):
    # "max - min = 0" is true of ANY single number, so one value must never be
    # read as "no spread" (that would write p = 0 from a single replicate).
    assert u.explain_empty_one_sample(values) is None


@pytest.mark.parametrize(
    "values_1, values_2",
    [
        ([0.5], [0.1]),
        ([0.5], [0.5]),
        ([0.5, 0.5, 0.5], [0.1]),
        ([0.5], [0.1, 0.1, 0.1]),
    ],
)
def test_a_group_of_one_value_explains_nothing_two_sample(values_1, values_2):
    assert u.explain_empty_two_sample(values_1, values_2) is None


def test_drop_untested_sites_keeps_a_tested_site_that_has_no_p_value_at_all():
    # Position 2 was not tested (no label).  Position 3 WAS tested and every test
    # came back empty: it must stay, so that the stop can list it.
    table = pd.DataFrame(
        {
            "position": [1, 2, 3],
            "A_frequency_p_value_tTest": [0.03, np.nan, np.nan],
            "status_tTest": ["ok", None, "unexplained"],
        }
    )
    kept = u.drop_untested_sites(table)
    assert kept["position"].tolist() == [1, 3]


def test_drop_untested_sites_with_no_tested_site_keeps_the_columns():
    table = pd.DataFrame(
        {
            "position": [1, 2],
            "A_frequency_p_value_tTest": [np.nan, np.nan],
            "status_tTest": [None, None],
        }
    )
    kept = u.drop_untested_sites(table)
    assert len(kept) == 0
    assert list(kept.columns) == list(table.columns)


def test_drop_untested_sites_refuses_a_table_without_label_columns():
    table = pd.DataFrame({"position": [1], "A_frequency_p_value_tTest": [0.03]})
    with pytest.raises(ValueError, match="status_"):
        u.drop_untested_sites(table)


def test_drop_untested_sites_passes_a_table_with_no_sites_through():
    assert u.drop_untested_sites(pd.DataFrame()).empty
