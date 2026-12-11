"""Tests for the one-group tests (single_sample.py): t-test and Wilcoxon against zero.

What is pinned here (rule decided 2026-12-10):
  * the script's p-value IS scipy's p-value whenever scipy returns one, including on
    rounding dust (values around a billionth);
  * a p-value is written by rule only when scipy returns nothing, which for these
    tests happens only when nothing changed at all (p = 1, label "flat");
  * a tested site with an empty, unexplained p-value stops the step.
"""

import itertools
import math
import warnings
from collections import namedtuple
from functools import partial

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from alleleflux.scripts.statistics import single_sample as ss
from alleleflux.scripts.utilities.utilities import UnexplainedEmptyPValueError

BASES = ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]
GROUP = "treated"
NAME = ("contig_1", "gene_1", 100)


def _site(per_base):
    """One site's input rows: one row per replicate, one change column per base.

    ``per_base`` maps a base name to its list of changes; bases left out are flat
    (all zero), like the three non-varying bases of a real site.
    """
    n = len(next(iter(per_base.values())))
    data = {f"{b}_diff_mean": per_base.get(b, [0.0] * n) for b in BASES}
    data["group"] = [GROUP] * n
    return pd.DataFrame(data)


def _run(per_base, min_sample_num=4):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # scipy warns on degenerate vectors
        return ss.run_one_sample_tests(
            (NAME, _site(per_base)), group=GROUP, min_sample_num=min_sample_num
        )


def test_returns_statuses_between_p_values_and_counts():
    name, p_values, statuses, num_samples, notes = _run({"A_frequency": [0.1] * 8})
    assert name == NAME
    assert set(statuses) == {f"status_tTest_{GROUP}", f"status_Wilcoxon_{GROUP}"}
    assert num_samples == {f"num_samples_{GROUP}": 8}


def test_p_values_equal_scipy_whenever_scipy_answers():
    # Every vector of length 4 over: a drop, no change, a rise, and rounding dust.
    grid = (-1.0, 0.0, 1.0, 2e-9)
    checked = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for v in itertools.product(grid, repeat=4):
            own = stats.ttest_1samp(np.array(v), 0.0).pvalue
            _, p_values, statuses, _, notes = _run({"A_frequency": list(v)})
            got = p_values[f"A_frequency_p_value_tTest_{GROUP}"]
            if math.isnan(own):
                continue  # scipy has no answer: covered by the "flat" test below
            assert got == own, v
            # Base A's own number is the site's smallest p-value -> "ok".
            assert statuses[f"status_tTest_{GROUP}"] == "ok", v
            assert "A_frequency in treated (t-test)" not in notes, v  # nothing filled
            checked += 1
    assert (
        checked == 4**4 - 1
    )  # only the all-zero vector leaves scipy without an answer


def test_nothing_changed_is_filled_with_one_and_labelled_flat():
    _, p_values, statuses, _, notes = _run(
        {"A_frequency": [0.0] * 8}
    )  # every base flat
    for base in BASES:
        assert p_values[f"{base}_p_value_tTest_{GROUP}"] == 1.0
        assert p_values[f"{base}_p_value_Wilcoxon_{GROUP}"] == 1.0
    assert statuses[f"status_tTest_{GROUP}"] == "flat"
    assert "p-value set to 1" in notes


def test_dust_is_tested_not_filled():
    # Eight replicates all at two billionths: scipy answers 0 by itself, and the
    # script must report exactly that (decision: dust is tested, never overridden).
    _, p_values, statuses, _, _ = _run({"A_frequency": [2e-9] * 8}, min_sample_num=8)
    assert p_values[f"A_frequency_p_value_tTest_{GROUP}"] == 0.0
    assert p_values[f"A_frequency_p_value_Wilcoxon_{GROUP}"] == pytest.approx(0.0078125)
    # The site's smallest p-value is the test's own number, so the site reads "ok".
    assert statuses[f"status_tTest_{GROUP}"] == "ok"
    assert statuses[f"status_Wilcoxon_{GROUP}"] == "ok"


def test_no_spread_with_a_shift_keeps_scipys_zero():
    _, p_values, statuses, _, _ = _run({"A_frequency": [1.0] * 8}, min_sample_num=8)
    assert p_values[f"A_frequency_p_value_tTest_{GROUP}"] == 0.0
    assert statuses[f"status_tTest_{GROUP}"] == "ok"  # scipy's zero, not the rule's


def test_too_few_replicates_leaves_the_labels_empty():
    _, p_values, statuses, _, _ = _run({"A_frequency": [0.1, 0.2]}, min_sample_num=4)
    assert all(math.isnan(p) for p in p_values.values())
    # The label keys are ALWAYS there, so the table's columns never depend on
    # which site happens to finish first; an untested site leaves them empty.
    assert statuses == {
        f"status_tTest_{GROUP}": None,
        f"status_Wilcoxon_{GROUP}": None,
    }


def test_perform_writes_status_columns_and_stops_on_unexplained(tmp_path, monkeypatch):
    site = _site({"A_frequency": [0.1, 0.2, -0.05, 0.3, 0.15, 0.25, 0.05, 0.12]})
    grouped = [(NAME, site)]
    func = partial(ss.run_one_sample_tests, group=GROUP, min_sample_num=8)

    # Normal run: the table carries one status column per test, no empty p-value.
    ss.perform_one_sample_tests(func, grouped, GROUP, 1, 1, str(tmp_path), "MAG_1")
    table = pd.read_csv(tmp_path / f"MAG_1_single_sample_{GROUP}.tsv.gz", sep="\t")
    assert table[f"status_tTest_{GROUP}"].tolist() == ["ok"]
    assert table[f"status_Wilcoxon_{GROUP}"].tolist() == ["ok"]
    assert not table.filter(like="_p_value_").isna().any().any()

    # A t-test that returns nothing on ordinary data cannot be explained: stop.
    Empty = namedtuple("Empty", "pvalue statistic")
    monkeypatch.setattr(
        ss.stats, "ttest_1samp", lambda *a, **k: Empty(float("nan"), float("nan"))
    )
    out2 = tmp_path / "second"
    out2.mkdir()
    with pytest.raises(UnexplainedEmptyPValueError):
        ss.perform_one_sample_tests(func, grouped, GROUP, 1, 1, str(out2), "MAG_1")
    assert list(out2.iterdir()) == []  # nothing written


# ---------------------------------------------------------------------------
# Final-review fixes, 2026-12-10
# ---------------------------------------------------------------------------

_EIGHT = [0.1, 0.2, -0.05, 0.3, 0.15, 0.25, 0.05, 0.12]


def test_missing_value_in_every_base_stops_the_step(tmp_path):
    # With a missing value in every base, every test refuses, so the site has NO
    # p-value at all -- exactly what an untested site looks like.  It WAS tested,
    # so it must stop the step and be listed, not silently leave the table.
    with_a_hole = _EIGHT[:2] + [float("nan")] + _EIGHT[3:]
    site = _site({base: with_a_hole for base in BASES})
    func = partial(ss.run_one_sample_tests, group=GROUP, min_sample_num=8)
    with pytest.raises(UnexplainedEmptyPValueError, match="1 tested site"):
        ss.perform_one_sample_tests(
            func, [(NAME, site)], GROUP, 1, 1, str(tmp_path), "MAG_1"
        )
    assert list(tmp_path.iterdir()) == []  # nothing written


def test_label_columns_keep_their_place_when_the_first_site_is_untested(tmp_path):
    untested = _site({"A_frequency": [0.1, 0.2]})  # 2 replicates, minimum is 8
    tested = _site({"A_frequency": _EIGHT})
    grouped = [
        (("contig_1", "gene_1", 1), untested),
        (("contig_1", "gene_1", 2), tested),
    ]
    func = partial(ss.run_one_sample_tests, group=GROUP, min_sample_num=8)
    ss.perform_one_sample_tests(func, grouped, GROUP, 1, 2, str(tmp_path), "MAG_1")
    table = pd.read_csv(tmp_path / f"MAG_1_single_sample_{GROUP}.tsv.gz", sep="\t")
    assert table["position"].tolist() == [2]  # the untested site is left out
    assert list(table.columns)[-4:] == [
        f"status_tTest_{GROUP}",
        f"status_Wilcoxon_{GROUP}",
        f"num_samples_{GROUP}",
        "notes",
    ]


def test_one_replicate_is_never_called_zero_spread():
    # One replicate that changed by 0.5: the t-test has nothing to divide by and
    # returns no p-value.  One value has no spread to speak of, so the rule must
    # NOT write p = 0; the empty result stays unexplained (and the step stops).
    _, p_values, statuses, _, _ = _run({"A_frequency": [0.5]}, min_sample_num=1)
    assert math.isnan(p_values[f"A_frequency_p_value_tTest_{GROUP}"])
    assert statuses[f"status_tTest_{GROUP}"] == "unexplained"


def test_table_carries_group_and_timepoint_columns(tmp_path):
    # Every test table says which group and which timepoint a row is about, in
    # two text columns right after the site's identifiers.  The one-group test
    # looks at ONE group and at no single timepoint (it tests a change over time).
    grouped = [(("contig_1", "gene_1", 2), _site({"A_frequency": _EIGHT}))]
    func = partial(ss.run_one_sample_tests, group=GROUP, min_sample_num=8)
    ss.perform_one_sample_tests(func, grouped, GROUP, 1, 1, str(tmp_path), "MAG_1")
    table = pd.read_csv(
        tmp_path / f"MAG_1_single_sample_{GROUP}.tsv.gz",
        sep="\t",
        dtype=str,
        keep_default_na=False,  # an empty cell must come back as "", not NaN
    )
    assert list(table.columns)[:5] == [
        "contig",
        "gene_id",
        "position",
        "group_analyzed",
        "timepoint_analyzed",
    ]
    assert table["group_analyzed"].tolist() == [GROUP]
    assert table["timepoint_analyzed"].tolist() == [""]
