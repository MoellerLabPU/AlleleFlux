#!/usr/bin/env python3
"""
Unit Tests for Two Sample Unpaired Test Script
=============================================

Covers:
- Core unpaired statistical testing (t-test, Mann-Whitney)
- Absolute-value test behavior including negative values
- Edge cases: identical values, insufficient sample size
- Multiprocessing + I/O pipeline in perform_unpaired_tests
- CLI validation errors
"""

import logging
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
import pandas as pd

from alleleflux.scripts.statistics.two_sample_unpaired import (
    main,
    perform_unpaired_tests,
    run_unpaired_tests,
)

# Suppress logging during tests
logging.getLogger().setLevel(logging.WARNING)


NUCLEOTIDES = ["A", "T", "G", "C"]


class TestRunUnpairedTests(unittest.TestCase):
    """Test the core run_unpaired_tests function."""

    def setUp(self):
        self.name_tuple = ("contig1", "gene1", "100")

        # Longitudinal data: use *_diff_mean columns
        self.longitudinal_data = pd.DataFrame(
            {
                "group": ["group1"] * 5 + ["group2"] * 5,
                "contig": ["contig1"] * 10,
                "gene_id": ["gene1"] * 10,
                "position": [100] * 10,
                "A_frequency_diff_mean": [1, 2, 3, 4, 5, 1.5, 2.5, 3.5, 4.5, 5.5],
                "T_frequency_diff_mean": [0.5, 1, 1.5, 2, 2.5, 0.2, 0.7, 1.2, 1.7, 2.2],
                "G_frequency_diff_mean": [
                    0.1,
                    0.2,
                    0.3,
                    0.4,
                    0.5,
                    0.3,
                    0.4,
                    0.5,
                    0.6,
                    0.7,
                ],
                "C_frequency_diff_mean": [
                    0.0,
                    0.1,
                    0.2,
                    0.3,
                    0.4,
                    0.1,
                    0.3,
                    0.5,
                    0.7,
                    0.9,
                ],
            }
        )

        # Single data: use raw nucleotide columns
        self.single_data = pd.DataFrame(
            {
                "group": ["group1"] * 5 + ["group2"] * 5,
                "contig": ["contig1"] * 10,
                "gene_id": ["gene1"] * 10,
                "position": [100] * 10,
                "A_frequency": [0.2, 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4, 0.5],
                "T_frequency": [0.3, 0.4, 0.5, 0.6, 0.7, 0.2, 0.3, 0.4, 0.5, 0.6],
                "G_frequency": [0.3, 0.2, 0.1, 0.0, -0.1, 0.4, 0.3, 0.2, 0.1, 0.0],
                "C_frequency": [0.2, 0.1, 0.0, -0.1, -0.2, 0.3, 0.2, 0.1, 0.0, -0.1],
            }
        )

    def test_longitudinal_success(self):
        result = run_unpaired_tests(
            args=(self.name_tuple, self.longitudinal_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=3,
            data_type="longitudinal",
        )

        name_tuple_result, pvals, statuses, n1, n2, notes = result
        self.assertEqual(name_tuple_result, ("contig1", "gene1", "100"))
        self.assertEqual(n1, 5)
        self.assertEqual(n2, 5)
        # Keys present and numeric
        for nuc in NUCLEOTIDES:
            for suffix in [
                "p_value_tTest",
                "p_value_MannWhitney",
                "p_value_tTest_abs",
                "p_value_MannWhitney_abs",
            ]:
                key = f"{nuc}_frequency_{suffix}"
                self.assertIn(key, pvals)
                self.assertIsInstance(pvals[key], (float, np.floating, np.float64))

    def test_single_success(self):
        result = run_unpaired_tests(
            args=(self.name_tuple, self.single_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=3,
            data_type="single",
        )
        _, pvals, statuses, n1, n2, _ = result
        self.assertEqual(n1, 5)
        self.assertEqual(n2, 5)
        # Absolute value tests should not be present for single data_type
        for nuc in NUCLEOTIDES:
            self.assertNotIn(f"{nuc}_frequency_p_value_tTest_abs", pvals)
            self.assertNotIn(f"{nuc}_frequency_p_value_MannWhitney_abs", pvals)

    def test_identical_values_edge_case(self):
        # Both groups constant and identical -> tTest p set to 1; abs tTest also set to 1
        df = pd.DataFrame(
            {
                "group": ["group1"] * 4 + ["group2"] * 4,
                "contig": ["c1"] * 8,
                "gene_id": ["g1"] * 8,
                "position": [100] * 8,
                "A_frequency_diff_mean": [5, 5, 5, 5, 5, 5, 5, 5],
                "T_frequency_diff_mean": [5, 5, 5, 5, 5, 5, 5, 5],
                "G_frequency_diff_mean": [5, 5, 5, 5, 5, 5, 5, 5],
                "C_frequency_diff_mean": [5, 5, 5, 5, 5, 5, 5, 5],
            }
        )
        _, pvals, statuses, n1, n2, notes = run_unpaired_tests(
            args=(self.name_tuple, df),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=4,
            data_type="longitudinal",
        )
        self.assertEqual(n1, 4)
        self.assertEqual(n2, 4)
        # Verify p-values are set to 1.0 for identical values
        for key, val in pvals.items():
            if any(key.startswith(f"{n}_frequency_p_value") for n in NUCLEOTIDES):
                self.assertEqual(val, 1.0)

        # The t-test returns nothing here (0 / 0), so the rule writes 1 and says so.
        self.assertIn("nothing changed, p-value set to 1", notes)
        self.assertEqual(statuses["status_tTest"], "flat")

    def test_abs_with_negative_values(self):
        # Same absolute distributions but different signs -> abs tests ~1, raw tests likely significant
        vals = list(range(1, 11))
        df = pd.DataFrame(
            {
                "group": ["group1"] * 10 + ["group2"] * 10,
                "contig": ["c1"] * 20,
                "gene_id": ["g1"] * 20,
                "position": [100] * 20,
                "A_frequency": vals + ([-v for v in vals]),
                "T_frequency": [v * 0.5 for v in vals] + ([-v * 0.5 for v in vals]),
                "G_frequency": [v * 0.2 for v in vals] + ([-v * 0.2 for v in vals]),
                "C_frequency": [v * 0.1 for v in vals] + ([-v * 0.1 for v in vals]),
            }
        )
        _, pvals, statuses, n1, n2, notes = run_unpaired_tests(
            args=(self.name_tuple, df),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=5,
            data_type="single",
        )
        self.assertEqual(n1, 10)
        self.assertEqual(n2, 10)
        for nuc in NUCLEOTIDES:
            # Abs tests not present for single
            self.assertNotIn(f"{nuc}_frequency_p_value_tTest_abs", pvals)
            self.assertNotIn(f"{nuc}_frequency_p_value_MannWhitney_abs", pvals)
            # Raw tests should be within [0,1]
            self.assertTrue(0.0 <= pvals[f"{nuc}_frequency_p_value_tTest"] <= 1.0)
            self.assertTrue(0.0 <= pvals[f"{nuc}_frequency_p_value_MannWhitney"] <= 1.0)

    def test_insufficient_sample_size(self):
        # Fewer than min samples in one group -> all NaNs
        df = pd.DataFrame(
            {
                "group": ["group1", "group2"],
                "contig": ["c1", "c1"],
                "gene_id": ["g1", "g1"],
                "position": [100, 100],
                "A_frequency": [0.1, 0.2],
                "T_frequency": [0.1, 0.2],
                "G_frequency": [0.1, 0.2],
                "C_frequency": [0.1, 0.2],
            }
        )
        _, pvals, statuses, n1, n2, _ = run_unpaired_tests(
            args=(self.name_tuple, df),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=3,
            data_type="single",
        )
        self.assertEqual(n1, 1)
        self.assertEqual(n2, 1)
        for v in pvals.values():
            self.assertTrue(np.isnan(v))


class TestPerformUnpairedTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

        self.mock_grouped = [
            (
                ("contig1", "gene1", "100"),
                pd.DataFrame(
                    {
                        "group": ["group1", "group1", "group2", "group2"],
                        "contig": ["contig1"] * 4,
                        "gene_id": ["gene1"] * 4,
                        "position": [100] * 4,
                        "A_frequency_diff_mean": [1.0, 2.0, 1.5, 2.5],
                        "T_frequency_diff_mean": [0.5, 1.0, 0.2, 0.7],
                        "G_frequency_diff_mean": [0.1, 0.2, 0.3, 0.4],
                        "C_frequency_diff_mean": [0.0, 0.1, 0.1, 0.3],
                    }
                ),
            )
        ]

        # Mock result of run_unpaired_tests
        self.mock_func = MagicMock(
            return_value=(
                ("contig1", "gene1", "100"),
                {
                    "A_frequency_p_value_tTest": 0.05,
                    "A_frequency_p_value_MannWhitney": 0.08,
                    "A_frequency_p_value_tTest_abs": 0.97,
                    "A_frequency_p_value_MannWhitney_abs": 0.99,
                },
                {
                    "status_tTest": "ok",
                    "status_MannWhitney": "ok",
                    "status_tTest_abs": "ok",
                    "status_MannWhitney_abs": "ok",
                },
                2,
                2,
                "",
            )
        )

    def tearDown(self):
        self.temp_dir.cleanup()

    @patch("alleleflux.scripts.statistics.two_sample_unpaired.WorkerPool")
    def test_perform_unpaired_tests_success(self, mock_pool):
        mock_imap = MagicMock()
        mock_imap.__iter__.return_value = [self.mock_func.return_value]
        mock_pool_instance = MagicMock()
        mock_pool_instance.imap_unordered.return_value = mock_imap
        mock_pool.return_value.__enter__.return_value = mock_pool_instance

        with patch("os.makedirs"), patch("pandas.DataFrame.to_csv") as mock_to_csv:
            perform_unpaired_tests(
                self.mock_func,
                self.mock_grouped,
                group_1="group1",
                group_2="group2",
                cpus=2,
                num_tests=1,
                output_dir=str(self.temp_path),
                mag_id="MAG001",
            )

        mock_pool.assert_called_once_with(processes=2)
        mock_to_csv.assert_called_once()
        args, kwargs = mock_to_csv.call_args
        out_path = args[0] if args else kwargs.get("path_or_buf")
        self.assertIsNotNone(out_path)
        self.assertTrue(str(self.temp_path) in str(out_path))
        self.assertTrue(str(out_path).endswith("MAG001_two_sample_unpaired.tsv.gz"))
        self.assertEqual(kwargs.get("sep"), "\t")
        self.assertEqual(kwargs.get("compression"), "gzip")
        self.assertEqual(kwargs.get("index"), False)


class TestMainFunction(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_main_invalid_group_count(self):
        single_group = pd.DataFrame(
            {
                "group": ["group1", "group1", "group1"],
                "contig": ["c1"] * 3,
                "gene_id": ["g1"] * 3,
                "position": [100] * 3,
                "A_frequency_diff_mean": [1.0, 2.0, 3.0],
            }
        )

        with patch(
            "sys.argv",
            [
                "two_sample_unpaired.py",
                "--input_df",
                str(self.temp_path / "input.tsv"),
                "--mag_id",
                "MAG001",
                "--output_dir",
                str(self.temp_path / "out"),
                "--data_type",
                "longitudinal",
                "--min_sample_num",
                "3",
                "--cpus",
                "1",
            ],
        ):
            with (
                patch(
                    "alleleflux.scripts.statistics.two_sample_unpaired.setup_logging"
                ),
                patch("pandas.read_csv", return_value=single_group),
            ):
                with self.assertRaises(ValueError) as cm:
                    main()
                self.assertIn("Expected exactly 2 groups", str(cm.exception))


if __name__ == "__main__":
    unittest.main()


# ---------------------------------------------------------------------------
# The one p-value rule (decided 2026-12-10), pytest style
# ---------------------------------------------------------------------------
# Welch's t-test and the Mann-Whitney test always run and their own p-values are
# kept, also on rounding dust.  A p-value is written by rule only when a test
# returns nothing, which for Welch's t-test happens only when both groups are
# constant and equal (0 / 0).

import itertools
import math
import warnings
from collections import namedtuple
from functools import partial

import pytest
from scipy import stats

from alleleflux.scripts.statistics import two_sample_unpaired as tsu
from alleleflux.scripts.utilities.utilities import UnexplainedEmptyPValueError

_BASES = [f"{n}_frequency" for n in NUCLEOTIDES]
_NAME = ("contig1", "gene1", 100)


def _unpaired_site(group1_a, group2_a):
    """One longitudinal site: base A carries the given values, other bases are flat."""
    n1, n2 = len(group1_a), len(group2_a)
    data = {
        "group": ["group1"] * n1 + ["group2"] * n2,
        "contig": ["contig1"] * (n1 + n2),
        "gene_id": ["gene1"] * (n1 + n2),
        "position": [100] * (n1 + n2),
    }
    for base in _BASES:
        data[f"{base}_diff_mean"] = [0.0] * (n1 + n2)
    data["A_frequency_diff_mean"] = list(group1_a) + list(group2_a)
    return pd.DataFrame(data)


def _run_unpaired(group1_a, group2_a):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # scipy warns on degenerate data
        return run_unpaired_tests(
            args=(_NAME, _unpaired_site(group1_a, group2_a)),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=min(len(group1_a), len(group2_a)),
            data_type="longitudinal",
        )


def test_dust_only_groups_are_tested():
    # One group at zero, the other at two billionths.  Until 2026-12-10 a pre-test
    # check called this "identical" and wrote p = 1; now scipy's own answer stands.
    _, pvals, statuses, _, _, notes = _run_unpaired([0.0] * 4, [2e-9] * 4)
    assert pvals["A_frequency_p_value_tTest"] == 0.0
    assert "A_frequency (t-test):" not in notes  # nothing was filled for base A
    assert statuses["status_tTest"] == "ok"


def test_both_groups_constant_and_equal_is_flat():
    _, pvals, statuses, _, _, notes = _run_unpaired([0.5] * 4, [0.5] * 4)
    assert pvals["A_frequency_p_value_tTest"] == 1.0
    assert statuses["status_tTest"] == "flat"
    assert "p-value set to 1" in notes
    # Mann-Whitney on identical groups: the p-value is 1 on every scipy.  The
    # status word only says who supplied it.  scipy 1.15 answers 1 itself
    # ("ok"); scipy 1.18 returns no p-value and the flat rule fills in 1
    # ("flat").  Both are right, so both are accepted.
    assert pvals["A_frequency_p_value_MannWhitney"] == 1.0
    assert statuses["status_MannWhitney"] in ("ok", "flat")


def test_unpaired_p_values_equal_scipy_whenever_scipy_answers():
    # All 256 pairs of length-4 vectors over {0, 1}.
    checked = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for g1 in itertools.product((0.0, 1.0), repeat=4):
            for g2 in itertools.product((0.0, 1.0), repeat=4):
                own = stats.ttest_ind(
                    np.array(g1), np.array(g2), equal_var=False
                ).pvalue
                _, pvals, statuses, _, _, _ = _run_unpaired(g1, g2)
                got = pvals["A_frequency_p_value_tTest"]
                if math.isnan(own):
                    # scipy has no answer only when both groups are constant and equal
                    assert len(set(g1)) == 1 and set(g1) == set(g2), (g1, g2)
                    assert got == 1.0
                    assert statuses["status_tTest"] == "flat", (g1, g2)
                else:
                    assert got == own, (g1, g2)
                    assert statuses["status_tTest"] == "ok", (g1, g2)
                    checked += 1
    assert checked == 256 - 2


def test_unpaired_too_few_samples_leaves_the_labels_empty():
    site = _unpaired_site([0.1, 0.2], [0.3, 0.1])
    _, pvals, statuses, _, _, _ = run_unpaired_tests(
        args=(_NAME, site),
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=4,
        data_type="longitudinal",
    )
    # The label keys are ALWAYS there, so the table's columns never depend on
    # which site happens to finish first; an untested site leaves them empty.
    assert statuses == {
        "status_tTest": None,
        "status_MannWhitney": None,
        "status_tTest_abs": None,
        "status_MannWhitney_abs": None,
    }
    assert all(math.isnan(v) for v in pvals.values())


def test_perform_unpaired_writes_statuses_and_stops_on_unexplained(
    tmp_path, monkeypatch
):
    grouped = [(_NAME, _unpaired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2]))]
    func = partial(
        run_unpaired_tests,
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=4,
        data_type="longitudinal",
    )
    perform_unpaired_tests(
        func, grouped, "group1", "group2", 1, 1, str(tmp_path), "MAG_1"
    )
    table = pd.read_csv(tmp_path / "MAG_1_two_sample_unpaired.tsv.gz", sep="\t")
    assert table["status_tTest"].tolist() == ["ok"]
    assert table["status_MannWhitney_abs"].tolist() == ["ok"]
    assert not table.filter(like="_p_value_").isna().any().any()

    # A t-test that returns nothing on ordinary data cannot be explained: stop.
    Empty = namedtuple("Empty", "pvalue statistic")
    monkeypatch.setattr(
        tsu.stats, "ttest_ind", lambda *a, **k: Empty(float("nan"), float("nan"))
    )
    out2 = tmp_path / "second"
    out2.mkdir()
    with pytest.raises(UnexplainedEmptyPValueError):
        perform_unpaired_tests(
            func, grouped, "group1", "group2", 1, 1, str(out2), "MAG_1"
        )
    assert list(out2.iterdir()) == []  # nothing written


# ---------------------------------------------------------------------------
# Final-review fixes, 2026-12-10
# ---------------------------------------------------------------------------


def _unpaired_func(min_sample_num=4):
    return partial(
        run_unpaired_tests,
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=min_sample_num,
        data_type="longitudinal",
    )


def test_unpaired_missing_value_in_every_base_stops_the_step(tmp_path):
    # With a missing value in every base, every test refuses, so the site has NO
    # p-value at all -- exactly what an untested site looks like.  It WAS tested
    # (4 samples per group, minimum 4), so it must stop the step, not vanish.
    site = _unpaired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    for base in _BASES:
        site.loc[0, f"{base}_diff_mean"] = float("nan")
    with pytest.raises(UnexplainedEmptyPValueError, match="1 tested site"):
        perform_unpaired_tests(
            _unpaired_func(),
            [(_NAME, site)],
            "group1",
            "group2",
            1,
            1,
            str(tmp_path),
            "MAG_1",
        )
    assert list(tmp_path.iterdir()) == []  # nothing written


def test_unpaired_label_columns_keep_their_place_when_the_first_site_is_untested(
    tmp_path,
):
    untested = _unpaired_site([0.1, 0.2], [0.3, 0.1])  # 2 per group, minimum is 4
    tested = _unpaired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    grouped = [(("contig1", "gene1", 1), untested), (("contig1", "gene1", 2), tested)]
    perform_unpaired_tests(
        _unpaired_func(), grouped, "group1", "group2", 1, 2, str(tmp_path), "MAG_1"
    )
    table = pd.read_csv(tmp_path / "MAG_1_two_sample_unpaired.tsv.gz", sep="\t")
    assert table["position"].tolist() == [2]  # the untested site is left out
    assert list(table.columns)[-7:] == [
        "status_tTest",
        "status_MannWhitney",
        "status_tTest_abs",
        "status_MannWhitney_abs",
        "num_samples_group1",
        "num_samples_group2",
        "notes",
    ]


def test_one_sample_per_group_is_never_called_zero_spread():
    # 0.5 against 0.1, one sample each: Welch's t-test returns no p-value.  One
    # value has no spread to speak of, so the rule must NOT write p = 0.
    _, pvals, statuses, _, _, _ = _run_unpaired([0.5], [0.1])
    assert math.isnan(pvals["A_frequency_p_value_tTest"])
    assert statuses["status_tTest"] == "unexplained"


def test_table_carries_group_and_timepoint_columns(tmp_path):
    # A between-group test is about BOTH groups and about no single timepoint,
    # so both columns are present and empty.
    tested = _unpaired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    grouped = [(("contig1", "gene1", 2), tested)]
    perform_unpaired_tests(
        _unpaired_func(), grouped, "group1", "group2", 1, 1, str(tmp_path), "MAG_1"
    )
    table = pd.read_csv(
        tmp_path / "MAG_1_two_sample_unpaired.tsv.gz",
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
    assert table["group_analyzed"].tolist() == [""]
    assert table["timepoint_analyzed"].tolist() == [""]
