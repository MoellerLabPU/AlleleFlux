#!/usr/bin/env python3
"""
Unit Tests for Two Sample Paired Test Script
===========================================

This module contains comprehensive unit tests for the two_sample_paired.py script,
which performs paired statistical tests between two groups of samples with both
raw and absolute value analyses.

Test Coverage:
- Core statistical testing functionality (t-test, Wilcoxon paired)
- Absolute value test calculations
- Edge case handling (identical values, small samples, NaN data)
- Data type support (longitudinal vs single)
- File I/O and multiprocessing operations
- Error handling and validation
- Memory efficiency and performance aspects

Usage:
    python -m unittest tests.test_two_sample_paired
    python -m unittest discover tests -p "test_two_sample_paired.py"
"""

import logging
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
import pandas as pd

from alleleflux.scripts.statistics.two_sample_paired import (
    main,
    perform_paired_tests,
    run_paired_tests,
)

# Suppress logging during tests
logging.getLogger().setLevel(logging.WARNING)

NUCLEOTIDES = ["A", "T", "G", "C"]


class TestRunPairedTests(unittest.TestCase):
    """Test the core run_paired_tests function."""

    def setUp(self):
        """Set up test data fixtures."""
        # Create longitudinal test data
        self.longitudinal_data = pd.DataFrame(
            {
                "group": [
                    "group1",
                    "group1",
                    "group1",
                    "group1",
                    "group2",
                    "group2",
                    "group2",
                    "group2",
                ],
                "replicate": [
                    "rep1",
                    "rep2",
                    "rep3",
                    "rep4",
                    "rep1",
                    "rep2",
                    "rep3",
                    "rep4",
                ],
                "contig": ["contig1"] * 8,
                "position": [100] * 8,
                "A_frequency_diff_mean": [1.0, 2.0, 3.0, 4.0, 1.5, 2.5, 3.5, 4.5],
                "T_frequency_diff_mean": [0.5, 1.0, 1.5, 2.0, 0.2, 0.7, 1.2, 1.7],
                "G_frequency_diff_mean": [0.1, 0.2, 0.3, 0.4, 0.3, 0.4, 0.5, 0.6],
                "C_frequency_diff_mean": [0.0, 0.1, 0.2, 0.3, 0.1, 0.3, 0.5, 0.7],
            }
        )

        # Create single test data
        self.single_data = pd.DataFrame(
            {
                "group": ["group1", "group1", "group1", "group2", "group2", "group2"],
                "replicate": ["rep1", "rep2", "rep3", "rep1", "rep2", "rep3"],
                "contig": ["contig1"] * 6,
                "position": [100] * 6,
                "A_frequency": [0.2, 0.3, 0.4, 0.1, 0.2, 0.3],
                "T_frequency": [0.3, 0.4, 0.5, 0.2, 0.3, 0.4],
                "G_frequency": [0.3, 0.2, 0.1, 0.4, 0.3, 0.2],
                "C_frequency": [0.2, 0.1, 0.0, 0.3, 0.2, 0.1],
            }
        )

        self.name_tuple = ("contig1", "gene1", "100")
        self.args = MagicMock()
        self.args.min_sample_num = 4

    def test_longitudinal_data_paired_tests_success(self):
        """Test successful paired tests with longitudinal data."""
        self.args.data_type = "longitudinal"

        result = run_paired_tests(
            args=(self.name_tuple, self.longitudinal_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=self.args.min_sample_num,
            data_type=self.args.data_type,
        )

        (
            name_tuple_result,
            p_values_result,
            _statuses,
            num_pairs_result,
            notes_result,
        ) = result

        # Verify structure
        self.assertEqual(name_tuple_result, ("contig1", "gene1", "100"))
        self.assertEqual(num_pairs_result, 4)  # 4 replicates

        # Verify p-value keys exist and are numeric using a consistent pattern
        for nuc in NUCLEOTIDES:
            for suffix in [
                "p_value_tTest",
                "p_value_Wilcoxon",
                "p_value_tTest_abs",
                "p_value_Wilcoxon_abs",
            ]:
                key = f"{nuc}_frequency_{suffix}"
                self.assertIn(key, p_values_result)
                self.assertIsInstance(
                    p_values_result[key], (float, np.floating, np.float64)
                )

    def test_single_data_paired_tests_success(self):
        """Test successful paired tests with single data."""
        self.args.data_type = "single"

        result = run_paired_tests(
            args=(self.name_tuple, self.single_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=3,
            data_type=self.args.data_type,
        )

        _, p_values_result, _, num_pairs_result, _ = result
        self.assertEqual(num_pairs_result, 3)  # 3 replicates
        # Absolute value tests should not be present for single data_type
        for nuc in NUCLEOTIDES:
            self.assertNotIn(f"{nuc}_frequency_p_value_tTest_abs", p_values_result)
            self.assertNotIn(f"{nuc}_frequency_p_value_Wilcoxon_abs", p_values_result)
            # Raw tests should be within [0,1]
            self.assertTrue(
                0.0 <= p_values_result[f"{nuc}_frequency_p_value_tTest"] <= 1.0
            )
            self.assertTrue(
                0.0 <= p_values_result[f"{nuc}_frequency_p_value_Wilcoxon"] <= 1.0
            )

    def test_abs_identical_magnitude_opposite_signs_longitudinal(self):
        """Absolute tests should be 1.0 when magnitudes match but signs differ."""
        df = pd.DataFrame(
            {
                "group": [
                    "group1",
                    "group1",
                    "group1",
                    "group1",
                    "group2",
                    "group2",
                    "group2",
                    "group2",
                ],
                "replicate": ["r1", "r2", "r3", "r4", "r1", "r2", "r3", "r4"],
                "contig": ["contig1"] * 8,
                "position": [100] * 8,
                # group2 is exact negative of group1
                "A_frequency_diff_mean": [1.0, 2.0, 3.0, 4.0, -1.0, -2.0, -3.0, -4.0],
                "T_frequency_diff_mean": [0.5, 1.5, 2.5, 3.5, -0.5, -1.5, -2.5, -3.5],
                "G_frequency_diff_mean": [0.2, 0.4, 0.6, 0.8, -0.2, -0.4, -0.6, -0.8],
                "C_frequency_diff_mean": [0.1, 0.2, 0.3, 0.4, -0.1, -0.2, -0.3, -0.4],
            }
        )

        result = run_paired_tests(
            args=(self.name_tuple, df),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=4,
            data_type="longitudinal",
        )

        _, pvals, statuses, num_pairs, notes = result
        self.assertEqual(num_pairs, 4)

        for nuc in NUCLEOTIDES:
            self.assertEqual(pvals[f"{nuc}_frequency_p_value_tTest_abs"], 1.0)
            self.assertEqual(pvals[f"{nuc}_frequency_p_value_Wilcoxon_abs"], 1.0)
            # Raw tests should be defined and within [0,1]
            self.assertTrue(0.0 <= pvals[f"{nuc}_frequency_p_value_tTest"] <= 1.0)
            self.assertTrue(0.0 <= pvals[f"{nuc}_frequency_p_value_Wilcoxon"] <= 1.0)

        # The t-test on the absolute values returns nothing (every difference is
        # exactly zero), so the rule writes 1 and says so.
        self.assertIn("(t-test, abs): test returned no p-value", notes)
        self.assertIn("p-value set to 1", notes)
        self.assertEqual(statuses["status_tTest_abs"], "flat")

    def test_identical_values_edge_case(self):
        """Test behavior when all paired differences are identical (zero)."""
        identical_data = pd.DataFrame(
            {
                "group": ["group1", "group1", "group2", "group2"],
                "replicate": ["rep1", "rep2", "rep1", "rep2"],
                "contig": ["contig1"] * 4,
                "position": [100] * 4,
                "A_frequency_diff_mean": [1.0, 1.0, 1.0, 1.0],  # All identical
                "T_frequency_diff_mean": [1.0, 1.0, 1.0, 1.0],
                "G_frequency_diff_mean": [1.0, 1.0, 1.0, 1.0],
                "C_frequency_diff_mean": [1.0, 1.0, 1.0, 1.0],
            }
        )

        result = run_paired_tests(
            args=(self.name_tuple, identical_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=2,
            data_type="longitudinal",
        )

        _, p_values_result, statuses, _, notes_result = result

        # Verify p-values are set to 1.0 for identical values1
        for key, val in p_values_result.items():
            if any(key.startswith(f"{n}_frequency_p_value") for n in NUCLEOTIDES):
                self.assertEqual(val, 1.0)

        # Verify appropriate notes are included
        self.assertIn("nothing changed, p-value set to 1", notes_result)
        self.assertEqual(statuses["status_tTest"], "flat")

    def test_insufficient_sample_size(self):
        """Test behavior with insufficient sample size."""
        small_data = pd.DataFrame(
            {
                "group": ["group1", "group2"],
                "replicate": ["rep1", "rep1"],
                "contig": ["contig1"] * 2,
                "position": [100] * 2,
                "A_frequency_diff_mean": [1.0, 2.0],
                "T_frequency_diff_mean": [1.0, 2.0],
                "G_frequency_diff_mean": [1.0, 2.0],
                "C_frequency_diff_mean": [1.0, 2.0],
            }
        )

        result = run_paired_tests(
            args=(self.name_tuple, small_data),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=3,
            data_type="longitudinal",
        )

        _, p_values_result, _, num_pairs_result, _ = result

        # Verify all p-values are NaN for insufficient samples
        for key in p_values_result.keys():
            self.assertTrue(np.isnan(p_values_result[key]))

        self.assertEqual(num_pairs_result, 1)  # Only 1 pair


class TestPerformPairedTests(unittest.TestCase):
    """Test the perform_paired_tests function."""

    def setUp(self):
        """Set up test fixtures for multiprocessing tests."""
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

        # Create mock grouped data (list of tuples)
        self.mock_grouped_df = [
            (
                ("contig1", "gene1", "100"),
                pd.DataFrame(
                    {
                        "group": ["group1", "group1", "group2", "group2"],
                        "replicate": ["rep1", "rep2", "rep1", "rep2"],
                        "contig": ["contig1"] * 4,
                        "position": [100] * 4,
                        "A_frequency_diff_mean": [1.0, 2.0, 1.5, 2.5],
                        "T_frequency_diff_mean": [0.5, 1.0, 0.2, 0.7],
                        "G_frequency_diff_mean": [0.1, 0.2, 0.3, 0.4],
                        "C_frequency_diff_mean": [0.0, 0.1, 0.1, 0.3],
                    }
                ),
            )
        ]

        self.mock_func_paired = MagicMock(
            return_value=(
                ("contig1", "gene1", "100"),
                {
                    "A_frequency_p_value_tTest": 0.05,
                    "A_frequency_p_value_Wilcoxon": 0.08,
                    "A_frequency_p_value_tTest_abs": 0.03,
                    "A_frequency_p_value_Wilcoxon_abs": 0.06,
                },
                {
                    "status_tTest": "ok",
                    "status_Wilcoxon": "ok",
                    "status_tTest_abs": "ok",
                    "status_Wilcoxon_abs": "ok",
                },
                2,
                "",
            )
        )

    def tearDown(self):
        """Clean up temporary directory."""
        self.temp_dir.cleanup()

    @patch("alleleflux.scripts.statistics.two_sample_paired.WorkerPool")
    def test_perform_paired_tests_success(self, mock_pool):
        """Test successful execution of perform_paired_tests."""
        # Mock the worker pool's behavior
        mock_imap_result = MagicMock()
        mock_imap_result.__iter__.return_value = [self.mock_func_paired.return_value]

        mock_pool_instance = MagicMock()
        mock_pool_instance.imap_unordered.return_value = mock_imap_result
        mock_pool.return_value.__enter__.return_value = mock_pool_instance

        # Mock os.makedirs to avoid creating directories and capture to_csv call
        with patch("os.makedirs"), patch("pandas.DataFrame.to_csv") as mock_to_csv:
            perform_paired_tests(
                self.mock_func_paired,
                self.mock_grouped_df,
                cpus=2,
                num_tests=1,
                output_dir=str(self.temp_path),
                mag_id="MAG001",
            )

        # Verify the worker pool was started with the requested number of workers
        mock_pool.assert_called_once_with(processes=2)
        # Verify to_csv was called once with expected parameters
        mock_to_csv.assert_called_once()
        args, kwargs = mock_to_csv.call_args
        # path_or_buf is first positional arg
        out_path = args[0] if args else kwargs.get("path_or_buf")
        self.assertIsNotNone(out_path)
        self.assertTrue(str(self.temp_path) in str(out_path))
        self.assertTrue(str(out_path).endswith("MAG001_two_sample_paired.tsv.gz"))
        self.assertEqual(kwargs.get("sep"), "\t")
        self.assertEqual(kwargs.get("compression"), "gzip")
        self.assertEqual(kwargs.get("index"), False)


class TestMainFunction(unittest.TestCase):
    """Test the main function and command line interface."""

    def setUp(self):
        """Set up test fixtures."""
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

        # Create test input file
        test_data = pd.DataFrame(
            {
                "group": ["group1", "group1", "group1", "group2", "group2", "group2"],
                "replicate": ["rep1", "rep2", "rep3", "rep1", "rep2", "rep3"],
                "contig": ["contig1"] * 6,
                "position": [100] * 6,
                "gene_id": ["gene1"] * 6,
                "A_frequency_diff_mean": [1.0, 2.0, 3.0, 1.5, 2.5, 3.5],
                "T_frequency_diff_mean": [0.5, 1.0, 1.5, 0.2, 0.7, 1.2],
                "G_frequency_diff_mean": [0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
                "C_frequency_diff_mean": [0.0, 0.1, 0.2, 0.1, 0.3, 0.5],
            }
        )

        self.input_file = self.temp_path / "test_input.tsv"
        test_data.to_csv(self.input_file, sep="\t", index=False)

    def tearDown(self):
        """Clean up temporary directory."""
        self.temp_dir.cleanup()

    def test_main_invalid_group_count(self):
        """Test main function with invalid group count."""
        # Create data with only one group
        single_group_data = pd.DataFrame(
            {
                "group": ["group1", "group1", "group1"],
                "replicate": ["rep1", "rep2", "rep3"],
                "contig": ["contig1"] * 3,
                "position": [100] * 3,
                "gene_id": ["gene1"] * 3,
                "A_frequency_diff_mean": [1.0, 2.0, 3.0],
            }
        )
        single_group_file = self.temp_path / "single_group.tsv"
        single_group_data.to_csv(single_group_file, sep="\t", index=False)

        with patch(
            "sys.argv",
            [
                "two_sample_paired.py",
                "--input_df",
                str(single_group_file),
                "--mag_id",
                "MAG001",
                "--output_dir",
                str(self.temp_path / "output"),
                "--data_type",
                "longitudinal",
                "--min_sample_num",
                "3",
                "--cpus",
                "1",
            ],
        ):
            with patch("alleleflux.scripts.statistics.two_sample_paired.setup_logging"):
                with patch("pandas.read_csv", return_value=single_group_data):
                    with self.assertRaises(ValueError) as cm:
                        main()
                    self.assertIn("Expected exactly 2 groups", str(cm.exception))


if __name__ == "__main__":
    unittest.main()


# ---------------------------------------------------------------------------
# The one p-value rule (decided 2026-12-10), pytest style
# ---------------------------------------------------------------------------
# A paired test always runs and its own p-value is kept, also on rounding dust.
# A p-value is written by rule only when scipy returns nothing, which for a paired
# t-test happens only when every pair difference is exactly zero.

import itertools
import math
import warnings
from collections import namedtuple
from functools import partial

import pytest
from scipy import stats

from alleleflux.scripts.statistics import two_sample_paired as tsp
from alleleflux.scripts.utilities.utilities import UnexplainedEmptyPValueError

_BASES = [f"{n}_frequency" for n in NUCLEOTIDES]
_NAME = ("contig1", "gene1", 100)


def _paired_site(group1_a, group2_a):
    """One site: base A carries the given values, the other three bases are flat."""
    n = len(group1_a)
    data = {
        "group": ["group1"] * n + ["group2"] * n,
        "replicate": [f"r{i}" for i in range(n)] * 2,
        "contig": ["contig1"] * (2 * n),
        "position": [100] * (2 * n),
    }
    for base in _BASES:
        data[f"{base}_diff_mean"] = [0.0] * (2 * n)
    data["A_frequency_diff_mean"] = list(group1_a) + list(group2_a)
    return pd.DataFrame(data)


def _run_paired(group1_a, group2_a, data_type="longitudinal"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # scipy warns on degenerate data
        return run_paired_tests(
            args=(_NAME, _paired_site(group1_a, group2_a)),
            group_1_name="group1",
            group_2_name="group2",
            min_sample_num=len(group1_a),
            data_type=data_type,
        )


def test_dust_differences_are_tested():
    # Every pair differs by two billionths.  Until 2026-12-10 a pre-test check
    # called this "identical" and wrote p = 1; now the test's own answer stands.
    group2 = [0.1, 0.2, 0.3, 0.4]
    group1 = [v + 2e-9 for v in group2]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        own = stats.ttest_rel(np.array(group1), np.array(group2)).pvalue
    _, p_values, statuses, _, notes = _run_paired(group1, group2)
    assert not math.isnan(own)
    assert p_values["A_frequency_p_value_tTest"] == own
    assert "A_frequency (t-test):" not in notes  # nothing was filled for base A
    assert statuses["status_tTest"] == "ok"  # the test's own number


def test_identical_pairs_are_flat():
    _, p_values, statuses, _, notes = _run_paired(
        [0.1, 0.2, 0.3, 0.4], [0.1, 0.2, 0.3, 0.4]
    )
    assert p_values["A_frequency_p_value_tTest"] == 1.0
    assert statuses["status_tTest"] == "flat"
    assert "p-value set to 1" in notes


def test_constant_shift_keeps_scipys_zero():
    # Treatment = control + 1.0 in every pair: no spread in the differences.
    # scipy returns p = 0 by itself, so the label is "ok", not "zero_spread".
    # (Values chosen so that the four differences are exactly 1.0 in floating point.)
    _, p_values, statuses, _, _ = _run_paired(
        [1.0, 1.25, 1.5, 1.75], [0.0, 0.25, 0.5, 0.75]
    )
    assert p_values["A_frequency_p_value_tTest"] == 0.0
    assert statuses["status_tTest"] == "ok"


def test_paired_p_values_equal_scipy_whenever_scipy_answers():
    # All 256 pairs of length-4 vectors over {0, 1}.
    checked = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for g1 in itertools.product((0.0, 1.0), repeat=4):
            for g2 in itertools.product((0.0, 1.0), repeat=4):
                own = stats.ttest_rel(np.array(g1), np.array(g2)).pvalue
                _, p_values, statuses, _, _ = _run_paired(g1, g2)
                got = p_values["A_frequency_p_value_tTest"]
                if math.isnan(own):
                    assert got == 1.0, (g1, g2)  # only when g1 == g2 (0 / 0)
                    assert g1 == g2
                    assert statuses["status_tTest"] == "flat", (g1, g2)
                else:
                    assert got == own, (g1, g2)
                    assert statuses["status_tTest"] == "ok", (g1, g2)
                    checked += 1
    assert checked == 256 - 16


def test_abs_statuses_present_only_for_longitudinal():
    _, _, statuses_long, _, _ = _run_paired([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    assert set(statuses_long) == {
        "status_tTest",
        "status_Wilcoxon",
        "status_tTest_abs",
        "status_Wilcoxon_abs",
    }
    # "single" data has no *_diff_mean columns; build that layout by hand.
    site = _paired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2]).rename(
        columns={f"{b}_diff_mean": b for b in _BASES}
    )
    _, _, statuses_single, _, _ = run_paired_tests(
        args=(_NAME, site),
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=4,
        data_type="single",
    )
    assert set(statuses_single) == {"status_tTest", "status_Wilcoxon"}


def test_too_few_pairs_leaves_the_labels_empty():
    site = _paired_site([0.1, 0.3], [0.0, 0.1])
    _, p_values, statuses, num_pairs, _ = run_paired_tests(
        args=(_NAME, site),
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=4,
        data_type="longitudinal",
    )
    assert num_pairs == 2
    # The label keys are ALWAYS there, so the table's columns never depend on
    # which site happens to finish first; an untested site leaves them empty.
    assert statuses == {
        "status_tTest": None,
        "status_Wilcoxon": None,
        "status_tTest_abs": None,
        "status_Wilcoxon_abs": None,
    }
    assert all(math.isnan(v) for v in p_values.values())


def test_perform_paired_writes_statuses_and_stops_on_unexplained(tmp_path, monkeypatch):
    grouped = [(_NAME, _paired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2]))]
    func = partial(
        run_paired_tests,
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=4,
        data_type="longitudinal",
    )
    perform_paired_tests(func, grouped, 1, 1, str(tmp_path), "MAG_1")
    table = pd.read_csv(tmp_path / "MAG_1_two_sample_paired.tsv.gz", sep="\t")
    assert table["status_tTest"].tolist() == ["ok"]
    assert not table.filter(like="_p_value_").isna().any().any()

    # A t-test that returns nothing on ordinary data cannot be explained: stop.
    Empty = namedtuple("Empty", "pvalue statistic")
    monkeypatch.setattr(
        tsp.stats, "ttest_rel", lambda *a, **k: Empty(float("nan"), float("nan"))
    )
    out2 = tmp_path / "second"
    out2.mkdir()
    with pytest.raises(UnexplainedEmptyPValueError):
        perform_paired_tests(func, grouped, 1, 1, str(out2), "MAG_1")
    assert list(out2.iterdir()) == []  # nothing written


# ---------------------------------------------------------------------------
# Final-review fixes, 2026-12-10
# ---------------------------------------------------------------------------


def _paired_func(min_sample_num=4):
    return partial(
        run_paired_tests,
        group_1_name="group1",
        group_2_name="group2",
        min_sample_num=min_sample_num,
        data_type="longitudinal",
    )


def test_paired_missing_value_in_every_base_stops_the_step(tmp_path):
    # With a missing value in every base, every test refuses, so the site has NO
    # p-value at all -- exactly what an untested site looks like.  It WAS tested
    # (4 pairs, minimum 4), so it must stop the step, not silently leave the table.
    site = _paired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    for base in _BASES:
        site.loc[0, f"{base}_diff_mean"] = float("nan")
    with pytest.raises(UnexplainedEmptyPValueError, match="1 tested site"):
        perform_paired_tests(
            _paired_func(), [(_NAME, site)], 1, 1, str(tmp_path), "MAG_1"
        )
    assert list(tmp_path.iterdir()) == []  # nothing written


def test_paired_label_columns_keep_their_place_when_the_first_site_is_untested(
    tmp_path,
):
    untested = _paired_site([0.1, 0.3], [0.0, 0.1])  # 2 pairs, minimum is 4
    tested = _paired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    grouped = [(("contig1", "gene1", 1), untested), (("contig1", "gene1", 2), tested)]
    perform_paired_tests(_paired_func(), grouped, 1, 2, str(tmp_path), "MAG_1")
    table = pd.read_csv(tmp_path / "MAG_1_two_sample_paired.tsv.gz", sep="\t")
    assert table["position"].tolist() == [2]  # the untested site is left out
    assert list(table.columns)[-6:] == [
        "status_tTest",
        "status_Wilcoxon",
        "status_tTest_abs",
        "status_Wilcoxon_abs",
        "num_pairs",
        "notes",
    ]


def test_one_pair_is_never_called_zero_spread():
    # One pair that differs by 0.4: the t-test returns no p-value.  One difference
    # has no spread to speak of, so the rule must NOT write p = 0.
    _, p_values, statuses, _, _ = _run_paired([0.5], [0.1])
    assert math.isnan(p_values["A_frequency_p_value_tTest"])
    assert statuses["status_tTest"] == "unexplained"


def test_table_carries_group_and_timepoint_columns(tmp_path):
    # A between-group test is about BOTH groups and about no single timepoint,
    # so both columns are present and empty.
    tested = _paired_site([0.1, 0.3, 0.2, 0.5], [0.0, 0.1, 0.4, 0.2])
    grouped = [(("contig1", "gene1", 2), tested)]
    perform_paired_tests(_paired_func(), grouped, 1, 1, str(tmp_path), "MAG_1")
    table = pd.read_csv(
        tmp_path / "MAG_1_two_sample_paired.tsv.gz",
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
