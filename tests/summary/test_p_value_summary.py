#!/usr/bin/env python3
"""
Unit Tests for P-Value Summary Script
====================================

This module contains comprehensive unit tests for the p_value_summary.py script,
which processes and consolidates AlleleFlux test results with FDR-BH correction.

Test Coverage:
- File discovery functionality
- P-value extraction and processing
- MAG ID extraction from filenames
- FDR-BH correction application
- Error handling and edge cases
- Integration with the main workflow

Usage:
    python -m unittest tests.test_p_value_summary
    python -m unittest discover tests -p "test_p_value_summary.py"
"""

import logging
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd
import pytest
from statsmodels.stats.multitest import multipletests

from alleleflux.scripts.summary.p_value_summary import (
    extract_mag_id_from_filepath,
    find_test_files,
    process_results_file,
)


class TestExtractMagIdFromFilepath(unittest.TestCase):
    """Test the extract_mag_id_from_filepath function."""

    def test_extract_mag_id_standard_format(self):
        """Test MAG ID extraction from standard filename format."""
        test_cases = [
            ("MAG001_lmm_across_time_results.tsv.gz", "lmm_across_time", "MAG001"),
            ("SAMPLE_123_cmh_results.tsv.gz", "cmh", "SAMPLE_123"),
            (
                "complex.mag.id_two_sample_paired_output.tsv.gz",
                "two_sample_paired",
                "complex.mag.id",
            ),
        ]

        for filename, test_type, expected_mag_id in test_cases:
            filepath = Path(filename)
            result = extract_mag_id_from_filepath(filepath, test_type)
            self.assertEqual(result, expected_mag_id)

    def test_extract_mag_id_no_test_type_in_filename(self):
        """Test behavior when test type is not found in filename."""
        filepath = Path("MAG001_different_test_results.tsv.gz")
        test_type = "lmm"

        # Should return None when pattern not found
        result = extract_mag_id_from_filepath(filepath, test_type)
        self.assertIsNone(result)


class TestProcessResultsFile(unittest.TestCase):
    """Test the process_results_file function."""

    def setUp(self):
        """Set up test data for processing."""
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

        # Create mock data
        self.test_data = pd.DataFrame(
            {
                "mag_id": ["MAG001", "MAG001", "MAG001"],
                "contig": ["contig1", "contig1", "contig2"],
                "position": [100, 200, 300],
                "gene_id": ["gene1", "gene1", "gene2"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                "p_value_test1": [0.01, 0.05, 0.001],
                "p_value_test2": [0.02, 0.08, 0.003],
                # One label column per sub-test, as every test step now writes.
                "status_test1": ["ok", "ok", "ok"],
                "status_test2": ["ok", "ok", "ok"],
                "other_column": ["A", "B", "C"],
            }
        )

    def tearDown(self):
        """Clean up temporary directory."""
        self.temp_dir.cleanup()

    def test_process_results_file_success(self):
        """Test successful processing of a results file."""
        # Create test file
        test_file = self.temp_path / "MAG001_lmm_results.tsv.gz"
        self.test_data.to_csv(test_file, sep="\t", compression="gzip", index=False)

        result = process_results_file(test_file, "lmm", "pre_post")

        # Check that results are returned
        self.assertIsInstance(result, dict)
        self.assertGreater(len(result), 0)

        # Check that the result key follows the new format
        expected_key = "lmm_pre_post"
        self.assertIn(expected_key, result)

        # Check that each sub-test has a DataFrame with the expected columns
        for key, df in result.items():
            self.assertIsInstance(df, pd.DataFrame)
            self.assertIn("min_p_value", df.columns)
            self.assertIn("mag_id", df.columns)
            self.assertIn("source_file", df.columns)
            self.assertIn("period", df.columns)
            self.assertIn("test_type", df.columns)

    def test_process_results_file_no_p_value_columns(self):
        """Test behavior when no p-value columns are found."""
        # Create test data without p-value columns
        data_no_pvals = pd.DataFrame(
            {
                "contig": ["contig1"],
                "position": [100],
                "gene_id": ["gene1"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                "other_column": ["A"],
            }
        )

        test_file = self.temp_path / "no_pvals_results.tsv.gz"
        data_no_pvals.to_csv(test_file, sep="\t", compression="gzip", index=False)

        # Mock extract_relevant_columns to return empty dict
        with patch(
            "alleleflux.scripts.summary.p_value_summary.extract_relevant_columns"
        ) as mock_extract:
            mock_extract.return_value = {}
            result = process_results_file(test_file, "lmm", "pre_post")
            self.assertEqual(result, {})

    def test_cmh_between_groups_timepoint_goes_to_timepoint_analyzed(self):
        """A between-group CMH row's timepoint lands in timepoint_analyzed, and
        group_analyzed stays empty (it used to receive the timepoint)."""
        cmh_df = pd.DataFrame(
            {
                "mag_id": ["MAG002", "MAG002", "MAG002"],
                "contig": ["c1", "c1", "c2"],
                "position": [10, 10, 30],
                "gene_id": ["g1", "g1", "g2"],
                "group_analyzed": "",
                "timepoint_analyzed": ["t0", "t1", "t1"],
                "p_value_CMH": [0.05, 0.01, 0.2],
                "status_CMH": ["ok", "ok", "ok"],
            }
        )
        test_file = self.temp_path / "MAG002_cmh.tsv.gz"
        cmh_df.to_csv(test_file, sep="\t", compression="gzip", index=False)

        df = process_results_file(test_file, "cmh", "pre_post")["cmh_pre_post"]
        self.assertEqual(list(df["group_analyzed"]), ["", "", ""])
        self.assertEqual(list(df["timepoint_analyzed"]), ["t0", "t1", "t1"])

    def test_empty_p_value_raises_and_names_the_sites(self):
        """An empty p-value never passes silently: the step stops and lists the sites."""
        df_with_na = pd.DataFrame(
            {
                "mag_id": ["MAG003", "MAG003", "MAG003"],
                "contig": ["c1", "c1", "c9"],
                "position": [1, 2, 77],
                "gene_id": ["g1", "g2", "g3"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                # Row 2: both bases empty.  Row 3: one base empty (still refused).
                "A_p_value_LMM": [0.05, None, 0.2],
                "T_p_value_LMM": [0.10, None, None],
                "status_LMM": ["ok", "ok", "ok"],
            }
        )
        test_file = self.temp_path / "MAG003_lmm.tsv.gz"
        df_with_na.to_csv(test_file, sep="\t", compression="gzip", index=False)
        with self.assertRaises(ValueError) as cm:
            process_results_file(test_file, "lmm", "pre_post")
        message = str(cm.exception)
        self.assertIn("MAG003_lmm.tsv.gz", message)
        self.assertIn("LMM", message)
        self.assertIn("2 row", message)  # how many rows
        self.assertIn("c9", message)  # which sites
        self.assertIn("77", message)

    def test_missing_status_column_raises(self):
        """A table written before the label columns existed is refused by name."""
        df = self.test_data.drop(columns=["status_test2"])
        test_file = self.temp_path / "MAG001_lmm_results.tsv.gz"
        df.to_csv(test_file, sep="\t", compression="gzip", index=False)
        with self.assertRaises(ValueError) as cm:
            process_results_file(test_file, "lmm", "pre_post")
        self.assertIn("status_test2", str(cm.exception))
        self.assertIn("MAG001_lmm_results.tsv.gz", str(cm.exception))

    def test_unknown_status_word_raises(self):
        """Only ok / flat / zero_spread may reach the summary."""
        df = self.test_data.copy()
        df["status_test1"] = ["ok", "failed", "ok"]
        test_file = self.temp_path / "MAG001_lmm_results.tsv.gz"
        df.to_csv(test_file, sep="\t", compression="gzip", index=False)
        with self.assertRaises(ValueError) as cm:
            process_results_file(test_file, "lmm", "pre_post")
        self.assertIn("failed", str(cm.exception))
        self.assertIn("status_test1", str(cm.exception))

    def test_unexplained_marker_is_refused_too(self):
        """The in-memory marker of the test steps must never be read from a table."""
        df = self.test_data.copy()
        df["status_test1"] = ["ok", "unexplained", "ok"]
        test_file = self.temp_path / "MAG001_lmm_results.tsv.gz"
        df.to_csv(test_file, sep="\t", compression="gzip", index=False)
        with self.assertRaises(ValueError):
            process_results_file(test_file, "lmm", "pre_post")

    def test_status_column_is_copied_per_sub_test(self):
        """Each sub-test's rows carry that sub-test's label as p_value_status."""
        df = pd.DataFrame(
            {
                "contig": ["c1", "c1", "c2"],
                "position": [10, 20, 30],
                "gene_id": ["g1", "g1", "g2"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                "A_p_value_tTest": [0.04, 1.0, 0.0],
                "T_p_value_tTest": [0.30, 1.0, 0.5],
                "A_p_value_Wilcoxon": [0.06, 1.0, 0.02],
                "T_p_value_Wilcoxon": [0.40, 1.0, 0.6],
                "status_tTest": ["ok", "flat", "zero_spread"],
                "status_Wilcoxon": ["ok", "flat", "ok"],
            }
        )
        test_file = self.temp_path / "MAG7_two_sample_paired.tsv.gz"
        df.to_csv(test_file, sep="\t", compression="gzip", index=False)
        out = process_results_file(test_file, "two_sample_paired", "pre_post")[
            "two_sample_paired_pre_post"
        ]
        ttest = out[out["test_type"] == "two_sample_paired_tTest"].sort_values(
            "position"
        )
        wilcoxon = out[out["test_type"] == "two_sample_paired_Wilcoxon"].sort_values(
            "position"
        )
        self.assertEqual(list(ttest["p_value_status"]), ["ok", "flat", "zero_spread"])
        self.assertEqual(list(ttest["min_p_value"]), [0.04, 1.0, 0.0])
        self.assertEqual(list(wilcoxon["p_value_status"]), ["ok", "flat", "ok"])
        self.assertEqual(list(wilcoxon["min_p_value"]), [0.06, 1.0, 0.02])
        # Last column of what this function hands back.
        self.assertEqual(out.columns[-1], "p_value_status")

    def test_single_sample_statuses_follow_the_group(self):
        """status_tTest_<group> feeds the rows whose group_analyzed is <group>."""
        df = pd.DataFrame(
            {
                "contig": ["c1", "c1"],
                "position": [10, 20],
                "gene_id": ["g1", "g1"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "fat",
                "timepoint_analyzed": "",
                "A_frequency_p_value_tTest_fat": [0.04, 1.0],
                "A_frequency_p_value_Wilcoxon_fat": [0.05, 1.0],
                "status_tTest_fat": ["ok", "flat"],
                "status_Wilcoxon_fat": ["ok", "flat"],
            }
        )
        test_file = self.temp_path / "MAG7_single_sample_fat.tsv.gz"
        df.to_csv(test_file, sep="\t", compression="gzip", index=False)
        out = process_results_file(test_file, "single_sample", "pre_post")[
            "single_sample_pre_post"
        ]
        self.assertEqual(set(out["group_analyzed"]), {"fat"})
        ttest = out[out["test_type"] == "single_sample_tTest"].sort_values("position")
        self.assertEqual(list(ttest["p_value_status"]), ["ok", "flat"])
        self.assertEqual(out.columns[-1], "p_value_status")


class TestFindTestFiles(unittest.TestCase):
    """Test that find_test_files selects the correct comparison directories.

    Regression coverage for the group-pair conflation bug: the script used to
    glob ``{test_type}_{timepoint}-*`` which swallowed *every* group-pair sharing
    a timepoint, so each comparison's summary pooled all pairs (e.g. 20_AL's file
    was byte-identical to 1D_AL's). The discovery must be restricted to the
    requested ``groups_label`` so a comparison only sees its own pair.
    """

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)
        # Two group pairs at the SAME timepoint, plus a different timepoint.
        self.layout = {
            "two_sample_unpaired_5mo_10mo-20_AL": "MAG1_two_sample_unpaired.tsv.gz",
            "two_sample_unpaired_5mo_10mo-1D_AL": "MAG1_two_sample_unpaired.tsv.gz",
            "two_sample_unpaired_5mo_22mo-20_AL": "MAG1_two_sample_unpaired.tsv.gz",
        }
        for dirname, fname in self.layout.items():
            d = self.root / dirname
            d.mkdir(parents=True)
            (d / fname).write_text("stub")

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_restricts_to_requested_group_pair(self):
        """With a groups_label, only the matching pair's dir is discovered."""
        result = find_test_files(
            self.root, ["two_sample_unpaired"], "5mo_10mo", groups_label="20_AL"
        )
        found = result["two_sample_unpaired"]
        self.assertEqual(len(found), 1)
        # The single hit must come from the 20_AL dir, not 1D_AL.
        self.assertIn("5mo_10mo-20_AL", str(found[0]))
        self.assertFalse(any("1D_AL" in str(p) for p in found))

    def test_does_not_match_other_timepoints(self):
        """The timepoint is pinned: 5mo_22mo dirs are never returned for 5mo_10mo."""
        result = find_test_files(
            self.root, ["two_sample_unpaired"], "5mo_10mo", groups_label="20_AL"
        )
        found = result["two_sample_unpaired"]
        self.assertFalse(any("5mo_22mo" in str(p) for p in found))

    def test_groups_label_is_required(self):
        """groups_label is mandatory: there is no all-pairs fallback to conflate on."""
        with self.assertRaises(TypeError):
            find_test_files(self.root, ["two_sample_unpaired"], "5mo_10mo")


class TestOutputFilenameIncludesGroups(unittest.TestCase):
    """The written summary filename must carry the group-pair label.

    Now that each summary is one comparison, the filename should be
    self-describing (e.g. ``p_value_summary_two_sample_unpaired_pre_post-fat_control.tsv``)
    rather than only the dir encoding the pair. Kept in lockstep with the rule
    output, dynamic_targets, and dnds_analysis input patterns.
    """

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)
        self.input_dir = self.root / "significance_tests"
        comp_dir = self.input_dir / "two_sample_unpaired_pre_post-fat_control"
        comp_dir.mkdir(parents=True)
        df = pd.DataFrame(
            {
                "contig": ["c1", "c1"],
                "position": [100, 200],
                "gene_id": ["g1", "g1"],
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                "p_value_tTest": [0.01, 0.5],
                "status_tTest": ["ok", "ok"],
            }
        )
        df.to_csv(
            comp_dir / "MAG1_two_sample_unpaired.tsv.gz",
            sep="\t",
            compression="gzip",
            index=False,
        )
        self.outdir = self.root / "out"

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_output_filename_contains_group_label(self):
        from alleleflux.scripts.summary import p_value_summary as pvs

        argv = [
            "alleleflux-p-value-summary",
            "--input-dir",
            str(self.input_dir),
            "--timepoints",
            "pre_post",
            "--groups",
            "fat_control",
            "--test-types",
            "two_sample_unpaired",
            "--outdir",
            str(self.outdir),
        ]
        with patch("sys.argv", argv):
            pvs.main()

        expected = (
            self.outdir / "p_value_summary_two_sample_unpaired_pre_post-fat_control.tsv"
        )
        written = list(self.outdir.glob("*.tsv"))
        self.assertEqual(
            [p.name for p in written],
            [expected.name],
            f"Expected {expected.name}, got {[p.name for p in written]}",
        )


class TestWrittenSummaryTable(unittest.TestCase):
    """What main() writes: old columns untouched, p_value_status added LAST."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)
        self.input_dir = self.root / "significance_tests"
        comp_dir = self.input_dir / "two_sample_unpaired_pre_post-fat_control"
        comp_dir.mkdir(parents=True)
        # Five sites; the smallest of each site's two base p-values is the site's
        # p-value: 0.001, 0.02, 0.03, 1.0 (flat), 0.0 (zero_spread).
        self.site_p_values = [0.001, 0.02, 0.03, 1.0, 0.0]
        df = pd.DataFrame(
            {
                "contig": ["c1"] * 5,
                "position": [100, 200, 300, 400, 500],
                "gene_id": ["g1"] * 5,
                # Every test table says which group / timepoint a row is about.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                "A_frequency_p_value_tTest": [0.001, 0.02, 0.5, 1.0, 0.0],
                "T_frequency_p_value_tTest": [0.9, 0.6, 0.03, 1.0, 1.0],
                "status_tTest": ["ok", "ok", "ok", "flat", "zero_spread"],
            }
        )
        df.to_csv(
            comp_dir / "MAG1_two_sample_unpaired.tsv.gz",
            sep="\t",
            compression="gzip",
            index=False,
        )
        self.outdir = self.root / "out"

    def tearDown(self):
        self.temp_dir.cleanup()

    def _run_main(self):
        from alleleflux.scripts.summary import p_value_summary as pvs

        argv = [
            "alleleflux-p-value-summary",
            "--input-dir",
            str(self.input_dir),
            "--timepoints",
            "pre_post",
            "--groups",
            "fat_control",
            "--test-types",
            "two_sample_unpaired",
            "--outdir",
            str(self.outdir),
        ]
        with patch("sys.argv", argv):
            pvs.main()
        (written,) = self.outdir.glob("*.tsv")
        return pd.read_csv(written, sep="\t").sort_values("position")

    def test_status_column_is_copied_and_written_last(self):
        out = self._run_main()
        self.assertEqual(out.columns[-1], "p_value_status")
        self.assertEqual(out.columns[-2], "q_value")
        self.assertEqual(
            list(out["p_value_status"]), ["ok", "ok", "ok", "flat", "zero_spread"]
        )
        self.assertEqual(list(out["min_p_value"]), self.site_p_values)

    def test_bh_values_unchanged_by_the_new_column(self):
        """q-values are Benjamini-Hochberg over the same p-values as before."""
        out = self._run_main()
        expected_q = multipletests(self.site_p_values, method="fdr_bh", alpha=0.05)[1]
        for got, expected in zip(out["q_value"], expected_q):
            self.assertAlmostEqual(got, expected, places=12)


class TestFdrCorrection(unittest.TestCase):
    """Test FDR-BH correction functionality."""

    def test_fdr_correction_calculation(self):
        """Test that FDR correction is calculated correctly."""
        # Create test p-values
        p_values = [0.01, 0.02, 0.03, 0.04, 0.05]
        alpha = 0.05

        # Calculate expected q-values using statsmodels
        _, expected_q_values, _, _ = multipletests(
            p_values, method="fdr_bh", alpha=alpha
        )

        # Test that our expected values match statsmodels output
        self.assertEqual(len(expected_q_values), len(p_values))
        self.assertTrue(all(q >= p for q, p in zip(expected_q_values, p_values)))

    def test_fdr_correction_edge_cases(self):
        """Test FDR correction with edge cases."""
        # Test with all significant p-values
        all_sig = [0.001, 0.002, 0.003]
        _, q_values_sig, _, _ = multipletests(all_sig, method="fdr_bh", alpha=0.05)
        self.assertTrue(all(q < 0.05 for q in q_values_sig))

        # Test with all non-significant p-values
        all_nonsig = [0.9, 0.95, 0.99]
        _, q_values_nonsig, _, _ = multipletests(
            all_nonsig, method="fdr_bh", alpha=0.05
        )
        self.assertTrue(all(q > 0.05 for q in q_values_nonsig))


if __name__ == "__main__":
    unittest.main()


# ---------------------------------------------------------------------------
# The two columns that say which group / timepoint a row is about
# ---------------------------------------------------------------------------

SUMMARY_COLUMNS = [
    "period",
    "mag_id",
    "contig",
    "position",
    "gene_id",
    "test_type",
    "group_analyzed",
    "timepoint_analyzed",
    "min_p_value",
    "source_file",
    "q_value",
    "p_value_status",
]


def _test_table(group_analyzed, timepoint_analyzed, p_column, p_values, status_column):
    """A minimal test table: one p-value column, one label column, and the two
    columns under test (a scalar is repeated on every row)."""
    n = len(p_values)
    return pd.DataFrame(
        {
            "contig": ["c1"] * n,
            "position": list(range(10, 10 * (n + 1), 10)),
            "gene_id": ["g1"] * n,
            "group_analyzed": group_analyzed,
            "timepoint_analyzed": timepoint_analyzed,
            p_column: p_values,
            status_column: ["ok"] * n,
        }
    )


def _write(table, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", compression="gzip", index=False)
    return path


def _run_summary(tmp_path, test_type, folder, file_name, table):
    """Run the whole summary step on one test table; return the written table
    with empty cells read back as "" (not NaN)."""
    from alleleflux.scripts.summary import p_value_summary as pvs

    _write(table, tmp_path / "significance_tests" / folder / file_name)
    outdir = tmp_path / "out"
    argv = [
        "alleleflux-p-value-summary",
        "--input-dir",
        str(tmp_path / "significance_tests"),
        "--timepoints",
        "pre_post",
        "--groups",
        "fat_control",
        "--test-types",
        test_type,
        "--outdir",
        str(outdir),
    ]
    with patch("sys.argv", argv):
        pvs.main()
    (written,) = outdir.glob("*.tsv")
    return pd.read_csv(written, sep="\t", keep_default_na=False)


def test_within_group_tests_fill_group_analyzed(tmp_path):
    # Across time inside a group (CMH and mixed model): the group, no timepoint.
    for test_type, file_name, p_column, status_column in (
        (
            "cmh_across_time",
            "MAG1_cmh_across_time_fat.tsv.gz",
            "p_value_CMH",
            "status_CMH",
        ),
        (
            "lmm_across_time",
            "MAG1_lmm_across_time_fat.tsv.gz",
            "A_p_value_LMM",
            "status_LMM",
        ),
    ):
        table = _test_table("fat", "", p_column, [0.04, 0.5], status_column)
        path = _write(table, tmp_path / test_type / file_name)
        out = process_results_file(path, test_type, "pre_post")[f"{test_type}_pre_post"]
        assert list(out["group_analyzed"]) == ["fat", "fat"], test_type
        assert list(out["timepoint_analyzed"]) == ["", ""], test_type


def test_between_group_tests_have_both_columns_empty(tmp_path):
    table = _test_table("", "", "A_p_value_tTest", [0.04, 0.5], "status_tTest")
    path = _write(table, tmp_path / "MAG1_two_sample_paired.tsv.gz")
    out = process_results_file(path, "two_sample_paired", "pre_post")[
        "two_sample_paired_pre_post"
    ]
    # Present, and the empty string (never NaN: NaN rows vanish from a groupby).
    assert list(out["group_analyzed"]) == ["", ""]
    assert list(out["timepoint_analyzed"]) == ["", ""]


@pytest.mark.parametrize("missing", ["group_analyzed", "timepoint_analyzed"])
def test_missing_group_column_raises(tmp_path, missing):
    table = _test_table("", "", "A_p_value_tTest", [0.04, 0.5], "status_tTest")
    path = _write(
        table.drop(columns=[missing]), tmp_path / "MAG1_two_sample_paired.tsv.gz"
    )
    with pytest.raises(ValueError) as error:
        process_results_file(path, "two_sample_paired", "pre_post")
    assert missing in str(error.value)
    assert "MAG1_two_sample_paired.tsv.gz" in str(error.value)


def test_one_group_table_must_agree_with_its_column_names(tmp_path):
    # The one-group test names its group twice: inside the p-value column names
    # (..._tTest_fat) and in group_analyzed.  They must say the same thing.
    table = _test_table(
        "control", "", "A_frequency_p_value_tTest_fat", [0.04, 0.5], "status_tTest_fat"
    )
    path = _write(table, tmp_path / "MAG1_single_sample_fat.tsv.gz")
    with pytest.raises(ValueError, match="fat.*control|control.*fat"):
        process_results_file(path, "single_sample", "pre_post")


def test_numeric_looking_names_stay_text(tmp_path):
    # Groups and timepoints named with digits (20, 40) must come out as "20",
    # never 20.0 or a number that no longer matches the sample sheet.
    table = _test_table("", ["20", "40"], "p_value_CMH", [0.04, 0.5], "status_CMH")
    path = _write(table, tmp_path / "MAG1_cmh.tsv.gz")
    out = process_results_file(path, "cmh", "pre_post")["cmh_pre_post"]
    assert list(out["timepoint_analyzed"]) == ["20", "40"]


def test_written_table_has_the_columns_in_order(tmp_path):
    table = _test_table("", "", "A_p_value_tTest", [0.04, 0.5], "status_tTest")
    out = _run_summary(
        tmp_path,
        "two_sample_unpaired",
        "two_sample_unpaired_pre_post-fat_control",
        "MAG1_two_sample_unpaired.tsv.gz",
        table,
    )
    assert list(out.columns) == SUMMARY_COLUMNS
    assert list(out["group_analyzed"]) == ["", ""]
    assert list(out["timepoint_analyzed"]) == ["", ""]


def test_q_values_match_the_old_families(tmp_path):
    # Between-group CMH on longitudinal data: one row per site and timepoint.
    # The correction was, and stays, separate per timepoint (the timepoint used to
    # sit in group_analyzed; it now sits in timepoint_analyzed).
    p_pre, p_post = [0.001, 0.02, 0.03, 0.5], [0.04, 0.0005, 0.9, 0.2]
    table = _test_table(
        "", ["pre"] * 4 + ["post"] * 4, "p_value_CMH", p_pre + p_post, "status_CMH"
    )
    table["position"] = [10, 20, 30, 40] * 2
    out = _run_summary(
        tmp_path, "cmh", "cmh_pre_post-fat_control", "MAG1_cmh.tsv.gz", table
    )
    for timepoint, p_values in (("pre", p_pre), ("post", p_post)):
        rows = out[out["timepoint_analyzed"] == timepoint].sort_values("position")
        expected = multipletests(p_values, method="fdr_bh", alpha=0.05)[1]
        assert list(rows["min_p_value"]) == p_values
        for got, want in zip(rows["q_value"], expected):
            assert got == pytest.approx(want, abs=1e-12)
    assert set(out["group_analyzed"]) == {""}
