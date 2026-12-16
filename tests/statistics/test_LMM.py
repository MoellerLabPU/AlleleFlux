#!/usr/bin/env python3
"""
Unit tests for alleleflux.scripts.statistics.LMM

Covers:
- Data prep helpers: plan_csv_loading, convert_suffix_to_long, detect_frequency_columns
- The one p-value rule (empty fit -> flat 1 / zero_spread 0 / stop)
- LMM core fit wrapper behavior on LinAlgError/constant response (mocked)
- Per-position aggregation in run_lmm_for_position (mocked fit)
- Task preparation filtering logic
- CLI pipeline happy path and error handling (mocked worker pool, I/O)
"""

import io
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
import pandas as pd

from alleleflux.scripts.statistics import LMM as lmm


class TestPlanCsvLoading(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp_path = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_column_mode_adds_time_and_base_freqs(self):
        # Create a minimal TSV to satisfy header read
        # Added subjectID column to ensure it is present
        df = pd.DataFrame(
            columns=["subjectID", "contig", "time", "A_frequency", "misc"]
        )
        f = self.tmp_path / "input.tsv"
        df.to_csv(f, sep="\t", index=False)

        base_dtype = {
            "subjectID": str,
            "contig": str,
            "gene_id": str,
            "position": int,
            "group": str,
            "replicate": str,
        }
        dtype = lmm.plan_csv_loading(base_dtype, "column", str(f))
        self.assertEqual(dtype["subjectID"], str)
        self.assertEqual(dtype["contig"], str)
        self.assertEqual(dtype["gene_id"], str)
        self.assertEqual(dtype["position"], int)
        # group/replicate remain as provided; time now set to category in column mode
        self.assertEqual(dtype["group"], str)
        self.assertEqual(dtype["replicate"], str)
        self.assertEqual(dtype["time"], "category")
        for col in ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]:
            self.assertEqual(dtype[col], "float32")

    def test_suffix_mode_detects_only_suffixed_freqs(self):
        # Header contains suffixed and diff columns; only suffixed should be added
        cols = [
            "subjectID",
            "contig",
            "gene_id",
            "position",
            "A_frequency_t1",
            "G_frequency_t2",
            "T_frequency_diff",  # should be excluded by regex
            "misc",
        ]
        df = pd.DataFrame(columns=cols)
        f = self.tmp_path / "input2.tsv"
        df.to_csv(f, sep="\t", index=False)

        base_dtype = {
            "subjectID": str,
            "contig": str,
            "gene_id": str,
            "position": int,
            "group": str,
            "replicate": str,
        }
        dtype = lmm.plan_csv_loading(base_dtype, "suffix", str(f))
        self.assertEqual(dtype["subjectID"], str)
        self.assertEqual(dtype["contig"], str)
        self.assertEqual(dtype["gene_id"], str)
        self.assertEqual(dtype["position"], int)
        self.assertEqual(dtype["group"], str)
        self.assertEqual(dtype["replicate"], str)
        self.assertIn("A_frequency_t1", dtype)
        self.assertIn("G_frequency_t2", dtype)
        self.assertEqual(dtype["A_frequency_t1"], "float32")
        self.assertNotIn("T_frequency_diff", dtype)


class TestConvertSuffixToLong(unittest.TestCase):
    def test_convert_success(self):
        wide = pd.DataFrame(
            {
                "subjectID": ["S1", "S2"],
                "contig": ["c1", "c1"],
                "gene_id": ["g1", "g1"],
                "position": [1, 1],
                "replicate": ["r1", "r2"],
                # A/T have two timepoints; G/C omitted intentionally
                "A_frequency_t1": [0.1, 0.2],
                "A_frequency_t2": [0.3, 0.4],
                "T_frequency_t1": [0.5, 0.6],
                "T_frequency_t2": [0.7, 0.8],
            }
        )
        long = lmm.convert_suffix_to_long(wide)
        # 2 replicates x 2 timepoints = 4 rows
        self.assertEqual(len(long), 4)
        self.assertIn("time", long.columns)
        self.assertSetEqual(set(long["time"].unique()), {"t1", "t2"})
        # Ensure values preserved for A at one replicate
        r1 = long[long["replicate"] == "r1"].sort_values("time")
        self.assertListEqual(list(r1["A_frequency"]), [0.1, 0.3])

    def test_convert_suffix_to_long_insufficient_suffixes(self):
        wide = pd.DataFrame(
            {
                "subjectID": ["S1", "S2"],
                "contig": ["c1", "c1"],
                "gene_id": ["g1", "g1"],
                "position": [1, 1],
                "replicate": ["r1", "r2"],
                "A_frequency_t1": [0.1, 0.2],
                # Only one timepoint, insufficient
            }
        )
        with self.assertRaises(ValueError) as cm:
            lmm.convert_suffix_to_long(wide)
        self.assertIn("Less than two timepoint suffixes", str(cm.exception))


class TestHelperFunctions(unittest.TestCase):
    def test_detect_frequency_columns(self):
        self.assertEqual(
            lmm.detect_frequency_columns("longitudinal"),
            [
                "A_frequency_diff_mean",
                "T_frequency_diff_mean",
                "G_frequency_diff_mean",
                "C_frequency_diff_mean",
            ],
        )
        self.assertEqual(
            lmm.detect_frequency_columns("single"),
            ["A_frequency", "T_frequency", "G_frequency", "C_frequency"],
        )
        self.assertEqual(
            lmm.detect_frequency_columns("across_time"),
            ["A_frequency", "T_frequency", "G_frequency", "C_frequency"],
        )

    def test_detect_frequency_columns_raises(self):
        with self.assertRaises(ValueError) as cm:
            lmm.detect_frequency_columns("invalid")
        self.assertIn("Unknown data_type", str(cm.exception))


class TestFitWrapper(unittest.TestCase):
    @patch("alleleflux.scripts.statistics.LMM.smf.mixedlm")
    def test_linAlgError_constant_values_sets_p_to_one(self, mock_mixedlm):
        # Configure mixedlm().fit() to raise LinAlgError (e.g., singular matrix)
        instance = MagicMock()

        def raise_fit(*args, **kwargs):
            raise np.linalg.LinAlgError("Singular matrix")

        instance.fit.side_effect = raise_fit
        mock_mixedlm.return_value = instance

        df = pd.DataFrame(
            {
                "subjectID": ["S1", "S2", "S3", "S4"],
                "group": ["g1", "g1", "g2", "g2"],
                "replicate": ["r1", "r2", "r1", "r2"],
                "y": [5.0, 5.0, 5.0, 5.0],  # constant response
            }
        )
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
        self.assertEqual(res["p_value"], 1.0)
        self.assertIn("p-value set to 1", res["notes"])  # explanatory note

    def test_fit_wrapper_predictor_already_categorical(self):
        # Ensure no error when predictor dtype is already category
        df = pd.DataFrame(
            {
                "subjectID": ["S1", "S2", "S3", "S4"],
                "group": pd.Series(["g1", "g1", "g2", "g2"], dtype="category"),
                "replicate": ["r1", "r2", "r1", "r2"],
                "y": [1.0, 1.1, 2.0, 2.1],
            }
        )
        with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
            instance = MagicMock()
            # Minimal params structure to satisfy downstream logic
            instance.fit.return_value = MagicMock(
                params=pd.Series({"Intercept": 0.0, "group[T.g2]": 1.0}),
                pvalues=pd.Series({"Intercept": 0.05, "group[T.g2]": 0.01}),
                tvalues=pd.Series({"Intercept": 1.2, "group[T.g2]": 2.5}),
                converged=True,
            )
            mock_mixedlm.return_value = instance
            res = lmm._fit_lmm_and_process_results(df, "y", "group")
            self.assertAlmostEqual(res["p_value"], 0.01)
            self.assertTrue(res["converged"])  # Should reflect mocked converged flag


class TestEnsureCategorical(unittest.TestCase):
    def test_no_copy_when_all_categorical(self):
        df = pd.DataFrame(
            {
                "group": pd.Series(["g1", "g2"], dtype="category"),
                "replicate": pd.Series(["r1", "r2"], dtype="category"),
                "time": pd.Series(["t1", "t2"], dtype="category"),
            }
        )
        same_df = lmm._ensure_categorical(df, ["group", "replicate", "time"])
        self.assertIs(same_df, df)

    def test_copy_when_cast_needed(self):
        df = pd.DataFrame(
            {
                "group": ["g1", "g2"],
                "replicate": ["r1", "r2"],
                "time": ["t1", "t2"],
            }
        )
        new_df = lmm._ensure_categorical(df, ["group", "replicate", "time"])
        self.assertIsNot(new_df, df)
        self.assertTrue(
            all(
                new_df[c].dtype.name == "category"
                for c in ["group", "replicate", "time"]
            )
        )


class TestPrepareTasksForLMM(unittest.TestCase):
    def test_filters_on_groups_replicates_and_nans(self):
        # Two positions, only one valid
        df = pd.DataFrame(
            {
                "subjectID": ["S1"] * 10,
                "contig": ["c1"] * 8 + ["c1"] * 2,
                "gene_id": ["g1"] * 10,
                "position": [1] * 8 + [2] * 2,
                "group": ["g1", "g1", "g2", "g2"] * 2 + ["g1", "g1"],
                "replicate": ["r1", "r2", "r1", "r2"] * 2 + ["r1", "r1"],
                # Valid freq data for first position, NaNs for second
                "A_frequency": [0.1, 0.2, 0.3, 0.4] * 2 + [np.nan, np.nan],
                "T_frequency": [0.2, 0.3, 0.4, 0.5] * 2 + [np.nan, np.nan],
                "G_frequency": [0.3, 0.2, 0.1, 0.0] * 2 + [np.nan, np.nan],
                "C_frequency": [0.0, 0.1, 0.2, 0.3] * 2 + [np.nan, np.nan],
            }
        )

        args = type("Args", (), {"data_type": "single", "min_sample_num": 2})()
        tasks = lmm.prepare_tasks_for_lmm(df, args)
        # Only the first position passes: 1 task
        self.assertEqual(len(tasks), 1)
        contig, gene_id, pos, sub_df, data_type = tasks[0]
        self.assertEqual((contig, gene_id, pos), ("c1", "g1", 1))
        self.assertEqual(data_type, "single")
        # Sub_df has no NaNs in required columns and two groups
        self.assertFalse(
            sub_df[["A_frequency", "T_frequency", "G_frequency", "C_frequency"]]
            .isna()
            .any()
            .any()
        )
        self.assertEqual(sub_df["group"].nunique(), 2)

    def test_filters_insufficient_replicates_per_group(self):
        df = pd.DataFrame(
            {
                "subjectID": ["S1"] * 6,
                "contig": ["c1"] * 6,
                "gene_id": ["g1"] * 6,
                "position": [1] * 6,
                "group": ["g1", "g1", "g1", "g2", "g2", "g2"],
                "replicate": [
                    "r1",
                    "r2",
                    "r3",
                    "r1",
                    "r1",
                    "r1",
                ],  # g1 has 3, g2 has only r1 (1 replicate)
                "A_frequency": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
                "T_frequency": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
                "G_frequency": [0.3, 0.2, 0.1, 0.0, 0.1, 0.2],
                "C_frequency": [0.0, 0.1, 0.2, 0.3, 0.2, 0.1],
            }
        )

        args = type("Args", (), {"data_type": "single", "min_sample_num": 2})()
        tasks = lmm.prepare_tasks_for_lmm(df, args)
        self.assertEqual(len(tasks), 0)  # No tasks because g2 has only 1 replicate

    def test_filters_less_than_two_replicates_total(self):
        df = pd.DataFrame(
            {
                "subjectID": ["S1"] * 4,
                "contig": ["c1"] * 4,
                "gene_id": ["g1"] * 4,
                "position": [1] * 4,
                "group": ["g1", "g1", "g2", "g2"],
                "replicate": ["r1", "r1", "r1", "r1"],  # All same replicate
                "A_frequency": [0.1, 0.2, 0.3, 0.4],
                "T_frequency": [0.2, 0.3, 0.4, 0.5],
                "G_frequency": [0.3, 0.2, 0.1, 0.0],
                "C_frequency": [0.0, 0.1, 0.2, 0.3],
            }
        )

        args = type("Args", (), {"data_type": "single", "min_sample_num": 1})()
        tasks = lmm.prepare_tasks_for_lmm(df, args)
        self.assertEqual(
            len(tasks), 0
        )  # No tasks because only 1 unique replicate total


class TestMainCLI(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    @patch("alleleflux.scripts.statistics.LMM.setup_logging")
    def test_main_suffix_without_across_time_raises(self, mock_log):
        with patch(
            "sys.argv",
            [
                "LMM.py",
                "--input_df",
                "dummy.tsv",
                "--output_dir",
                str(self.temp_path / "out"),
                "--mag_id",
                "MAG001",
                "--data_type",
                "single",
                "--input_time_format",
                "suffix",
                "--cpus",
                "1",
            ],
        ):
            with self.assertRaises(SystemExit):  # parser.error raises SystemExit
                lmm.main()

    @patch("alleleflux.scripts.statistics.LMM.setup_logging")
    def test_main_across_time_without_group_raises(self, mock_log):
        with patch(
            "sys.argv",
            [
                "LMM.py",
                "--input_df",
                "dummy.tsv",
                "--output_dir",
                str(self.temp_path / "out"),
                "--mag_id",
                "MAG001",
                "--data_type",
                "across_time",
                "--cpus",
                "1",
            ],
        ):
            with self.assertRaises(SystemExit):  # parser.error raises SystemExit
                lmm.main()

    def test_main_group_not_found_raises(self):
        df = pd.DataFrame(
            {
                "subjectID": ["S1", "S2"],
                "group": ["G1", "G1"],
                "time": ["t1", "t2"],
                "A_frequency": [0.1, 0.2],
            }
        )

        with (
            patch(
                "sys.argv",
                [
                    "LMM.py",
                    "--input_df",
                    "dummy.tsv",
                    "--output_dir",
                    str(self.temp_path / "out"),
                    "--mag_id",
                    "MAG001",
                    "--data_type",
                    "across_time",
                    "--group_to_analyze",
                    "G2",  # not in df
                    "--cpus",
                    "1",
                ],
            ),
            patch("alleleflux.scripts.statistics.LMM.setup_logging"),
            patch("pandas.read_csv", return_value=df),
        ):
            with self.assertRaises(ValueError) as cm:
                lmm.main()
            self.assertIn("Group 'G2' not found", str(cm.exception))

    def test_main_time_column_not_found_raises(self):
        df = pd.DataFrame(
            {
                "subjectID": ["S1", "S2"],
                "group": ["G1", "G1"],
                "A_frequency": [0.1, 0.2],  # no 'time' column
            }
        )

        with (
            patch(
                "sys.argv",
                [
                    "LMM.py",
                    "--input_df",
                    "dummy.tsv",
                    "--output_dir",
                    str(self.temp_path / "out"),
                    "--mag_id",
                    "MAG001",
                    "--data_type",
                    "across_time",
                    "--group_to_analyze",
                    "G1",
                    "--cpus",
                    "1",
                ],
            ),
            patch("alleleflux.scripts.statistics.LMM.setup_logging"),
            patch("pandas.read_csv", return_value=df),
            patch(
                "alleleflux.scripts.statistics.LMM.load_and_filter_data",
                return_value=df,
            ),
        ):
            with self.assertRaises(ValueError) as cm:
                lmm.main()
            self.assertIn("'time' column not found", str(cm.exception))

    def test_main_less_than_two_timepoints_raises(self):
        df = pd.DataFrame(
            {
                "subjectID": ["S1", "S2"],
                "group": ["G1", "G1"],
                "time": ["t1", "t1"],  # only one unique timepoint
                "A_frequency": [0.1, 0.2],
            }
        )

        with (
            patch(
                "sys.argv",
                [
                    "LMM.py",
                    "--input_df",
                    "dummy.tsv",
                    "--output_dir",
                    str(self.temp_path / "out"),
                    "--mag_id",
                    "MAG001",
                    "--data_type",
                    "across_time",
                    "--group_to_analyze",
                    "G1",
                    "--cpus",
                    "1",
                ],
            ),
            patch("alleleflux.scripts.statistics.LMM.setup_logging"),
            patch("pandas.read_csv", return_value=df),
            patch(
                "alleleflux.scripts.statistics.LMM.load_and_filter_data",
                return_value=df,
            ),
        ):
            with self.assertRaises(ValueError) as cm:
                lmm.main()
            self.assertIn("Only two unique timepoints are required", str(cm.exception))


if __name__ == "__main__":
    unittest.main()


# =============================================================================
# The one p-value rule in the mixed model
# -----------------------------------------------------------------------------
# The fit ALWAYS runs first and its own p-value is always kept (label "ok").
# Only when the fit comes back empty (NaN, or numpy's LinAlgError) do the data
# decide:
#     nothing changed anywhere                         -> p = 1, "flat"
#     no spread inside either group, groups differ     -> p = 0, "zero_spread"
#     anything else                                    -> "unexplained", step stops
# =============================================================================
import itertools

import pytest
from scipy import stats

from alleleflux.scripts.utilities.utilities import UnexplainedEmptyPValueError


def _shared_layout(control_values, treatment_values, response="y"):
    """Long table where every replicate has one row in EACH group.

    Example: control [0, 0], treatment [1, 1] ->
        replicate  group      y
        r0         control    0
        r1         control    0
        r0         treatment  1
        r1         treatment  1
    """
    n = len(control_values)
    return pd.DataFrame(
        {
            "replicate": pd.Categorical([f"r{i}" for i in range(n)] * 2),
            "group": pd.Categorical(["control"] * n + ["treatment"] * n),
            response: list(control_values) + list(treatment_values),
        }
    )


def _empty_fit_mock(mock_mixedlm):
    """Make smf.mixedlm(...).fit() return a result whose group p-value is NaN."""
    instance = MagicMock()
    instance.fit.return_value = MagicMock(
        params=pd.Series({"Intercept": 0.0, "group[T.treatment]": 1.0}),
        pvalues=pd.Series({"Intercept": 0.5, "group[T.treatment]": np.nan}),
        tvalues=pd.Series({"Intercept": 0.1, "group[T.treatment]": np.nan}),
        converged=True,
    )
    mock_mixedlm.return_value = instance


def _raising_fit_mock(mock_mixedlm):
    """Make smf.mixedlm(...).fit() raise numpy's singular-matrix error."""
    instance = MagicMock()
    instance.fit.side_effect = np.linalg.LinAlgError("Singular matrix")
    mock_mixedlm.return_value = instance


# Ordinary data: spread inside both groups, so an empty fit has no explanation.
_NOISY_CONTROL = [0.10, 0.30, 0.20, 0.45, 0.05, 0.25, 0.35, 0.15]
_NOISY_TREATMENT = [0.50, 0.20, 0.60, 0.40, 0.70, 0.30, 0.55, 0.65]


def test_empty_fit_with_no_spread_and_different_groups_gives_zero():
    df = _shared_layout([0.0] * 8, [1.0] * 8)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert res["p_value"] == 0.0
    assert res["status"] == "zero_spread"
    assert "p-value set to 0" in res["notes"]
    # The rule supplies only the p-value; no coefficient is invented.
    assert np.isnan(res["coef"]) and np.isnan(res["t_value"])


def test_same_data_without_patch_is_zero_either_way():
    # The real fit returns 0 or nothing on these data depending on the optimiser's
    # path; both must end as p = 0.
    df = _shared_layout([0.0] * 8, [1.0] * 8)
    res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert res["p_value"] == 0.0
    assert res["status"] in {"ok", "zero_spread"}


def test_linalg_error_with_no_spread_gives_zero():
    df = _shared_layout([0.0] * 8, [1.0] * 8)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _raising_fit_mock(mock_mixedlm)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert res["p_value"] == 0.0
    assert res["status"] == "zero_spread"
    assert "p-value set to 0" in res["notes"]


def test_linalg_error_with_nothing_changed_is_flat():
    df = _shared_layout([5.0] * 4, [5.0] * 4)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _raising_fit_mock(mock_mixedlm)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert res["p_value"] == 1.0
    assert res["status"] == "flat"
    assert "p-value set to 1" in res["notes"]


def test_empty_fit_on_ordinary_data_is_unexplained():
    df = _shared_layout(_NOISY_CONTROL, _NOISY_TREATMENT)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert np.isnan(res["p_value"])
    assert res["status"] == "unexplained"
    # The note says what the response looked like, so the site can be inspected.
    assert "variance" in res["notes"]


def test_linalg_error_on_ordinary_data_is_unexplained_and_names_the_error():
    df = _shared_layout(_NOISY_CONTROL, _NOISY_TREATMENT)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _raising_fit_mock(mock_mixedlm)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
    assert np.isnan(res["p_value"])
    assert res["status"] == "unexplained"
    assert "LinAlgError" in res["notes"]


def test_ordinary_fit_is_ok_and_keeps_the_fits_numbers():
    df = _shared_layout(_NOISY_CONTROL, _NOISY_TREATMENT)
    res = lmm._fit_lmm_and_process_results(df, "y", "group")
    direct = lmm.smf.mixedlm("y ~ group", df, groups=df["replicate"]).fit()
    assert res["status"] == "ok"
    assert res["notes"] == ""
    assert res["p_value"] == direct.pvalues["group[T.treatment]"]
    assert res["coef"] == direct.params["group[T.treatment]"]


def test_fit_number_is_kept_on_dust():
    # Rounding dust (1e-12) on a constant response: the fit is still asked first.
    # Whatever number it returns is kept; the rule fills in only if it returns none.
    dust = [1e-12, -2e-12, 3e-12, -1e-12, 2e-12, -3e-12, 1e-12, -2e-12]
    control = [0.5 + d for d in dust]
    treatment = [0.5 - d for d in dust]
    df = _shared_layout(control, treatment)
    res = lmm._fit_lmm_and_process_results(df, "y", "group")
    with warnings_silenced():
        try:
            direct_p = (
                lmm.smf.mixedlm("y ~ group", df, groups=df["replicate"])
                .fit()
                .pvalues["group[T.treatment]"]
            )
        except np.linalg.LinAlgError:
            direct_p = np.nan
    if np.isnan(direct_p):
        # Empty fit: all values within a millionth of each other -> nothing changed.
        assert res["status"] == "flat"
        assert res["p_value"] == 1.0
    else:
        assert res["status"] == "ok"
        assert res["p_value"] == direct_p


def warnings_silenced():
    """Context manager: hide statsmodels' convergence chatter in a direct fit."""
    import warnings as _warnings

    ctx = _warnings.catch_warnings()

    class _Silenced:
        def __enter__(self):
            ctx.__enter__()
            _warnings.simplefilter("ignore")

        def __exit__(self, *exc):
            return ctx.__exit__(*exc)

    return _Silenced()


def _single_site_table():
    """One site, 4 shared replicates, four bases: A flat, T differs, G flat, C differs."""
    n = 4
    return pd.DataFrame(
        {
            "replicate": pd.Categorical([f"r{i}" for i in range(n)] * 2),
            "group": pd.Categorical(["control"] * n + ["treatment"] * n),
            "A_frequency": [0.0] * n + [0.0] * n,
            "T_frequency": [0.0] * n + [1.0] * n,
            "G_frequency": [0.0] * n + [0.0] * n,
            "C_frequency": [1.0] * n + [0.0] * n,
        }
    )


def test_position_row_carries_site_statuses():
    sub_df = _single_site_table()
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        row = lmm.run_lmm_for_position(("c1", "g1", 7, sub_df, "single"))
    # Base by base: flat, zero_spread, flat, zero_spread.
    assert row["A_p_value_LMM"] == 1.0
    assert row["T_p_value_LMM"] == 0.0
    assert row["G_p_value_LMM"] == 1.0
    assert row["C_p_value_LMM"] == 0.0
    # The site's label is the label of the base that supplies the smallest p-value.
    assert row["status_LMM"] == "zero_spread"
    # Only the longitudinal mode fits absolute values.
    assert "status_LMM_abs" not in row
    assert "T: " in row["notes"] and "p-value set to 0" in row["notes"]


def test_position_row_has_abs_status_for_longitudinal():
    sub_df = _single_site_table().rename(
        columns={f"{b}_frequency": f"{b}_frequency_diff_mean" for b in "ATGC"}
    )
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        row = lmm.run_lmm_for_position(("c1", "g1", 7, sub_df, "longitudinal"))
    assert row["status_LMM"] == "zero_spread"
    assert row["status_LMM_abs"] == "zero_spread"


def test_position_with_one_predictor_level_raises():
    sub_df = _single_site_table()
    sub_df = sub_df[sub_df["group"] == "control"]
    with pytest.raises(ValueError, match="c1.*7"):
        lmm.run_lmm_for_position(("c1", "g1", 7, sub_df, "single"))


def test_agrees_with_paired_test_on_enumerated_sites():
    # Every treatment vector of length 4 over (0, 1) against an all-zero control,
    # each replicate in both groups (16 sites, real fits).  The paired t-test is the
    # yardstick: where it says p = 0 the mixed model must say 0, where it has no
    # answer (nothing changed) the mixed model must say 1, and nowhere else.
    control = [0.0] * 4
    checked = {"zero": 0, "one": 0, "other": 0}
    for treatment in itertools.product((0.0, 1.0), repeat=4):
        df = _shared_layout(control, treatment)
        res = lmm._fit_lmm_and_process_results(df, "y", "group")
        with np.errstate(all="ignore"):
            paired_p = stats.ttest_rel(treatment, control).pvalue
        assert res["status"] != "unexplained", treatment
        if np.isnan(paired_p):
            assert res["p_value"] == 1.0, treatment
            checked["one"] += 1
        elif paired_p == 0.0:
            assert res["p_value"] == 0.0, treatment
            checked["zero"] += 1
        else:
            assert 0.0 < res["p_value"] < 1.0, treatment
            assert res["status"] == "ok", treatment
            checked["other"] += 1
    # all-zero treatment -> 1; all-one treatment -> 0; the 14 mixed vectors -> a number
    assert checked == {"zero": 1, "one": 1, "other": 14}


class _InlinePool:
    """Stand-in for the worker pool (WorkerPool) that runs tasks in this process.

    The patched fit lives in the test process; a real worker process started
    without fork would not see it.
    """

    def __init__(self, processes=None):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def imap_unordered(self, func, tasks):
        return map(func, tasks)


def _longitudinal_input(tmp_path, treatment_values, control_values):
    """Write a one-site longitudinal input table and return its path."""
    n = len(control_values)
    df = pd.DataFrame(
        {
            "subjectID": [f"s{i}" for i in range(2 * n)],
            "contig": "c1",
            "gene_id": "g1",
            "position": 7,
            "group": ["control"] * n + ["treatment"] * n,
            "replicate": [f"r{i}" for i in range(n)] * 2,
            "A_frequency_diff_mean": list(control_values) + list(treatment_values),
            "T_frequency_diff_mean": [0.0] * (2 * n),
            "G_frequency_diff_mean": [0.0] * (2 * n),
            "C_frequency_diff_mean": [0.0] * (2 * n),
        }
    )
    path = tmp_path / "in.tsv"
    df.to_csv(path, sep="\t", index=False)
    return path


def _run_main(tmp_path, input_path):
    argv = [
        "LMM.py",
        "--input_df",
        str(input_path),
        "--output_dir",
        str(tmp_path / "out"),
        "--mag_id",
        "MAG001",
        "--data_type",
        "longitudinal",
        "--min_sample_num",
        "4",
        "--cpus",
        "1",
    ]
    with (
        patch("sys.argv", argv),
        patch("alleleflux.scripts.statistics.LMM.setup_logging"),
        patch("alleleflux.scripts.statistics.LMM.WorkerPool", _InlinePool),
    ):
        lmm.main()
    return tmp_path / "out" / "MAG001_lmm.tsv.gz"


def test_main_stops_on_unexplained(tmp_path):
    input_path = _longitudinal_input(tmp_path, _NOISY_TREATMENT, _NOISY_CONTROL)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        with pytest.raises(UnexplainedEmptyPValueError, match="mixed model"):
            _run_main(tmp_path, input_path)
    # Nothing is written when the step stops.
    assert not (tmp_path / "out" / "MAG001_lmm.tsv.gz").exists()


def test_main_writes_statuses_and_keeps_rule_filled_rows(tmp_path):
    # One site where every base's fit is empty: A differs with no spread (p = 0),
    # T/G/C never change (p = 1).  The row must be written, with no empty p-value.
    input_path = _longitudinal_input(tmp_path, [1.0] * 8, [0.0] * 8)
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        _empty_fit_mock(mock_mixedlm)
        out_path = _run_main(tmp_path, input_path)
    out = pd.read_csv(out_path, sep="\t")
    assert len(out) == 1
    assert out.loc[0, "status_LMM"] == "zero_spread"
    assert out.loc[0, "status_LMM_abs"] == "zero_spread"
    assert out.loc[0, "A_p_value_LMM"] == 0.0
    assert out.loc[0, "T_p_value_LMM"] == 1.0
    p_cols = [c for c in out.columns if "p_value_LMM" in c]
    assert len(p_cols) == 8
    assert out[p_cols].notna().all().all()


# --- The two columns that say which group / timepoint a row is about ---------


def _across_time_site_table(groups=("treatment",)):
    """The site of ``_single_site_table`` seen across time: the two timepoints
    are the predictor, and every row belongs to the group(s) given."""
    table = _single_site_table().rename(columns={"group": "time"})
    table["time"] = table["time"].cat.rename_categories(
        {"control": "pre", "treatment": "post"}
    )
    # One group for a proper across-time site; two to provoke the error.
    table["group"] = [groups[i % len(groups)] for i in range(len(table))]
    return table


def test_table_carries_group_and_timepoint_columns():
    first_keys = [
        "contig",
        "gene_id",
        "position",
        "group_analyzed",
        "timepoint_analyzed",
    ]
    with patch("alleleflux.scripts.statistics.LMM.smf.mixedlm") as mock_mixedlm:
        # The fit raises, so the rule fills every base from the data alone and
        # the stand-in needs no coefficient name ("group" or "time").
        _raising_fit_mock(mock_mixedlm)
        # Between groups: about both groups and no single timepoint.
        between = lmm.run_lmm_for_position(
            ("c1", "g1", 7, _single_site_table(), "single")
        )
        # Across time, inside one group: that group, and no single timepoint.
        across = lmm.run_lmm_for_position(
            ("c1", "g1", 7, _across_time_site_table(), "across_time")
        )
    assert list(between)[:5] == first_keys
    assert (between["group_analyzed"], between["timepoint_analyzed"]) == ("", "")
    assert list(across)[:5] == first_keys
    assert (across["group_analyzed"], across["timepoint_analyzed"]) == ("treatment", "")


def test_across_time_site_with_two_groups_raises():
    # An across-time fit is about ONE group.  Rows of two groups at a site mean
    # the input was not filtered to the group asked for: stop, do not guess.
    sub_df = _across_time_site_table(groups=("treatment", "control"))
    with pytest.raises(ValueError, match="one group.*c1.*7"):
        lmm.run_lmm_for_position(("c1", "g1", 7, sub_df, "across_time"))
