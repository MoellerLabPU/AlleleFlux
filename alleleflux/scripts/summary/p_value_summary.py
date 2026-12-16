#!/usr/bin/env python3
"""
Compile and Filter Significant Sites from AlleleFlux Test Results
=================================================================

This script processes and consolidates the output from various AlleleFlux
significance tests. It automatically discovers result files within a given
directory, includes all sites in the analysis, and applies FDR-BH correction
to control for multiple testing.

The script intelligently handles different p-value column naming conventions
from various tests (e.g., LMM, CMH, t-tests) and applies FDR-BH correction
to control for multiple testing.

Key Features:
- Automatic discovery of test result files from a single input directory.
- Intelligent identification of p-value columns for different test types.
- Inclusion of all sites for comprehensive FDR correction analysis.
- Consolidation of results from multiple tests and MAGs into one table.
- FDR-BH correction applied to each test type's concatenated results.
- Optional grouping by MAG ID for more stringent FDR correction.
- Optional generation of a human-readable summary report.

Usage:
    python compile_test_results.py --input-dir /path/to/alleleflux_results
                                 --outdir /path/to/output
                                 --timepoints pre_post
                                 --test-types lmm cmh paired_tTest
                                 --group-by-mag-id
"""

import argparse
import logging
import sys
from contextlib import contextmanager
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests
from tqdm import tqdm

from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.utilities import (
    STATUS_FLAT,
    STATUS_OK,
    STATUS_ZERO_SPREAD,
    extract_relevant_columns,
)

# The only labels a written test table may hold (see p_value_or_rule in
# utilities.py): the test's own p-value, or one written by rule when the test
# came back empty.  "unexplained" is an in-memory marker of the test steps, which
# stop before writing; reading it from a table means something went wrong.
ALLOWED_P_VALUE_STATUSES = (STATUS_OK, STATUS_FLAT, STATUS_ZERO_SPREAD)

# The two text columns every test table and every summary table carries, saying
# what a row is about:
#   group_analyzed      the group, for a test inside ONE group (one-group test,
#                       mixed model and CMH across time); "" otherwise
#   timepoint_analyzed  the timepoint, for a between-group CMH row on
#                       longitudinal data (one row per timepoint); "" otherwise
GROUP_AND_TIMEPOINT_COLS = ("group_analyzed", "timepoint_analyzed")

# Set up logger for this script
logger = logging.getLogger(__name__)


@contextmanager
def suppress_logger(logger_name, level=logging.WARNING):
    """Context manager to temporarily suppress a logger's output."""
    target_logger = logging.getLogger(logger_name)
    original_level = target_logger.level
    target_logger.setLevel(level)
    try:
        yield
    finally:
        target_logger.setLevel(original_level)


def find_test_files(
    input_dir: Path,
    test_types: list[str],
    timepoint_label: str,
    groups_label: str,
) -> dict[str, list[Path]]:
    """
    Find and group compressed TSV test result files by statistical test type.

    This function searches a given input directory for subdirectories matching a
    single comparison (pattern: f"{test_type}_{timepoint_label}-{groups_label}").
    Within each matching directory it collects all files ending with ".tsv.gz" and
    groups them by test type.

    Parameters
    ----------
    input_dir : Path
        Root directory under which test result subdirectories are located.
    test_types : list[str]
        List of test type identifiers (e.g., ["lmm", "two_sample_paired"]) to search for.
    timepoint_label : str
        Label identifying the timepoint segment of the directory name.
    groups_label : str
        The group-pair label (e.g. "40_AL") identifying the single comparison to
        summarize. Required: discovery is restricted to exactly this comparison's
        directory so a summary only ever sees its own pair. Without it, every group
        pair sharing the timepoint would be pooled into one summary and, for tests
        without a group column (e.g. two_sample_unpaired), conflated irrecoverably.

    Returns
    -------
    dict[str, list[Path]]
        A mapping from each test type to a (possibly empty) list of matching
        compressed TSV result file paths.

    Side Effects
    ------------
    Logs (via the module-level logger) informational messages about:
      * The root directory being searched.
      * How many files were found per test type and directory.

    Notes
    -----
    A test type key will always be present in the returned dictionary even if
    no corresponding files were found (value will be an empty list).

    Example
    -------
    >>> from pathlib import Path
    >>> test_files = find_test_files(
    ...     input_dir=Path("results"),
    ...     test_types=["lmm", "two_sample_paired"],
    ...     timepoint_label="tp1",
    ...     groups_label="40_AL",
    ... )
    >>> test_files["lmm"]  # list of Path objects (possibly empty)
    """

    test_files = {test_type: [] for test_type in test_types}
    logger.info(f"Searching for test results in: {input_dir}")

    for test_type in test_types:
        # Match exactly this comparison's directory, e.g.
        # 'two_sample_unpaired_5mo_10mo-40_AL' -- never other group pairs.
        for test_dir in input_dir.glob(f"{test_type}_{timepoint_label}-{groups_label}"):
            if test_dir.is_dir():
                found_files = list(test_dir.glob("*.tsv.gz"))

                if found_files:
                    test_files[test_type].extend(found_files)
                    logger.info(
                        f"  Found {len(found_files)} file(s) for test '{test_type}' in {test_dir.name}"
                    )

    return test_files


def process_results_file(
    filepath: Path, test_type: str, timepoint_label: str
) -> dict[str, pd.DataFrame]:
    """
    Process a results file for a given test type and timepoint, extracting and summarizing p-values.

    This function loads a gzipped, tab-separated CSV file, identifies p-value columns grouped by sub-test,
    validates or extracts the MAG ID, adds metadata columns, and processes each sub-test to calculate
    the minimum p-value. It sets appropriate test_type and group_analyzed values based on the input
    test_type and sub-test name. Finally, it consolidates the results into a single DataFrame and
    returns it in a dictionary keyed by a combination of test_type and timepoint_label.

    Parameters:
    -----------
    filepath : Path
        The path to the input CSV file (expected to be gzipped and tab-separated).
    test_type : str
        The type of test (e.g., 'lmm', 'lmm_across_time', 'cmh', 'cmh_across_time', 'single_sample').
        This influences how test_type and group_analyzed are set for each sub-test.
    timepoint_label : str
        A label for the timepoint or period associated with the data.

    Returns:
    --------
    dict[str, pd.DataFrame]
        A dictionary with a single key in the format '{test_type}_{timepoint_label}' and a value
        that is a pandas DataFrame containing the processed results. The DataFrame includes columns
        such as 'period', 'mag_id', 'contig', 'position', 'gene_id', 'test_type', 'group_analyzed',
        'timepoint_analyzed', 'min_p_value', 'source_file' (only those that exist in the data;
        'group_analyzed' and 'timepoint_analyzed' always, as text, "" when they do not apply)
        and, always last, 'p_value_status'. Returns an empty dict if the file is empty or no p-value columns are found.

    The p-value label
    -----------------
    Every test table carries one label column per sub-test, ``status_<sub-test>``, where
    ``<sub-test>`` is the text after ``p_value_`` in the p-value column names
    (``A_p_value_LMM_abs`` -> ``status_LMM_abs``; ``A_frequency_p_value_tTest_fat`` ->
    ``status_tTest_fat``).  It says where the site's p-value came from:

        ok           the test's own p-value
        flat         the test returned none and nothing changed: p-value 1 by rule
        zero_spread  the test returned none, no spread inside the groups and the groups
                     differ: p-value 0 by rule

    The label is copied to the output column ``p_value_status``.  Example: a paired-test
    site with base p-values (0.04, 0.30, 0.9, 0.9) and ``status_tTest == "ok"`` becomes one
    row with ``min_p_value == 0.04`` and ``p_value_status == "ok"``.

    No row is ever dropped here and no empty p-value is ever passed on: the test steps
    stop before writing a table with one, so meeting one means the table is not from the
    current code or was damaged.

    Raises:
    -------
    ValueError
        - If multiple MAG IDs are found in the file when 'mag_id' column is present.
        - If an unexpected sub-test name is encountered for 'single_sample' test type.
        - If a sub-test has no ``status_<sub-test>`` column (names the file and the column).
        - If any p-value cell of a sub-test is empty (names the file, the sub-test, the
          number of rows and the first 20 contig / position pairs).
        - If a status column holds anything other than ok / flat / zero_spread.
        - If the table has no ``group_analyzed`` or no ``timepoint_analyzed`` column.
        - For 'single_sample': if the group in the p-value column names is not the
          table's ``group_analyzed``.

    Notes:
    ------
    - Assumes the presence of certain columns like 'contig', 'position', 'gene_id' in the input file.
    - For 'single_sample' test type, sub-test names must start with 'tTest_' or 'Wilcoxon_' followed by the group.
    - Logs a warning (and returns nothing for the file) on an empty file or one without p-value columns.
    - Dependencies: pandas (pd), Path from pathlib, and custom functions like extract_relevant_columns,
      extract_mag_id_from_filepath, and a logger.
    """

    # Load the data
    # The two "what is this row about" columns are read as text: a group or
    # timepoint named with digits (20, 40) must stay "20", not become a number.
    df = pd.read_csv(
        filepath,
        sep="\t",
        compression="gzip",
        low_memory=False,
        dtype={col: str for col in GROUP_AND_TIMEPOINT_COLS},
    )
    if df.empty:
        logger.warning(f"File {filepath} for test '{test_type}' is empty. Skipping.")
        return {}
    # Every test table says which group and which timepoint a row is about.
    for col in GROUP_AND_TIMEPOINT_COLS:
        if col not in df.columns:
            raise ValueError(
                f"{filepath}: column '{col}' is missing (test_type={test_type}). "
                f"Every test table must carry '{GROUP_AND_TIMEPOINT_COLS[0]}' and "
                f"'{GROUP_AND_TIMEPOINT_COLS[1]}'; rerun the test step with the "
                f"current code."
            )
        # An empty cell is read as missing; write it back as the empty string.
        # A missing value would silently drop the row from the grouped
        # false-discovery correction in main().
        df[col] = df[col].fillna("").astype(str)
    # Identify all possible p-value columns, grouped by the sub-test
    p_value_cols_by_test = extract_relevant_columns(df, capture_str="p_value_")
    if not p_value_cols_by_test:
        logger.warning(f"No p-value columns found in {filepath}. Skipping.")
        return {}
    # Extract MAG ID once for the entire file
    if "mag_id" not in df.columns:
        mag_id = extract_mag_id_from_filepath(filepath, test_type)
    else:
        # Check if all rows have the same MAG ID
        unique_mag_ids = df["mag_id"].unique()
        if len(unique_mag_ids) != 1:
            raise ValueError(
                f"Multiple MAG IDs found in file {filepath}: {unique_mag_ids}. "
                f"Expected exactly one MAG ID per file."
            )
        mag_id = unique_mag_ids[0]
    # Add common metadata columns once
    df["mag_id"] = mag_id
    df["source_file"] = filepath.name
    df["period"] = timepoint_label
    all_subtest_dfs = []
    # Process each sub-test
    for sub_test_name, p_value_cols in p_value_cols_by_test.items():
        # --- Checks first: the label column, no empty p-value, known labels ---
        status_col = f"status_{sub_test_name}"
        if status_col not in df.columns:
            raise ValueError(
                f"{filepath}: column '{status_col}' is missing (test_type={test_type}, "
                f"sub_test={sub_test_name}). Every test table must carry one label "
                f"column per sub-test; rerun the test step with the current code."
            )

        # An empty cell in ANY base's p-value column counts: the site's p-value is
        # the minimum over its bases, and a minimum that skips an empty base would
        # hide it.
        rows_with_empty = df[p_value_cols].isna().any(axis=1)
        if rows_with_empty.any():
            site_cols = [c for c in ("contig", "position") if c in df.columns]
            first_sites = df.loc[rows_with_empty, site_cols].head(20)
            raise ValueError(
                f"{filepath}: {int(rows_with_empty.sum())} row(s) have an empty p-value "
                f"(test_type={test_type}, sub_test={sub_test_name}). A test table must "
                f"never hold an empty p-value. First rows:\n"
                f"{first_sites.to_string(index=False)}"
            )

        # A missing label is as wrong as an unknown word.
        found_labels = set(df[status_col].astype(object).where(df[status_col].notna()))
        unknown_labels = found_labels - set(ALLOWED_P_VALUE_STATUSES)
        if unknown_labels:
            raise ValueError(
                f"{filepath}: column '{status_col}' holds {sorted(map(str, unknown_labels))}; "
                f"allowed are {list(ALLOWED_P_VALUE_STATUSES)}."
            )

        # Work on a copy to avoid modifying the original DataFrame in the loop
        sub_df = df.copy()

        # Calculate minimum p-value for this sub-test
        sub_df["min_p_value"] = sub_df[p_value_cols].min(axis=1)
        # Where this sub-test's p-value came from (ok / flat / zero_spread).
        sub_df["p_value_status"] = df[status_col]
        # Name the test for the summary.  The group and the timepoint are NOT set
        # here any more: they come straight from the test table's two columns.
        new_test_type = f"{test_type}_{sub_test_name}"  # Default
        if test_type in ["lmm", "lmm_across_time"]:
            # The raw-value and absolute-value fits of the between-group model
            # are two different tests; the across-time model has only one.
            new_test_type = (
                "LMM_abs" if test_type == "lmm" and "_abs" in sub_test_name else "LMM"
            )
        elif test_type in ["cmh", "cmh_across_time"]:
            new_test_type = "CMH"
        elif test_type == "single_sample":
            # Sub-test names are "tTest_{group}" and "Wilcoxon_{group}".
            for prefix in ("tTest_", "Wilcoxon_"):
                if sub_test_name.startswith(prefix):
                    new_test_type = f"single_sample_{prefix[:-1]}"
                    group_in_name = sub_test_name[len(prefix) :]
                    break
            else:
                raise ValueError(
                    f"Unexpected sub-test name '{sub_test_name}' for single_sample test type in {filepath}. "
                )
            # The one-group test names its group twice: in its p-value column
            # names and in group_analyzed.  They must agree on every row.
            groups_in_table = sorted(set(df["group_analyzed"]))
            if groups_in_table != [group_in_name]:
                raise ValueError(
                    f"{filepath}: the p-value columns are for group "
                    f"'{group_in_name}' but group_analyzed holds {groups_in_table}."
                )

        sub_df["test_type"] = new_test_type

        # Select final columns
        output_cols = [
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
            # Kept last so every existing column keeps its place.
            "p_value_status",
        ]
        # Store results (only columns that exist) for this sub-test
        available_cols = [col for col in output_cols if col in sub_df.columns]
        all_subtest_dfs.append(sub_df[available_cols])

    # Create a filename-friendly key that groups results by test type and timepoint
    combined_key = f"{test_type}_{timepoint_label}"
    # Consolidate all sub-test data from this file into one DataFrame
    consolidated_df = pd.concat(all_subtest_dfs, ignore_index=True)

    return {combined_key: consolidated_df}


def extract_mag_id_from_filepath(filepath: Path, test_type: str) -> str:
    """
    Extract MAG ID from the filename using AlleleFlux naming conventions.

    Args:
        filepath: Path to the result file
        test_type: The test type being processed (e.g., 'lmm_across_time', 'two_sample_paired', 'cmh_across_time')

    Returns:
        MAG ID extracted from filename
    """
    filename = filepath.name

    # Look for the test_type pattern in the filename
    if f"_{test_type}" in filename:
        # Split on the test_type pattern and take the first part as MAG ID
        mag_id = filename.split(f"_{test_type}")[0]
        return mag_id


def main():
    """Main function to drive the script."""
    parser = argparse.ArgumentParser(
        description="Compile and filter significant sites from AlleleFlux test results.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--input-dir",
        type=Path,
        required=True,
        help="Directory containing subdirectories of AlleleFlux test results.",
    )
    parser.add_argument(
        "--p-value-threshold",
        type=float,
        default=0.05,
        help="P-value threshold for reference (currently unused as all sites are included for FDR correction).",
    )
    parser.add_argument(
        "--timepoints",
        type=str,
        required=True,
        help="A single timepoint combination label to include (e.g., 'pre_post' or 'pre').",
    )
    parser.add_argument(
        "--groups",
        type=str,
        required=True,
        help=(
            "The group-pair label (e.g. '40_AL') identifying the single comparison to "
            "summarize. Required: the summary is restricted to exactly this comparison "
            "so pairs are never pooled/conflated (which would also pool their FDR)."
        ),
    )
    parser.add_argument(
        "--test-types",
        nargs="+",
        default=[
            "two_sample_unpaired",
            "two_sample_paired",
            "lmm",
            "lmm_across_time",
            "cmh",
            "cmh_across_time",
            "single_sample",
        ],
        help="Space-separated list of test types to include (e.g., lmm cmh paired_tTest) (default: all).",
    )
    parser.add_argument(
        "--outdir", required=True, type=Path, help="Directory to save the output files."
    )
    parser.add_argument(
        "--prefix",
        type=str,
        default="p_value_summary",
        help="Prefix for the output file names.",
    )
    parser.add_argument(
        "--fdr-group-by-mag-id",
        action="store_true",
        help="Apply FDR correction separately for each MAG ID in addition to test_type and group_analyzed.",
    )
    args = parser.parse_args()

    setup_logging()

    # --- Main Workflow ---
    if not args.input_dir.exists():
        logger.error(f"Input directory does not exist: {args.input_dir}")
        sys.exit(1)

    # 1. Discover all relevant result files
    test_files = find_test_files(
        args.input_dir, args.test_types, args.timepoints, groups_label=args.groups
    )
    total_files = sum(len(files) for files in test_files.values())
    if total_files == 0:
        logger.error(
            "No result files found for the specified test types and timepoints. Exiting."
        )
        sys.exit(1)
    logger.info(f"Found a total of {total_files} files to process.")

    # 2. Process each file and collect significant sites by sub-test
    all_significant_sites_by_subtest = {}
    for test_type, file_paths in test_files.items():
        if not file_paths:
            logger.warning(f"No files found for test type '{test_type}'. Skipping.")
            continue

        logger.info(f"Processing {len(file_paths)} files for test type: '{test_type}'")
        for filepath in tqdm(
            file_paths,
            desc=f"Processing {test_type}",
            unit="file",
            total=len(file_paths),
        ):
            # Suppress utilities logger to avoid interrupting tqdm
            with suppress_logger("alleleflux.scripts.utilities.utilities"):
                significant_sites_by_subtest = process_results_file(
                    filepath, test_type, args.timepoints
                )

            # Organize results by sub-test with combined key
            for combined_key, significant_df in significant_sites_by_subtest.items():
                # Initialize the list for this combined key if it doesn't exist,
                # this prevents KeyError, when initializing the list for the first time for a combined key
                if combined_key not in all_significant_sites_by_subtest:
                    all_significant_sites_by_subtest[combined_key] = []
                all_significant_sites_by_subtest[combined_key].append(significant_df)

    # 3. Consolidate, sort, and save separate tables for each sub-test
    # Process each sub-test separately
    for combined_key, subtest_dataframes in all_significant_sites_by_subtest.items():
        logger.info(f"Consolidating significant sites for: {combined_key}")

        # Concatenate all dataframes for this sub-test
        if not subtest_dataframes:
            logger.warning(f"No dataframes for key '{combined_key}', skipping.")
            continue
        final_df = pd.concat(subtest_dataframes, ignore_index=True)

        # Define grouping columns for FDR correction. Correction is applied per group.
        # Both columns are always present and never missing ("" when they do
        # not apply), so the families are the same as before: one per test, per
        # group for within-group tests, per timepoint for between-group CMH.
        grouping_cols = ["test_type", *GROUP_AND_TIMEPOINT_COLS]

        # Group by mag_id is needed.
        if args.fdr_group_by_mag_id:
            grouping_cols.append("mag_id")

        logger.info(
            f"Applying FDR-BH correction grouping cols: {grouping_cols} within {combined_key}..."
        )

        # Apply FDR-BH correction within each group using transform.
        final_df["q_value"] = final_df.groupby(grouping_cols)["min_p_value"].transform(
            lambda x: multipletests(x, method="fdr_bh", alpha=args.p_value_threshold)[1]
        )

        # q_value was just appended at the end; move the label behind it so
        # p_value_status is the last column of every written summary table.
        final_df = final_df[
            [c for c in final_df.columns if c != "p_value_status"] + ["p_value_status"]
        ]

        # Create output filename using the combined key
        # Include the group-pair label so each file is self-describing once moved
        # out of its comparison directory, e.g.
        # 'p_value_summary_two_sample_unpaired_5mo_10mo-40_AL.tsv'.
        subtest_output_file = (
            args.outdir / f"{args.prefix}_{combined_key}-{args.groups}.tsv"
        )

        args.outdir.mkdir(parents=True, exist_ok=True)
        final_df.to_csv(subtest_output_file, sep="\t", index=False)
        logger.info(
            f"Successfully wrote {len(final_df):,} sites for {combined_key} to: {subtest_output_file}"
        )

    logger.info("Analysis complete.")


if __name__ == "__main__":
    main()
