#!/usr/bin/env python
"""
CMH Test Runner for AlleleFlux
-----------------------------
Performs Cochran-Mantel-Haenszel (CMH) tests on allele count data for metagenome-assembled genomes (MAGs),
leveraging R's mantelhaen.test via rpy2. Supports multiprocessing and progress tracking.

Supports three analysis modes:
1. Single timepoint: Compare two groups within a single timepoint
2. Longitudinal: Compare two groups, once for each timepoint
3. Across time: Compare the same group across different timepoints

Usage:
    python cmh_test.py --input_df <input.tsv> --preprocessed_df <preprocessed.tsv> --mag_id <MAG> --output_dir <dir> --data_type <type>

    For across_time mode:
    python cmh_test.py --input_df <input.tsv> --preprocessed_df <preprocessed.tsv> --mag_id <MAG> --output_dir <dir> --data_type across_time --group <group_name>
"""

import argparse
import logging
import os
from functools import partial
from multiprocessing import cpu_count
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
import rpy2.robjects as ro
from rpy2.rinterface_lib.embedded import RRuntimeError
from rpy2.robjects import default_converter, pandas2ri, r
from rpy2.robjects.conversion import localconverter
from rpy2.robjects.packages import importr
from tqdm import tqdm

from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.utilities import (
    STATUS_OK,
    STATUS_UNEXPLAINED,
    stop_on_unexplained,
    input_has_column,
    load_allele_freq_inputs,
    load_and_filter_data,
    relabel_groups_from_metadata,
)
from alleleflux.scripts.utilities.worker_pool import WorkerPool

NUCLEOTIDES: List[str] = ["A", "T", "G", "C"]

logger = logging.getLogger(__name__)


def process_group(
    args: Tuple[Tuple[str, str, int], pd.DataFrame],
    min_sample_num: int,
    group_1_name: str,
    group_2_name: str,
    mag_id: str,
    timepoint: Optional[str] = None,
    group_analyzed: str = "",
) -> dict:
    """
    Processes a group of allele count data for a specific gene position and performs the Cochran-Mantel-Haenszel (CMH) test.

    Parameters:
        args (Tuple[Tuple[str, str, int], pd.DataFrame]):
            A tuple containing:
                - name (Tuple[str, str, int]): Identifiers for the group (contig, gene_id, position).
                - df_group (pd.DataFrame): DataFrame containing allele counts for the group.
        min_sample_num (int): Minimum number of samples required for the CMH test.
        group_1_name (str): Name of the first comparison group.
        group_2_name (str): Name of the second comparison group.
        mag_id (str): Identifier for the metagenome-assembled genome (MAG).
        timepoint (Optional[str]): The timepoint identifier for longitudinal data.

    Returns:
        dict or None:
            - None if the site is not tested (too few replicates in both groups,
              or fewer than two informative bases; see ``prepare_cmh_input``).
            - Otherwise a dictionary with the site's identifiers,
              ``group_analyzed`` (the group for an across-time test, else ""),
              ``timepoint_analyzed`` (the row's timepoint for a between-group
              test on longitudinal data, else ""), ``num_pairs``,
              ``p_value_CMH``, ``status_CMH`` and ``notes``:

              ==============================  ===========  ===============  ==========================
              What R did                      p_value_CMH  status_CMH       notes
              ==============================  ===========  ===============  ==========================
              returned a number               that number  ``ok``           (empty)
              raised an error                 NaN          ``unexplained``  ``RRuntimeError: <message>``
              returned NaN                    NaN          ``unexplained``  ``R returned no p-value``
              ==============================  ===========  ===============  ==========================

              ``unexplained`` is an in-memory marker only: ``main`` hands every
              result to ``combine_results_or_stop``, which stops the step when
              any site carries it, so a written table holds ``ok`` rows only.  CMH has no rule-filled
              p-value: a site with no comparison in it is not tested at all.
    """
    name, df_group = args  # Unpack the args tuple
    contig, gene_id, position = name  # Extract identifiers
    # The two columns that say what a row is about, always written as text:
    #   between groups, longitudinal -> the row's timepoint, no group
    #   between groups, one timepoint in the run -> both empty
    #   across time inside a group -> the group, no timepoint
    timepoint_analyzed = "" if timepoint is None else str(timepoint)

    # Prepare the input for CMH test
    pivoted_filtered = prepare_cmh_input(
        df_group, group_1_name, group_2_name, min_sample_num
    )
    if pivoted_filtered is None:
        return None  # Skip if not enough data

    # logging.info(f"Running CMH for {contig}:{position}")
    # Run the CMH test in R
    try:
        cmh_result = run_cmh_test_in_r(pivoted_filtered)
    except RRuntimeError as e:
        logger.error(
            f"Error running CMH test for {contig}:{position} in MAG {mag_id}: {e}"
        )
        # R refused the table.  Keep the row (with R's message) so the step can
        # list every such site and stop once all sites are done.
        result = {
            "mag_id": mag_id,
            "contig": contig,
            "gene_id": gene_id,
            "position": position,
            "group_analyzed": group_analyzed,
            "timepoint_analyzed": timepoint_analyzed,
            "num_pairs": len(pivoted_filtered),
            "p_value_CMH": np.nan,
            "status_CMH": STATUS_UNEXPLAINED,
            "notes": f"RRuntimeError: {str(e).rstrip('\n')}",
        }
        return result

    # R can also answer NaN without raising (0/0 in the two-base formula).  That
    # is an empty p-value too: same marker, the step stops.
    r_answered = not pd.isna(cmh_result)
    result = {
        "mag_id": mag_id,
        "contig": contig,
        "gene_id": gene_id,
        "position": position,
        "group_analyzed": group_analyzed,
        "timepoint_analyzed": timepoint_analyzed,
        "num_pairs": len(pivoted_filtered),
        "p_value_CMH": cmh_result if r_answered else np.nan,
        "status_CMH": STATUS_OK if r_answered else STATUS_UNEXPLAINED,
        "notes": "" if r_answered else "R returned no p-value",
    }
    return result


def get_informative_strata(
    pivoted_df: pd.DataFrame, group_1_name: str, group_2_name: str
) -> List[str]:
    """
    List the bases that carry a comparison for the CMH test at one site.

    CMH compares the two groups INSIDE each replicate (the replicate is the
    stratum).  A base is informative only if at least one replicate has reads of
    that base AND reads of at least one other base, counting both groups'
    reads: only then can the groups differ in their mix of bases within a
    replicate.

    A base that never shares a replicate with another base (a "lonely" base)
    carries no comparison.  Handing it to R makes ``mantelhaen.test`` fail: with
    three or more bases the base's row and column of the variance matrix are all
    zero (``qr.solve``: singular matrix), with two bases the statistic is 0/0
    (NaN).  So a site R answers today has no lonely base, and leaving lonely
    bases out cannot change a p-value R already gives (pinned by brute force in
    ``tests/statistics/test_CMH.py``).

    Args:
        pivoted_df: one row per replicate; read-count columns named
            ``{group}_{base}`` for both groups.
        group_1_name: name of the first group.
        group_2_name: name of the second group.

    Returns:
        The informative bases, in the order of ``NUCLEOTIDES``.  Sharing is
        mutual (if A meets G in a replicate, G meets A there), so the list has
        either no base or at least two.

    Example (reads summed over both groups, per replicate):

        =========  ===  ===  ===  ===
        replicate    A    T    G    C
        =========  ===  ===  ===  ===
        1           18    0    4    0
        2            0    4    0    0
        3           43    0    8    0
        =========  ===  ===  ===  ===

        A and G share replicates 1 and 3 -> informative.  T is seen only in
        replicate 2, which shows nothing else -> not informative.  C has no
        reads.  Result: ``["A", "G"]``.  Replicate 2 then holds no reads of A or
        G and is removed by the caller's "more than one read" filter.
    """
    # Reads of each base per replicate, both groups together.  Bases whose two
    # group columns are not both present are left out, as before.
    per_replicate = {}
    for base in NUCLEOTIDES:
        col1 = f"{group_1_name}_{base}"
        col2 = f"{group_2_name}_{base}"
        if col1 in pivoted_df.columns and col2 in pivoted_df.columns:
            per_replicate[base] = (pivoted_df[col1] + pivoted_df[col2]).to_numpy()
    if not per_replicate:
        return []

    # present[i, j] is True when replicate i has at least one read of base j.
    present = np.column_stack([reads > 0 for reads in per_replicate.values()])
    # A replicate holds a comparison when it shows two or more bases.
    shows_two_or_more = present.sum(axis=1) >= 2
    # A base is informative when it is seen in at least one such replicate.
    informative_mask = present[shows_two_or_more].any(axis=0)
    return [base for base, keep in zip(per_replicate, informative_mask) if keep]


def prepare_cmh_input(
    df_group: pd.DataFrame,
    group_1_name: str,
    group_2_name: str,
    min_sample_num: int,
) -> Optional[pd.DataFrame]:
    """
    Prepares input data for the Cochran-Mantel-Haenszel (CMH) test by aggregating nucleotide counts
    for two specified groups and filtering for informative bases and shared replicates.

    The function performs the following steps:
    - Splits the input DataFrame into two groups based on the provided group names.
    - Turns category labels (group, replicate) into plain text for this site's rows.
    - Aggregates nucleotide counts by contig, position, group, and replicate.
    - Identifies replicates shared between both groups and filters out those not present in both.
    - Pivots the data so that each row corresponds to a replicate, and columns represent nucleotide counts per group.
    - Identifies informative nucleotide bases: those that share at least one replicate with
      another base (see ``get_informative_strata``); a base seen only in replicates that
      show nothing else is left out.
    - Filters out replicates with total nucleotide count less than or equal to 1.
    - Ensures that the number of replicates meets the minimum sample requirement.

    Parameters
    ----------
    df_group : pd.DataFrame
        Input DataFrame containing columns: 'contig', 'position', 'group', 'replicate', and nucleotide counts.
    group_1_name : str
        Name of the first group to compare.
    group_2_name : str
        Name of the second group to compare.
    min_sample_num : int
        Minimum number of shared replicates required to proceed.

    Returns
    -------
    Optional[pd.DataFrame]
        A DataFrame formatted for CMH test input, containing only informative bases and shared replicates,
        or None if requirements are not met (e.g., insufficient replicates or informative bases).

    Notes
    -----
    A replicate is a pair only when BOTH groups have a row for it at this site,
    whichever way the caller stores the labels.  Example: replicates 1-4, the
    fourth with reads in ``fat`` and no row in ``control`` -> three pairs
    (1, 2, 3); with ``min_sample_num`` 4 the site is not tested (``None``).
    """
    # Split group into two based on group name
    group1_df = df_group[df_group["group"] == group_1_name]
    group2_df = df_group[df_group["group"] == group_2_name]

    if group1_df.empty or group2_df.empty:
        return None  # If either group is missing, cannot proceed

    # Combine both groups for aggregation
    combined_df = pd.concat([group1_df, group2_df])

    # Labels as plain text for the rest of this function.  The loader hands
    # group / replicate over as pandas categories when the input files hold
    # the same label sets (as text otherwise), and a category remembers every
    # label it has seen.  Grouping on categories makes pandas add a zero row
    # for each (group, replicate) combination that has no data, so a replicate
    # with NO row in one group came out as a "shared" replicate: min_sample_num
    # was met by pairs with reads on one side only, and a label with no row at
    # all reached R as an empty stratum, which mantelhaen.test refuses.  As
    # text, only the rows that exist are grouped.  Done here, on one site's
    # handful of rows, so the big table keeps its compact category columns.
    # astype(object), not astype(str): a missing label stays missing instead
    # of becoming the text "nan".
    for label_column in ("group", "replicate"):
        if isinstance(combined_df[label_column].dtype, pd.CategoricalDtype):
            combined_df[label_column] = combined_df[label_column].astype(object)

    # Aggregate nucleotide counts by contig, position, group, and replicate
    # Get the sum of each nucleotide for each replicate
    aggregated_df = (
        combined_df.groupby(["contig", "position", "group", "replicate"], dropna=False)[
            NUCLEOTIDES
        ]
        .sum()
        .reset_index()
    )

    # Find unique replicates present in both groups
    reps_by_group = aggregated_df.groupby("group")["replicate"].unique()

    # Get shared replicates
    shared_reps = np.intersect1d(
        reps_by_group[group_1_name], reps_by_group[group_2_name]
    )

    # Skip if not enough replicates
    if len(shared_reps) < min_sample_num:
        return None

    # Keep only replicates present in both groups
    subset = aggregated_df[aggregated_df["replicate"].isin(shared_reps)]

    # Pivot so each row is a replicate, columns are group_nucleotide (e.g., control_A)
    pivoted = (
        subset.pivot(
            index=["contig", "position", "replicate"],
            columns="group",
            values=NUCLEOTIDES,
        )
        .fillna(0)
        .astype(int)
    )
    # Flatten MultiIndex columns: (nucleotide, group) -> 'group_nucleotide'
    pivoted.columns = [f"{group}_{nt}" for nt, group in pivoted.columns]
    pivoted = pivoted.reset_index()

    # Keep a base only if some replicate has reads of it AND of another base.
    informative_bases = get_informative_strata(pivoted, group_1_name, group_2_name)

    # No replicate shows two bases: there is no comparison at this site, so it is
    # not tested.  (Handed to R, such a table gives NaN or a singular-matrix error.)
    if len(informative_bases) < 2:
        return None  # Need at least two informative bases for CMH

    # Build list of columns to keep: contig, position, replicate, and informative group_nucleotide columns
    keep_cols = ["contig", "position", "replicate"]
    for base in informative_bases:
        keep_cols += [f"{group_1_name}_{base}", f"{group_2_name}_{base}"]
    pivoted_subset = pivoted[keep_cols].copy()

    nucleotide_cols = [
        col
        for col in pivoted_subset.columns
        if any(col.endswith(f"_{nuc}") for nuc in NUCLEOTIDES)
    ]
    # Sum all nucleotide columns to get the total count for each replicate
    pivoted_subset["total"] = pivoted_subset[nucleotide_cols].sum(axis=1)

    # Filter out replicates with total <= 1, else we get the error:
    # sample size in each stratum must be > 1
    # The total counts informative bases only, so a replicate that showed just a
    # left-out (lonely) base has total 0 here and is removed with the rest.
    pivoted_filtered = (
        pivoted_subset[pivoted_subset["total"] > 1].copy().drop(columns=["total"])
    )

    # Skip if not enough replicates after filtering
    if len(pivoted_filtered) < min_sample_num:
        return None

    return pivoted_filtered


def run_cmh_test_in_r(pivoted_filtered: pd.DataFrame) -> Optional[float]:
    """
    Runs the Cochran-Mantel-Haenszel (CMH) test in R on a given pivoted and filtered pandas DataFrame.

    This function transfers the provided DataFrame to the R environment, reshapes it for analysis,
    constructs a 3D contingency table, and performs the CMH test using R's `mantelhaen.test`.
    The DataFrame is expected to have columns: 'contig', 'position', 'replicate', and additional columns
    with group and nucleotide information separated by an underscore (e.g., 'fat_A', 'control_A').

    Args:
        pivoted_filtered (pd.DataFrame): A pandas DataFrame containing the data to be analyzed,
            with specific columns as described above.

    Returns:
        Optional[float]: The p-value from the CMH test if successful, otherwise None.
    """
    # Transfer DataFrame to R (new rpy2 conversion API)
    with localconverter(default_converter + pandas2ri.converter):
        ro.globalenv["r_df"] = pivoted_filtered
    # R code is generic: group names are parsed from column names
    r(f"""
        library(tidyr)
        # Convert wide to long format for R
        melted <- pivot_longer(
            r_df,
            cols = -c(contig, position, replicate),
            names_to = c("group", "nucleotide"),
            names_sep = "_",
            values_to = "count"
        )
        melted$count <- as.integer(melted$count)
        # Build 3D contingency table
        # Last dimension needs to be the 'strata' ie. replicate. Firt 2 columns are interchangeable
        tab3d <- xtabs(count ~ group + nucleotide + replicate, data = melted)
        # Run CMH test
        cmh_result <- mantelhaen.test(tab3d, alternative = c("two.sided"), correct=FALSE)$p.value
        """)
    # cmh_result is an R vector of length 1
    cmh_result = ro.globalenv["cmh_result"]
    return cmh_result[0]


def run_cmh_tests(
    df: pd.DataFrame,
    mag_id: str,
    cpus: int,
    min_sample_num: int,
    timepoint: Optional[str] = None,
) -> Optional[pd.DataFrame]:
    """
    Run CMH test workflow on the given DataFrame.

    Args:
        df: DataFrame containing the data to process
        mag_id: MAG identifier
        cpus: Number of CPUs to use
        min_sample_num: Minimum number of samples required
        timepoint: Timepoint identifier for longitudinal data

    Returns:
        Optional[pd.DataFrame]: one row per tested site, None when no site was
        tested.  A site R refused, or answered NaN for, is IN the table with
        ``status_CMH`` = ``unexplained`` and an empty p-value.  This function
        does not stop on such a site: for longitudinal data it runs once per
        timepoint, and the stop has to come after every timepoint is done, so the
        caller passes all tables to ``combine_results_or_stop``.
    """
    groups = df["group"].unique()
    if len(groups) != 2:
        raise ValueError(
            f"Expected exactly 2 groups, but found {len(groups)} groups: {groups}"
        )
    group_1, group_2 = groups
    logger.info(f"Grouping data by contig, gene_id and position")
    grouped = df.groupby(["contig", "gene_id", "position"], dropna=False)
    count = len(grouped)
    logger.info(
        f"Analyzing {count:,} positions for CMH tests between {group_1} and {group_2}{f' (timepoint: {timepoint})' if timepoint else ''} using {cpus} cores"
    )
    # WorkerPool, not multiprocessing.Pool: a worker killed from outside stops the
    # step with an error instead of leaving it waiting for ever (see worker_pool.py).
    with WorkerPool(processes=cpus) as pool:
        worker = partial(
            process_group,
            min_sample_num=min_sample_num,
            group_1_name=group_1,
            group_2_name=group_2,
            mag_id=mag_id,
            timepoint=timepoint,
        )
        results = [
            res
            for res in tqdm(
                pool.imap_unordered(worker, grouped),
                total=count,
                desc=f"Running CMH test{(f' {timepoint}' if timepoint else '')}",
            )
            if res is not None
        ]
    if not results:
        logger.warning(
            f"No results for {mag_id} {f' (timepoint: {timepoint})' if timepoint else ''}."
        )
        return None

    # Unanswered sites stay in the table (marked "unexplained"); the caller
    # stops the step once every timepoint is done (combine_results_or_stop).
    return pd.DataFrame(results)


def run_cmh_tests_across_time(
    df: pd.DataFrame,
    mag_id: str,
    cpus: int,
    min_sample_num: int,
    group_to_analyze: str,
) -> Optional[pd.DataFrame]:
    """
    Run CMH test workflow comparing the same group across different timepoints.

    Args:
        df: DataFrame containing the data for both timepoints
        mag_id: MAG identifier
        cpus: Number of CPUs to use
        min_sample_num: Minimum number of samples required
        group_to_analyze: The group name to analyze across timepoints

    Returns:
        Optional[pd.DataFrame]: one row per tested site (``group_analyzed``
        holds the group, ``timepoint_analyzed`` is empty), None when no site was tested.  A site R refused, or
        answered NaN for, is IN the table with ``status_CMH`` = ``unexplained``;
        the caller stops the step through ``combine_results_or_stop``.
    """
    # Filter data for the specified group only
    group_df = df[df["group"] == group_to_analyze].copy()

    # Check we have exactly two timepoints
    timepoints = group_df["time"].unique()
    if len(timepoints) != 2:
        raise ValueError(
            f"Expected exactly 2 timepoints for group '{group_to_analyze}', but found {len(timepoints)}: {timepoints}"
        )

    # Add a pseudo-group column using the timepoint as the group
    # This allows us to reuse the existing CMH test framework which compares groups
    group_df["original_group"] = group_df["group"]  # Store original group
    group_df["group"] = group_df["time"]  # Use timepoint as the group for comparison

    logger.info(f"Grouping data by contig, gene_id and position")
    grouped = group_df.groupby(["contig", "gene_id", "position"], dropna=False)
    count = len(grouped)
    logger.info(
        f"Analyzing {count:,} positions for CMH tests for group '{group_to_analyze}' across timepoints {timepoints[0]} and {timepoints[1]} using {cpus} cores"
    )

    # WorkerPool, not multiprocessing.Pool: a worker killed from outside stops the
    # step with an error instead of leaving it waiting for ever (see worker_pool.py).
    with WorkerPool(processes=cpus) as pool:
        worker = partial(
            process_group,
            min_sample_num=min_sample_num,
            group_1_name=timepoints[0],  # First timepoint as first "group"
            group_2_name=timepoints[1],  # Second timepoint as second "group"
            mag_id=mag_id,
            timepoint=None,  # No single timepoint as we're comparing across time
            group_analyzed=str(group_to_analyze),  # the one group looked at
        )
        results = [
            res
            for res in tqdm(
                pool.imap_unordered(worker, grouped),
                total=count,
                desc=f"Running CMH test for group '{group_to_analyze}' across timepoints",
            )
            if res is not None
        ]

    if not results:
        logger.warning(
            f"No results for {mag_id} group '{group_to_analyze}' across timepoints."
        )
        return None

    # Unanswered sites stay in the table (marked "unexplained"); the caller
    # stops the step through combine_results_or_stop.
    return pd.DataFrame(results)


def combine_results_or_stop(all_results: list) -> pd.DataFrame:
    """Join the result tables of one genome and stop if any site has no p-value.

    ``main`` collects one table per timepoint (longitudinal data: two tables;
    single-timepoint and across-time data: one).  The stop is done HERE, once, on
    all of them together, so the error lists the unanswered sites of every
    timepoint -- not only those of the timepoint that happened to run first.

    Parameters:
        all_results: the tables returned by ``run_cmh_tests`` or
            ``run_cmh_tests_across_time`` (at least one).

    Returns:
        pd.DataFrame: all rows, in the order given.  Every row has a p-value.

    Raises:
        UnexplainedEmptyPValueError: if R refused any tested site or answered NaN
            for it.  The message gives the number of such sites and, for the
            first 20, contig, gene, position, timepoint and R's message.

    Example (two timepoints):
        "pre":  position 10 -> p = 0.07 (ok),  position 20 -> R error
        "post": position 10 -> p = 0.07 (ok),  position 30 -> R error
        -> raises "CMH: 2 tested site(s) ..." naming (20, pre) and (30, post).
        With every site answered, the four rows come back as one table.
    """
    combined_results = pd.concat(all_results, ignore_index=True)
    # The timepoint is empty for single-timepoint and across-time tables.
    stop_on_unexplained(
        combined_results, ["contig", "gene_id", "position", "timepoint_analyzed"], "CMH"
    )
    return combined_results


def main() -> None:
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Run Cochran-Mantel-Haenszel test for a MAG across different samples using R's mantelhaen.test via rpy2. Uses raw counts and filters by preprocessed positions.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input_df",
        required=True,
        nargs="+",
        help=(
            "Path(s) to input allele frequency dataframe(s). "
            "Accepts one or more files; if multiple are given they are concatenated. "
            "Files ending in .parquet are read with pd.read_parquet, otherwise as TSV. "
            "For single timepoint data, preprocessed_df from preprocess_two_sample.py can be used for --input_df."
        ),
        type=str,
    )
    parser.add_argument(
        "--groups",
        nargs="+",
        type=str,
        default=None,
        help=(
            "Optional list of group names to keep. When the input cache contains samples "
            "from groups not in the current analysis (e.g. multiple group_combinations sharing "
            "a timepoint cache), restrict to these groups before testing."
        ),
    )
    parser.add_argument(
        "--preprocessed_df",
        help="Path to the filtered dataframe from preprocess_two_sample.py, used to filter positions. Only required for longitudinal or across_time data. For single timepoint data, preprocessed_df can be used for --input_df.",
        type=str,
    )
    parser.add_argument(
        "--min_sample_num",
        type=int,
        default=4,
        help="Minimum number of strata (replicates) required",
    )
    parser.add_argument(
        "--mag_id",
        help="MAG ID to process",
        type=str,
        required=True,
    )
    parser.add_argument(
        "--data_type",
        help="Type of data to analyze: 'longitudinal' (compare groups within each timepoint), 'single' (compare two groups in a single timepoint), or 'across_time' (compare the same group across timepoints)",
        type=str,
        choices=["longitudinal", "single", "across_time"],
        default="longitudinal",
    )
    parser.add_argument(
        "--group",
        help="For 'across_time' data_type only: name of the group to analyze across timepoints",
        type=str,
    )
    parser.add_argument(
        "--permuted_metadata",
        type=str,
        default=None,
        help=(
            "Optional path to a permuted metadata TSV (null/control run).  When "
            "given, group labels are re-derived from this sheet (joined on "
            "sample_id) right after the cache is loaded, before group filtering "
            "and testing.  Omit for a normal run."
        ),
    )
    parser.add_argument(
        "--cpus",
        help="Number of processors to use.",
        default=cpu_count(),
        type=int,
    )
    parser.add_argument(
        "--output_dir",
        help="Path to output directory",
        type=str,
        required=True,
    )
    args = parser.parse_args()

    # Define data types for columns
    dtype_map = {
        "contig": str,
        "gene_id": str,
        "position": int,
        "group": "category",
        "replicate": "category",
        **{nuc: "int32" for nuc in NUCLEOTIDES},
    }
    # Permuted run: read the join key so the loaded rows can be relabeled from
    # the permuted sheet (the usecols-based loaders below would otherwise drop
    # it).  Which key depends on the input: the allele-frequency cache carries
    # sample_id, but the single-timepoint preprocessed between-groups table
    # carries subjectID only -- and on single data one subject is one sample,
    # so subjectID identifies the row just as well.  Probe the header rather
    # than assume: demanding a column the file lacks fails the read outright
    # (seen as "Usecols do not match columns ... ['sample_id']" in a null run
    # on single data, 2026-10-30).
    relabel_key = None
    if args.permuted_metadata:
        for candidate in ("sample_id", "subjectID"):
            if input_has_column(args.input_df, candidate):
                relabel_key = candidate
                break
        if relabel_key is None:
            raise ValueError(
                "--permuted_metadata needs a per-sample join key in the input "
                f"(sample_id or subjectID); {args.input_df} has neither."
            )
        dtype_map[relabel_key] = str

    # Load and possibly filter data
    if args.data_type == "single":
        logger.info(
            "Datatype set to single. Loading input dataframe without any filtering."
        )
        df = load_allele_freq_inputs(
            args.input_df,
            usecols=list(dtype_map.keys()),
            dtype=dtype_map,
        )
        if args.permuted_metadata:
            df = relabel_groups_from_metadata(
                df, args.permuted_metadata, key=relabel_key
            )
            if "sample_id" in df.columns:
                df = df.drop(columns=["sample_id"])
        if args.groups:
            df = df[df["group"].isin(args.groups)].copy()

        tp_results = run_cmh_tests(
            df=df,
            mag_id=args.mag_id,
            cpus=args.cpus,
            min_sample_num=args.min_sample_num,
        )
        all_results = [tp_results] if tp_results is not None else []
    elif args.data_type == "across_time":
        # Comparing same group across timepoints
        if not args.group:
            raise ValueError(
                "--group parameter is required when data_type is 'across_time'"
            )

        # Add time field to dtype map
        dtype_map["time"] = str

        if args.preprocessed_df:
            logger.info(
                "Datatype set to across_time. Loading input dataframe with filtering."
            )
            df = load_and_filter_data(
                args.input_df,
                args.preprocessed_df,
                args.mag_id,
                dtype_map,
                group_to_analyze=args.group,
            )
        else:
            logger.info(
                "Datatype set to across_time. No preprocessed dataframe provided. Using input_df directly."
            )
            df = load_allele_freq_inputs(
                args.input_df,
                usecols=list(dtype_map.keys()),
                dtype=dtype_map,
            )
        if args.permuted_metadata:
            df = relabel_groups_from_metadata(
                df, args.permuted_metadata, key=relabel_key
            )
            if "sample_id" in df.columns:
                df = df.drop(columns=["sample_id"])
        if args.groups:
            df = df[df["group"].isin(args.groups)].copy()

        # Process the group across timepoints
        group_results = run_cmh_tests_across_time(
            df=df,
            mag_id=args.mag_id,
            cpus=args.cpus,
            min_sample_num=args.min_sample_num,
            group_to_analyze=args.group,
        )

        all_results = [group_results] if group_results is not None else []
    else:
        # Longitudinal
        dtype_map["time"] = str
        if args.preprocessed_df:
            logger.info(
                "Datatype set to longitudinal. Loading input dataframe with filtering."
            )
            df = load_and_filter_data(
                args.input_df, args.preprocessed_df, args.mag_id, dtype_map
            )
        else:
            logger.info(
                "Datatype set to longitudinal. No preprocessed dataframe provided. Using input_df directly."
            )
            df = load_allele_freq_inputs(
                args.input_df,
                usecols=list(dtype_map.keys()),
                dtype=dtype_map,
            )
        if args.permuted_metadata:
            df = relabel_groups_from_metadata(
                df, args.permuted_metadata, key=relabel_key
            )
            if "sample_id" in df.columns:
                df = df.drop(columns=["sample_id"])
        if args.groups:
            df = df[df["group"].isin(args.groups)].copy()

        timepoints = df["time"].unique()
        if len(timepoints) != 2:
            raise ValueError(
                f"Expected exactly 2 unique timepoints, but found {len(timepoints)}: {timepoints}"
            )

        # Process each timepoint and collect results
        all_results = []
        for tp in timepoints:
            logger.info(f"Processing timepoint: {tp}")
            df_tp = df[df["time"] == tp].copy()

            # For individual timepoint files
            tp_results = run_cmh_tests(
                df=df_tp,
                mag_id=args.mag_id,
                cpus=args.cpus,
                min_sample_num=args.min_sample_num,
                timepoint=tp,
            )

            if tp_results is not None:
                all_results.append(tp_results)

    # Combine results from all timepoints into a single dataframe
    if all_results:
        # One table for the genome.  The step stops here, before the output
        # folder or file is made, if any tested site was left without a p-value.
        combined_results = combine_results_or_stop(all_results)
        os.makedirs(args.output_dir, exist_ok=True)
        if args.data_type == "across_time":
            combined_out_file = os.path.join(
                args.output_dir, f"{args.mag_id}_cmh_across_time_{args.group}.tsv.gz"
            )
        else:
            combined_out_file = os.path.join(
                args.output_dir, f"{args.mag_id}_cmh.tsv.gz"
            )

        logger.info(f"Saving combined CMH results to {combined_out_file}")
        combined_results.to_csv(
            combined_out_file, sep="\t", index=False, compression="gzip"
        )
        logger.info(f"Saved combined CMH test results to {combined_out_file}")
    else:
        logger.warning(f"No results from any timepoint for {args.mag_id}.")


if __name__ == "__main__":
    main()
