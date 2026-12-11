import argparse
import gc
import logging
import os
import time
from functools import partial
from multiprocessing import cpu_count

import numpy as np
import pandas as pd
from scipy import stats

try:
    from tqdm import tqdm  # type: ignore
except ImportError:  # pragma: no cover

    def tqdm(iterable=None, **kwargs):  # minimal fallback
        return iterable if iterable is not None else []


import alleleflux.scripts.utilities.supress_warning as supress_warning
from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.utilities import (
    combine_base_statuses,
    drop_untested_sites,
    explain_empty_one_sample,
    p_value_or_rule,
    stop_on_unexplained,
)
from alleleflux.scripts.utilities.worker_pool import WorkerPool

NUCLEOTIDES = ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]


logger = logging.getLogger(__name__)


def perform_paired_tests(func_paired, grouped_df, cpus, num_tests, output_dir, mag_id):
    """Run the paired tests on every site of one genome and write the result table.

    What happens, in order:
      1. every site is tested in parallel (``func_paired`` on each site);
      2. the sites that were NOT tested (fewer pairs than the minimum) are left
         out -- they are the rows with no label in any ``status_*`` column;
      3. if a tested site has an empty p-value that the data do not explain, the
         step stops here, before anything is written, and lists those sites;
      4. the table ``{mag_id}_two_sample_paired.tsv.gz`` is written.

    Parameters
    ----------
    func_paired : ``run_paired_tests`` with its settings already filled in.
    grouped_df : iterable of ((contig, gene_id, position), that site's rows).
    cpus : number of worker processes.
    num_tests : number of sites (only for the progress bar).
    output_dir, mag_id : folder and genome name of the output table.

    Output columns, always in this order: contig, gene_id, position,
    ``group_analyzed`` and ``timepoint_analyzed`` (both empty for a between-group test), the p-value
    columns, the ``status_*`` label columns, num_pairs, notes.

    Raises
    ------
    UnexplainedEmptyPValueError
        If any tested site has an empty, unexplained p-value (nothing is written).

    Example (minimum 4 pairs)
    -------------------------
    site 1: 2 pairs                           -> not tested, not in the table
    site 2: 4 pairs, the tests answer         -> one row, labels "ok"
    site 3: 4 pairs, a missing value in every
            base (every test refuses)         -> the step stops and names site 3
    """
    start_time = time.time()

    # WorkerPool, not multiprocessing.Pool: a worker killed from outside stops the
    # step with an error instead of leaving it waiting for ever (see worker_pool.py).
    with WorkerPool(processes=cpus) as pool:
        results_iter = pool.imap_unordered(func_paired, grouped_df)
        records = []
        for result in tqdm(
            results_iter, desc="Performing paired significance tests", total=num_tests
        ):
            name_tuple, p_values, statuses, num_pairs, notes = result
            contig, gene_id, position = name_tuple
            record = {
                "contig": contig,
                "gene_id": gene_id,
                "position": position,
                # Which group / timepoint the row is about (text, always
                # present; see "group_analyzed and timepoint_analyzed" in the
                # outputs reference).  A between-group test: both stay empty.
                "group_analyzed": "",
                "timepoint_analyzed": "",
                **p_values,
                # One label per test saying where the site's smallest p-value
                # came from ("ok" = the test itself, "flat" = written by rule).
                **statuses,
                "num_pairs": num_pairs,
                "notes": notes,
            }
            records.append(record)

    end_time = time.time()
    logger.info(f"Paired tests performed in {end_time - start_time:.2f} seconds")
    test_results = pd.DataFrame(records)
    # Leave out the sites that were NOT tested (fewer pairs than the minimum).
    # They are recognised by their empty labels, never by their empty p-values:
    # a tested site whose every test came back empty has no p-value either, and
    # it must stay in the table so that the stop below sees it.
    test_results = drop_untested_sites(test_results)
    # Every remaining site was tested.  If any of its p-values is empty and the
    # data do not explain why, stop here (before writing) and list all such sites.
    stop_on_unexplained(test_results, ["contig", "gene_id", "position"], "paired tests")

    logger.info(
        f"Saving 2 sample paired significance results for MAG {mag_id} to {output_dir}"
    )
    test_results.to_csv(
        os.path.join(output_dir, f"{mag_id}_two_sample_paired.tsv.gz"),
        index=False,
        sep="\t",
        compression="gzip",
    )


def _paired_test_pair(values_1, values_2):
    """Run the paired t-test and the Wilcoxon test on one base's pairs.

    Both tests always run; a p-value is written by rule only when a test comes
    back empty (see ``p_value_or_rule`` in utilities.py).  The data that explain
    an empty result are the pair differences: all zero -> "flat" (p = 1).

    Returns ((p_ttest, label_ttest, note_ttest), (p_wilcoxon, label_wilcoxon, note_wilcoxon)).

    Example (4 pairs)
    -----------------
    0.1 0.3 0.2 0.5 against 0.0 0.1 0.4 0.2 -> both tests answer:
        ((0.42.., "ok", ""), (0.625, "ok", ""))
    0.1 0.3 0.2 0.5 against the same values -> every difference is 0, the t-test
        returns nothing and the rule writes 1: ((1.0, "flat", note), ...)
    """
    differences = np.asarray(values_1, dtype=float) - np.asarray(values_2, dtype=float)

    ttest = p_value_or_rule(
        # scipy returns NaN only when every pair difference is exactly zero (0 / 0).
        lambda: stats.ttest_rel(
            values_1,
            values_2,
            nan_policy="raise",
            alternative="two-sided",
        ).pvalue,
        lambda: explain_empty_one_sample(differences),
        (ValueError,),
    )
    wilcoxon = p_value_or_rule(
        # On all-zero differences scipy returns 1 (recent versions) or raises
        # ValueError (older ones); both end as p = 1.
        lambda: stats.wilcoxon(
            values_1,
            values_2,
            alternative="two-sided",
            nan_policy="raise",
        ).pvalue,
        lambda: explain_empty_one_sample(differences),
        (ValueError,),
    )
    return ttest, wilcoxon


def run_paired_tests(
    args, group_1_name, group_2_name, min_sample_num, data_type="longitudinal"
):
    """Test one site: do the two groups differ, replicate by replicate?

    Replicates present in BOTH groups form the pairs.  For each of the four bases
    a paired t-test and a Wilcoxon signed-rank test compare the two groups; for
    longitudinal data the same two tests are also run on the absolute values
    (does the SIZE of the change differ, whatever its direction).

    The p-value rule: every test always runs and its own p-value is kept, also
    when the pair differences are only rounding dust.  A p-value is written by
    rule only when a test comes back empty, which for these tests happens when
    every pair difference is exactly zero (p = 1, label "flat").

    Parameters
    ----------
    args : ((contig, gene_id, position), DataFrame)
        One site's rows with columns ``group``, ``replicate``, ``contig``,
        ``position`` and the value columns (``{base}_diff_mean`` for longitudinal
        data, ``{base}`` for single-timepoint data).
    group_1_name, group_2_name : str
    min_sample_num : int
        Minimum number of pairs; below it the site is not tested.
    data_type : "longitudinal" or "single"

    Returns
    -------
    (name_tuple, p_values, statuses, num_pairs, notes)
        p_values : ``{base}_p_value_tTest`` / ``_Wilcoxon`` (and ``_abs`` variants
            for longitudinal data); all NaN when the site was not tested.
        statuses : ``status_tTest``, ``status_Wilcoxon`` (and ``_abs`` variants),
            one word per test for the site.  The keys are always present; every
            label is None when the site was not tested.
        num_pairs : number of replicates present in both groups.
        notes : text naming each base and test whose p-value was written by rule.

    Example (4 pairs, base A)
    -------------------------
    group1 0.1 0.3 0.2 0.5, group2 0.0 0.1 0.4 0.2 -> scipy's p-values, "ok"
    group1 == group2 in every pair                  -> p = 1.0, "flat"
    group1 == group2 + 1.0 in every pair            -> scipy's own p = 0.0, "ok"
    """
    name_tuple, df_group = args
    # Separate the data into two groups
    group1 = df_group[df_group["group"] == group_1_name]
    group2 = df_group[df_group["group"] == group_2_name]

    # Merge the two groups on 'replicate', 'contig', and 'position'
    merged_data = pd.merge(
        group1,
        group2,
        on=["replicate", "contig", "position"],
        suffixes=("_group1", "_group2"),
        how="inner",
    )

    # Initialize p_values with NaN
    p_values = {}
    notes = ""
    for nucleotide in NUCLEOTIDES:
        p_values[f"{nucleotide}_p_value_tTest"] = np.nan
        p_values[f"{nucleotide}_p_value_Wilcoxon"] = np.nan
        if data_type == "longitudinal":
            p_values[f"{nucleotide}_p_value_tTest_abs"] = np.nan
            p_values[f"{nucleotide}_p_value_Wilcoxon_abs"] = np.nan

    # Every test's label starts empty (None = "this site was not tested") and is
    # filled in below once the site is tested.  The keys are created here, for
    # every site, so the result table has the same columns in the same place
    # whichever site the worker pool happens to hand back first.
    test_names = ["tTest", "Wilcoxon"]
    if data_type == "longitudinal":
        test_names += ["tTest_abs", "Wilcoxon_abs"]
    statuses = {f"status_{test_name}": None for test_name in test_names}

    # Number of pairs
    num_pairs = merged_data.shape[0]

    # Only perform the tests if there are at least min_sample_num pairs
    if num_pairs >= min_sample_num:
        # Per-base labels for each test, combined into one label per test below.
        labels = {"tTest": [], "Wilcoxon": [], "tTest_abs": [], "Wilcoxon_abs": []}
        for nucleotide in NUCLEOTIDES:
            # Use either diff_mean columns (longitudinal) or direct values (single)
            if data_type == "longitudinal":
                data1 = merged_data[f"{nucleotide}_diff_mean_group1"]
                data2 = merged_data[f"{nucleotide}_diff_mean_group2"]
            else:  # Single data
                data1 = merged_data[f"{nucleotide}_group1"]
                data2 = merged_data[f"{nucleotide}_group2"]

            # --- Test 1: Paired tests on raw values ---
            (p_t, label_t, note_t), (p_w, label_w, note_w) = _paired_test_pair(
                data1, data2
            )
            p_values[f"{nucleotide}_p_value_tTest"] = p_t
            p_values[f"{nucleotide}_p_value_Wilcoxon"] = p_w
            labels["tTest"].append(label_t)
            labels["Wilcoxon"].append(label_w)
            if note_t:
                notes += f"{nucleotide} (t-test): {note_t}"
            if note_w:
                notes += f"{nucleotide} (Wilcoxon): {note_w}"

            # --- Test 2: Paired tests on absolute values (only for longitudinal) ---
            if data_type == "longitudinal":
                # This tests if the *magnitude* of the values differs between groups.
                (p_t, label_t, note_t), (p_w, label_w, note_w) = _paired_test_pair(
                    np.abs(data1), np.abs(data2)
                )
                p_values[f"{nucleotide}_p_value_tTest_abs"] = p_t
                p_values[f"{nucleotide}_p_value_Wilcoxon_abs"] = p_w
                labels["tTest_abs"].append(label_t)
                labels["Wilcoxon_abs"].append(label_w)
                if note_t:
                    notes += f"{nucleotide} (t-test, abs): {note_t}"
                if note_w:
                    notes += f"{nucleotide} (Wilcoxon, abs): {note_w}"
            # If data_type == 'single' absolute value tests are not added at all.

        # One label per test that was run (the abs tests only for longitudinal data).
        for test_name, base_labels in labels.items():
            if base_labels:
                statuses[f"status_{test_name}"] = combine_base_statuses(base_labels)

    return (name_tuple, p_values, statuses, num_pairs, notes)


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Run two sample paired test for a MAG across different samples.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input_df",
        required=True,
        help="Path to mean changes dataframe or allele frequency dataframe",
        type=str,
    )
    parser.add_argument(
        "--min_sample_num",
        type=int,
        default=4,
        help="Minimum number of replicates per group required",
    )

    parser.add_argument(
        "--mag_id",
        help="MAG ID to process",
        type=str,
        required=True,
    )

    parser.add_argument(
        "--cpus",
        help=f"Number of processors to use.",
        default=cpu_count(),
        type=int,
    )

    parser.add_argument(
        "--output_dir",
        help="Path to output directory",
        type=str,
        required=True,
    )

    parser.add_argument(
        "--data_type",
        help="Type of data to analyze: longitudinal or single",
        type=str,
        choices=["longitudinal", "single"],
        default="longitudinal",
    )

    args = parser.parse_args()

    input_file = args.input_df
    logger.info(f"Loading data from {input_file}")

    # Load the input data
    logger.info("Reading input dataframe..")
    input_df = pd.read_csv(input_file, sep="\t", dtype={"gene_id": str})

    # Get unique groups
    groups = input_df["group"].unique()
    if len(groups) != 2:
        raise ValueError(
            f"Expected exactly 2 groups for 2-sample tests tests, but found {len(groups)} groups: {groups}. Exiting...."
        )

    group_1, group_2 = groups

    # Group the data
    logger.info("Grouping data by contig, gene_id and position")
    grouped_df = input_df.groupby(["contig", "gene_id", "position"], dropna=False)

    num_tests = len(grouped_df)
    os.makedirs(args.output_dir, exist_ok=True)

    logger.info(
        f"Performing {num_tests:,} paired tests (paired by replicate) between {group_1} and {group_2} using {args.cpus} cores."
    )
    func_paired = partial(
        run_paired_tests,
        group_1_name=group_1,
        group_2_name=group_2,
        min_sample_num=args.min_sample_num,
        data_type=args.data_type,
    )
    perform_paired_tests(
        func_paired, grouped_df, args.cpus, num_tests, args.output_dir, args.mag_id
    )


if __name__ == "__main__":
    main()
