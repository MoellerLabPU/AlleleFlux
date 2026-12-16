import argparse
import logging
import os
import time
import warnings
from functools import partial
from multiprocessing import cpu_count

import numpy as np
import pandas as pd
from scipy import stats
from tqdm import tqdm

import alleleflux.scripts.utilities.supress_warning as supress_warning
from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.utilities import (
    combine_base_statuses,
    drop_untested_sites,
    explain_empty_one_sample,
    load_allele_freq_inputs,
    p_value_or_rule,
    stop_on_unexplained,
)
from alleleflux.scripts.utilities.worker_pool import WorkerPool

NUCLEOTIDES = ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]


logger = logging.getLogger(__name__)


def perform_one_sample_tests(
    func_one_sample, grouped_df, group, cpus, num_tests, output_dir, mag_id
):
    """Run the one-group tests on every site of one genome and write the result table.

    What happens, in order:
      1. every site is tested in parallel (``func_one_sample`` on each site);
      2. the sites that were NOT tested (fewer replicates than the minimum) are
         left out -- they are the rows with no label in any ``status_*`` column;
      3. if a tested site has an empty p-value that the data do not explain, the
         step stops here, before anything is written, and lists those sites;
      4. the table ``{mag_id}_single_sample_{group}.tsv.gz`` is written.

    Parameters
    ----------
    func_one_sample : ``run_one_sample_tests`` with its settings already filled in.
    grouped_df : iterable of ((contig, gene_id, position), that site's rows).
    group : name of the group being tested (part of the column and file names).
    cpus : number of worker processes.
    num_tests : number of sites (only for the progress bar).
    output_dir, mag_id : folder and genome name of the output table.

    Output columns, always in this order: contig, gene_id, position,
    ``group_analyzed`` and ``timepoint_analyzed`` (the group, and an empty timepoint), the p-value
    columns, ``status_tTest_{group}``, ``status_Wilcoxon_{group}``,
    ``num_samples_{group}``, notes.

    Raises
    ------
    UnexplainedEmptyPValueError
        If any tested site has an empty, unexplained p-value (nothing is written).

    Example (minimum 8 replicates)
    ------------------------------
    site 1: 2 replicates                      -> not tested, not in the table
    site 2: 8 replicates, the tests answer    -> one row, labels "ok"
    site 3: 8 replicates, a missing value in
            every base (every test refuses)   -> the step stops and names site 3
    """
    start_time = time.time()

    # WorkerPool, not multiprocessing.Pool: a worker killed from outside stops the
    # step with an error instead of leaving it waiting for ever (see worker_pool.py).
    with WorkerPool(processes=cpus) as pool:
        results_iter = pool.imap_unordered(func_one_sample, grouped_df)
        records = []
        for result in tqdm(
            results_iter, desc="Performing one-sample tests", total=num_tests
        ):
            name_tuple, p_values, statuses, num_samples_dict, notes = result
            contig, gene_id, position = name_tuple
            record = {
                "contig": contig,
                "gene_id": gene_id,
                "position": position,
                # Which group / timepoint the row is about (text, always
                # present; see "group_analyzed and timepoint_analyzed" in the
                # outputs reference).  This test looks at one group over time.
                "group_analyzed": str(group),
                "timepoint_analyzed": "",
                **p_values,
                # One label per test saying where the site's smallest p-value
                # came from ("ok" = the test itself, "flat" = written by rule).
                **statuses,
                **num_samples_dict,
                "notes": notes,
            }
            records.append(record)

    end_time = time.time()
    logger.info(f"Tests performed in {end_time - start_time:.2f} seconds")
    test_results = pd.DataFrame(records)
    # Leave out the sites that were NOT tested (fewer replicates than the
    # minimum).  They are recognised by their empty labels, never by their empty
    # p-values: a tested site whose every test came back empty has no p-value
    # either, and it must stay in the table so that the stop below sees it.
    test_results = drop_untested_sites(test_results)
    # Every remaining site was tested.  If any of its p-values is empty and the
    # data do not explain why, stop here (before writing) and list all such sites.
    stop_on_unexplained(
        test_results, ["contig", "gene_id", "position"], "one-group tests"
    )
    logger.info(
        f"Saving single-sample significance results for MAG {mag_id} to {output_dir}"
    )
    test_results.to_csv(
        os.path.join(output_dir, f"{mag_id}_single_sample_{group}.tsv.gz"),
        index=False,
        sep="\t",
        compression="gzip",
    )


def run_one_sample_tests(args, group, min_sample_num):
    """Test one site, in one group: did each base's frequency change, on average?

    For each of the four bases the group's per-replicate changes are tested against
    zero with a one-sample t-test and a Wilcoxon signed-rank test.

    The p-value rule (see ``p_value_or_rule`` in utilities.py): each test always
    runs and its own p-value is kept, also on rounding dust.  Only when a test
    comes back empty is a p-value written by rule, and for these tests that happens
    in one situation: every replicate's change is zero, so the t statistic is
    0 / 0 and the p-value is set to 1 (label "flat").

    Parameters
    ----------
    args : ((contig, gene_id, position), DataFrame)
        One site: its identifiers and its rows (one per replicate) with the
        columns ``{base}_diff_mean``.
    group : str
        Name of the group being tested (goes into the output column names).
    min_sample_num : int
        Minimum number of replicates; below it the site is not tested.

    Returns
    -------
    (name_tuple, p_values, statuses, num_samples_dict, notes)
        p_values : ``{base}_p_value_tTest_{group}`` and ``..._Wilcoxon_{group}``
            for the four bases; all NaN when the site was not tested.
        statuses : ``status_tTest_{group}`` and ``status_Wilcoxon_{group}``, each
            one word for the site ("ok" or "flat"; see ``combine_base_statuses``).
            The keys are always present; both labels are None when the site was
            not tested.
        num_samples_dict : ``num_samples_{group}``.
        notes : text naming each base and test whose p-value was written by rule.

    Example (8 replicates)
    ----------------------
    base A changes by 0.1, 0.2, ... -> scipy's p-values, statuses "ok"
    every base changes by 0.0       -> all p-values 1.0, statuses "flat"
    """
    name_tuple, df_group = args
    # Initialize p_values with NaN and notes
    p_values = {}
    # Both labels start empty (None = "this site was not tested") and are filled
    # in below once the site is tested.  The keys are created here, for every
    # site, so the result table has the same columns in the same place whichever
    # site the worker pool happens to hand back first.
    statuses = {
        f"status_tTest_{group}": None,
        f"status_Wilcoxon_{group}": None,
    }
    notes = ""
    num_samples_dict = {}

    num_samples = df_group.shape[0]
    # Set the number of samples
    num_samples_dict[f"num_samples_{group}"] = num_samples

    # Initialize p-values for all nucleotides for this group to NaN
    for nucleotide in NUCLEOTIDES:
        p_values[f"{nucleotide}_p_value_tTest_{group}"] = np.nan
        p_values[f"{nucleotide}_p_value_Wilcoxon_{group}"] = np.nan

    # Only perform the tests if the group has at least min_sample_num data points
    if num_samples >= min_sample_num:
        # Per-base labels, combined into one label per test once all four are done.
        ttest_labels = []
        wilcoxon_labels = []
        for nucleotide in NUCLEOTIDES:
            nuc_col = f"{nucleotide}_diff_mean"
            data = df_group[nuc_col]

            # One-sample t-test against zero.  scipy returns NaN only when every
            # value is zero (0 / 0); the rule then writes 1.  A ValueError (e.g.
            # a missing value, nan_policy="raise") is not explained by the data
            # and ends in the stop.
            p_ttest, label_ttest, note_ttest = p_value_or_rule(
                lambda: stats.ttest_1samp(
                    data,
                    0.0,
                    alternative="two-sided",
                    nan_policy="raise",
                ).pvalue,
                lambda: explain_empty_one_sample(data),
                (ValueError,),
            )
            p_values[f"{nucleotide}_p_value_tTest_{group}"] = p_ttest
            ttest_labels.append(label_ttest)
            if note_ttest:
                notes += f"{nucleotide} in {group} (t-test): {note_ttest}"

            # Wilcoxon signed-rank test.  On all-zero data scipy either returns 1
            # (recent versions) or raises ValueError (older ones); both end as 1.
            p_wilcoxon, label_wilcoxon, note_wilcoxon = p_value_or_rule(
                lambda: stats.wilcoxon(
                    data, alternative="two-sided", nan_policy="raise"
                ).pvalue,
                lambda: explain_empty_one_sample(data),
                (ValueError,),
            )
            p_values[f"{nucleotide}_p_value_Wilcoxon_{group}"] = p_wilcoxon
            wilcoxon_labels.append(label_wilcoxon)
            if note_wilcoxon:
                notes += f"{nucleotide} in {group} (Wilcoxon): {note_wilcoxon}"

        statuses[f"status_tTest_{group}"] = combine_base_statuses(ttest_labels)
        statuses[f"status_Wilcoxon_{group}"] = combine_base_statuses(wilcoxon_labels)

    return (name_tuple, p_values, statuses, num_samples_dict, notes)


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Run the single-sample tests (one-sample t-test and Wilcoxon signed-rank) "
        "for a MAG, within each group.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--df_fPath",
        required=True,
        help="Path to mean changes dataframe",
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
        "--group",
        help="Group to perform tests on,",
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

    args = parser.parse_args()

    # `group` labels can be purely numeric (e.g. "40", "20"); a bare read_csv would
    # sniff them as int64 and the `== args.group` (str) filter below would match zero
    # rows. load_allele_freq_inputs applies the dtype for both the preprocessed TSV
    # (preprocess_within_groups=True) and the raw parquet (=False), so `group` stays a
    # string and the loader transparently handles either input format.
    input_df = load_allele_freq_inputs(
        args.df_fPath, dtype={"gene_id": str, "group": str}
    )

    # Filter the dataframe to only include positions from the specified group.
    input_df = input_df[input_df["group"] == args.group]
    logger.info(
        f"Data filtered for group '{args.group}', resulting in {input_df.shape[0]:,} rows."
    )

    os.makedirs(args.output_dir, exist_ok=True)

    # Check if dataframe is empty after preprocessing.
    if input_df.empty:
        raise ValueError(f"{input_df} is empty.")

    # Group the data
    logger.info("Grouping data by contig, gene_id and position")
    grouped_df = input_df.groupby(["contig", "gene_id", "position"], dropna=False)

    num_tests = len(grouped_df)

    logger.info(
        f"Performing tests for {num_tests:,} positions using {args.cpus} cores."
    )
    func_one_sample = partial(
        run_one_sample_tests,
        group=args.group,
        min_sample_num=args.min_sample_num,
    )

    perform_one_sample_tests(
        func_one_sample,
        grouped_df,
        args.group,
        args.cpus,
        num_tests,
        args.output_dir,
        args.mag_id,
    )


if __name__ == "__main__":
    main()
