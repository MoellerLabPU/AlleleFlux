import argparse
import gc
import logging
import os
import sys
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


from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.utilities import (
    combine_base_statuses,
    drop_untested_sites,
    explain_empty_two_sample,
    p_value_or_rule,
    stop_on_unexplained,
)
from alleleflux.scripts.utilities.worker_pool import WorkerPool

logger = logging.getLogger(__name__)

NUCLEOTIDES = ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]


def perform_unpaired_tests(
    func_unpaired, grouped_df, group_1, group_2, cpus, num_tests, output_dir, mag_id
):
    """Run the unpaired tests on every site of one genome and write the result table.

    What happens, in order:
      1. every site is tested in parallel (``func_unpaired`` on each site);
      2. the sites that were NOT tested (a group has fewer samples than the
         minimum) are left out -- they are the rows with no label in any
         ``status_*`` column;
      3. if a tested site has an empty p-value that the data do not explain, the
         step stops here, before anything is written, and lists those sites;
      4. the table ``{mag_id}_two_sample_unpaired.tsv.gz`` is written.

    Parameters
    ----------
    func_unpaired : ``run_unpaired_tests`` with its settings already filled in.
    grouped_df : iterable of ((contig, gene_id, position), that site's rows).
    group_1, group_2 : the two group names (they name the sample-count columns).
    cpus : number of worker processes.
    num_tests : number of sites (only for the progress bar).
    output_dir, mag_id : folder and genome name of the output table.

    Output columns, always in this order: contig, gene_id, position,
    ``group_analyzed`` and ``timepoint_analyzed`` (both empty for a between-group test), the p-value
    columns, the ``status_*`` label columns, ``num_samples_{group_1}``,
    ``num_samples_{group_2}``, notes.

    Raises
    ------
    UnexplainedEmptyPValueError
        If any tested site has an empty, unexplained p-value (nothing is written).

    Example (minimum 4 samples per group)
    -------------------------------------
    site 1: 2 samples in one group            -> not tested, not in the table
    site 2: 4 and 4 samples, the tests answer -> one row, labels "ok"
    site 3: 4 and 4 samples, a missing value
            in every base (every test refuses) -> the step stops and names site 3
    """
    start_time = time.time()

    # WorkerPool, not multiprocessing.Pool: a worker killed from outside stops the
    # step with an error instead of leaving it waiting for ever (see worker_pool.py).
    with WorkerPool(processes=cpus) as pool:
        results_iter = pool.imap_unordered(func_unpaired, grouped_df)
        records = []
        for result in tqdm(
            results_iter, desc="Performing significance tests", total=num_tests
        ):
            (
                name_tuple,
                p_values,
                statuses,
                num_samples_group1,
                num_samples_group2,
                notes,
            ) = result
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
                f"num_samples_{group_1}": num_samples_group1,
                f"num_samples_{group_2}": num_samples_group2,
                "notes": notes,
            }
            records.append(record)

    end_time = time.time()
    logger.info(
        f"2 sample unpaired tests performed in {end_time - start_time:.2f} seconds"
    )
    test_results = pd.DataFrame(records)
    # Leave out the sites that were NOT tested (a group has fewer samples than
    # the minimum).  They are recognised by their empty labels, never by their
    # empty p-values: a tested site whose every test came back empty has no
    # p-value either, and it must stay so that the stop below sees it.
    test_results = drop_untested_sites(test_results)
    # Every remaining site was tested.  If any of its p-values is empty and the
    # data do not explain why, stop here (before writing) and list all such sites.
    stop_on_unexplained(
        test_results, ["contig", "gene_id", "position"], "unpaired tests"
    )

    logger.info(
        f"Saving 2 sample unpaired significance results for MAG {mag_id} to {output_dir}"
    )
    test_results.to_csv(
        os.path.join(output_dir, f"{mag_id}_two_sample_unpaired.tsv.gz"),
        index=False,
        sep="\t",
        compression="gzip",
    )


def _unpaired_test_pair(values_1, values_2):
    """Run Welch's t-test and the Mann-Whitney U test on one base's two groups.

    Both tests always run; a p-value is written by rule only when a test comes
    back empty (see ``p_value_or_rule`` in utilities.py).  Welch's t-test returns
    NaN only when both groups are constant and equal, e.g. 5,5,5,5 against 5,5,5,5
    (0 / 0): the rule then writes 1.  Mann-Whitney answers on every input.

    Returns ((p_ttest, label_ttest, note_ttest), (p_mw, label_mw, note_mw)).

    Example (4 samples per group)
    -----------------------------
    0.1 0.3 0.2 0.5 against 0.0 0.1 0.4 0.2 -> both tests answer, labels "ok"
    0.5 0.5 0.5 0.5 against 0.5 0.5 0.5 0.5 -> the t-test returns nothing and the
        rule writes 1: (1.0, "flat", note); Mann-Whitney's own 1.0: (1.0, "ok", "")
    """
    ttest = p_value_or_rule(
        lambda: stats.ttest_ind(
            values_1,
            values_2,
            equal_var=False,
            nan_policy="raise",
            alternative="two-sided",
        ).pvalue,
        lambda: explain_empty_two_sample(values_1, values_2),
        (ValueError,),
    )
    mann_whitney = p_value_or_rule(
        lambda: stats.mannwhitneyu(
            values_1,
            values_2,
            alternative="two-sided",
            nan_policy="raise",  # No NaN values should be present; if one is, scipy raises
        ).pvalue,
        lambda: explain_empty_two_sample(values_1, values_2),
        (ValueError,),
    )
    return ttest, mann_whitney


def run_unpaired_tests(
    args, group_1_name, group_2_name, min_sample_num, data_type="longitudinal"
):
    """Test one site: do the two groups differ, treating their samples as unrelated?

    For each of the four bases Welch's t-test and the Mann-Whitney U test compare
    the two groups; for longitudinal data the same two tests are also run on the
    absolute values (does the SIZE of the change differ, whatever its direction).

    The p-value rule: every test always runs and its own p-value is kept, also
    when the values are only rounding dust.  A p-value is written by rule only
    when a test comes back empty, which for Welch's t-test happens when both
    groups are constant and equal (p = 1, label "flat").

    Parameters
    ----------
    args : ((contig, gene_id, position), DataFrame)
        One site's rows with a ``group`` column and the value columns
        (``{base}_diff_mean`` for longitudinal data, ``{base}`` for single).
    group_1_name, group_2_name : str
    min_sample_num : int
        Minimum number of samples in EACH group; below it the site is not tested.
    data_type : "longitudinal" or "single"

    Returns
    -------
    (name_tuple, p_values, statuses, num_samples_group1, num_samples_group2, notes)
        p_values : ``{base}_p_value_tTest`` / ``_MannWhitney`` (and ``_abs``
            variants for longitudinal data); all NaN when the site was not tested.
        statuses : ``status_tTest``, ``status_MannWhitney`` (and ``_abs``
            variants), one word per test for the site.  The keys are always
            present; every label is None when the site was not tested.
        notes : text naming each base and test whose p-value was written by rule.

    Example (4 samples per group, base A)
    -------------------------------------
    0.1 0.3 0.2 0.5 against 0.0 0.1 0.4 0.2 -> scipy's p-values, "ok"
    0.5 0.5 0.5 0.5 against 0.5 0.5 0.5 0.5 -> t-test p = 1.0 "flat";
                                               Mann-Whitney's own 1.0, "ok"
    0 0 0 0 against 1 1 1 1                 -> scipy's own p = 0.0, "ok"
    """
    name_tuple, df_group = args
    # Separate the data into two groups
    group1 = df_group[df_group["group"] == group_1_name]
    group2 = df_group[df_group["group"] == group_2_name]

    # Initialize p_values with NaN
    p_values = {}
    notes = ""
    for nucleotide in NUCLEOTIDES:
        p_values[f"{nucleotide}_p_value_tTest"] = np.nan
        p_values[f"{nucleotide}_p_value_MannWhitney"] = np.nan
        if data_type == "longitudinal":
            p_values[f"{nucleotide}_p_value_tTest_abs"] = np.nan
            p_values[f"{nucleotide}_p_value_MannWhitney_abs"] = np.nan

    # Every test's label starts empty (None = "this site was not tested") and is
    # filled in below once the site is tested.  The keys are created here, for
    # every site, so the result table has the same columns in the same place
    # whichever site the worker pool happens to hand back first.
    test_names = ["tTest", "MannWhitney"]
    if data_type == "longitudinal":
        test_names += ["tTest_abs", "MannWhitney_abs"]
    statuses = {f"status_{test_name}": None for test_name in test_names}

    # Counts of samples in each group
    num_samples_group1 = group1.shape[0]
    num_samples_group2 = group2.shape[0]

    # Only perform the t-test if both groups have at least min_sample_num data points
    if num_samples_group1 >= min_sample_num and num_samples_group2 >= min_sample_num:
        # Per-base labels for each test, combined into one label per test below.
        labels = {
            "tTest": [],
            "MannWhitney": [],
            "tTest_abs": [],
            "MannWhitney_abs": [],
        }
        for nucleotide in NUCLEOTIDES:
            # Select appropriate column based on data type
            if data_type == "longitudinal":
                nuc_col = f"{nucleotide}_diff_mean"
            else:  # single data type
                nuc_col = nucleotide

            # --- Tests on raw values ---
            (p_t, label_t, note_t), (p_m, label_m, note_m) = _unpaired_test_pair(
                group1[nuc_col], group2[nuc_col]
            )
            p_values[f"{nucleotide}_p_value_tTest"] = p_t
            p_values[f"{nucleotide}_p_value_MannWhitney"] = p_m
            labels["tTest"].append(label_t)
            labels["MannWhitney"].append(label_m)
            if note_t:
                notes += f"{nucleotide} (t-test): {note_t}"
            if note_m:
                notes += f"{nucleotide} (Mann-Whitney): {note_m}"

            # --- Tests on absolute values (only for longitudinal data) ---
            if data_type == "longitudinal":
                (p_t, label_t, note_t), (p_m, label_m, note_m) = _unpaired_test_pair(
                    np.abs(group1[nuc_col]), np.abs(group2[nuc_col])
                )
                p_values[f"{nucleotide}_p_value_tTest_abs"] = p_t
                p_values[f"{nucleotide}_p_value_MannWhitney_abs"] = p_m
                labels["tTest_abs"].append(label_t)
                labels["MannWhitney_abs"].append(label_m)
                if note_t:
                    notes += f"{nucleotide} (t-test, abs): {note_t}"
                if note_m:
                    notes += f"{nucleotide} (Mann-Whitney, abs): {note_m}"
            # If single, abs test p-values are not included as columns.

        # One label per test that was run (the abs tests only for longitudinal data).
        for test_name, base_labels in labels.items():
            if base_labels:
                statuses[f"status_{test_name}"] = combine_base_statuses(base_labels)

    return (
        name_tuple,
        p_values,
        statuses,
        num_samples_group1,
        num_samples_group2,
        notes,
    )


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Run two sample unpaired test for a MAG across different samples.",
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
            f"Expected exactly 2 groups for 2-sample tests, but found {len(groups)} groups: {groups}. Exiting...."
        )

    group_1, group_2 = groups

    # Group the data
    logger.info("Grouping data by contig, gene_id and position")
    grouped_df = input_df.groupby(["contig", "gene_id", "position"], dropna=False)

    num_tests = len(grouped_df)

    logger.info(
        f"Performing {num_tests:,} unpaired tests between {group_1} and {group_2} using {args.cpus} cores."
    )
    os.makedirs(args.output_dir, exist_ok=True)

    func_unpaired = partial(
        run_unpaired_tests,
        group_1_name=group_1,
        group_2_name=group_2,
        min_sample_num=args.min_sample_num,
        data_type=args.data_type,
    )
    perform_unpaired_tests(
        func_unpaired,
        grouped_df,
        group_1,
        group_2,
        args.cpus,
        num_tests,
        args.output_dir,
        args.mag_id,
    )


if __name__ == "__main__":
    main()
