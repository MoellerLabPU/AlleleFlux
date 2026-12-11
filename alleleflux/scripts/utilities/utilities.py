#!/usr/bin/env python
import logging
import os
from collections import defaultdict
from functools import reduce
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from Bio import SeqIO

# Set up logger for this module
logger = logging.getLogger(__name__)


def calculate_mag_sizes(fasta_file, mag_mapping_file):
    """
    Calculate the sizes of Metagenome-Assembled Genomes (MAGs) from a FASTA file.

    This function parses a given FASTA file and calculates the total size of each MAG
    by summing the lengths of its contigs. The MAG ID is determined either from a mapping file
    or by extracting from the contig ID (default: splits by '.fa').

    Parameters:
        fasta_file (str): Path to the input FASTA file containing contig sequences.
        mag_mapping_file (str): Path to a file mapping contigs to MAG IDs.

    Returns:
        dict: A dictionary where keys are MAG IDs and values are the total sizes of the MAGs.
    """
    logger.info("Parsing FASTA file to calculate MAG size.")

    # Load MAG mapping if provided
    mag_mapping = load_mag_mapping(mag_mapping_file)

    mag_sizes = defaultdict(int)
    for record in SeqIO.parse(fasta_file, "fasta"):
        contig_id = record.id
        # Extract MAG ID from contig ID using mapping or default method
        mag_id = extract_mag_id(contig_id, mag_mapping)
        # Accumulate the length of the contig to the MAG's total size
        mag_sizes[mag_id] += len(record.seq)

    logger.info(f"Calculated sizes for {len(mag_sizes)} MAGs")
    return mag_sizes


def build_contig_length_index(fasta_file, mag_mapping_file):
    """
    Build an index of contig lengths limited to contigs present in the mapping file.

    Prefers the samtools ``.fai`` index beside the FASTA (``{fasta_file}.fai``)
    when it exists: its second column is the sequence length, so the whole index
    parses in milliseconds, versus a full Biopython parse of a multi-hundred-MB
    reference.  ``profile_mags.py`` creates the ``.fai`` during profiling, so
    pipeline runs always have it; the FASTA parse remains as the fallback.  Both
    paths return identical contents because the index is generated from the FASTA.

    Parameters
    ----------
    fasta_file : str
        Path to FASTA with contig sequences.
    mag_mapping_file : str
        Tab-separated mapping file with columns: mag_id, contig_id.

    Returns
    -------
    dict
        contig_id -> length (only for contigs referenced in mapping file)
    """
    logger.info("Building contig length index...")
    mag_mapping_df = pd.read_csv(mag_mapping_file, sep="\t")
    required_columns = {"mag_id", "contig_id"}
    missing = required_columns - set(mag_mapping_df.columns)
    if missing:
        raise ValueError(
            f"Missing columns in MAG mapping file: {missing}. Required: {required_columns}"
        )

    contig_whitelist = set(mag_mapping_df["contig_id"].tolist())

    fai_file = f"{fasta_file}.fai"
    if os.path.exists(fai_file):
        # Fast path: .fai columns are name, length, offset, linebases, linewidth;
        # only the first two are needed.  Names read as str so a numeric-looking
        # contig id cannot become int64 and miss the whitelist.
        fai_df = pd.read_csv(
            fai_file,
            sep="\t",
            header=None,
            usecols=[0, 1],
            names=["contig", "length"],
            dtype={"contig": str, "length": "int64"},
        )
        # Filter while walking the index: keep only mapped contigs.
        contig_lengths = {
            contig: int(length)
            for contig, length in zip(fai_df["contig"], fai_df["length"])
            if contig in contig_whitelist
        }
    else:
        logger.warning(
            f"No .fai index beside {fasta_file}; parsing the FASTA instead "
            "(run `samtools faidx` once to speed this up)"
        )
        contig_lengths = {}
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id in contig_whitelist:
                contig_lengths[record.id] = len(record.seq)

    logger.info(
        f"Indexed {len(contig_lengths):,} contigs with lengths for coverage weighting."
    )
    return contig_lengths


def load_mag_mapping(mapping_file):
    """
    Load a MAG-to-contig mapping file.

    Parameters:
        mapping_file (str): Path to the mapping file (tab-separated values with columns: mag_id, contig_id).

    Returns:
        dict: A dictionary where keys are contig names and values are MAG IDs.

    Raises:
        ValueError: If the mapping file is not provided, missing required columns, or cannot be read.
    """
    if not mapping_file:
        raise ValueError(
            "MAG mapping file is required. Please provide a valid path to a MAG-to-contig mapping file."
        )

    logger.info(f"Loading MAG-to-contig mapping from: {mapping_file}")
    df = pd.read_csv(mapping_file, sep="\t")

    required_columns = {"mag_id", "contig_id"}
    missing_columns = required_columns - set(df.columns)
    if missing_columns:
        raise ValueError(
            f"Missing columns in MAG mapping file: {missing_columns}. "
            f"Required columns are: {required_columns}"
        )

    # Create a dictionary mapping contig names to MAG IDs
    mapping = dict(zip(df["contig_id"], df["mag_id"]))
    logger.info(f"Loaded mapping for {len(mapping):,} contigs")
    return mapping


def extract_mag_id(contig_id, mag_mapping):
    """
    Extract MAG ID from a contig ID using the provided mapping.

    Parameters:
        contig_id (str): The contig ID from which to extract the MAG ID.
        mag_mapping (dict): Dictionary mapping contig IDs to MAG IDs.

    Returns:
        str: The mapped MAG ID.

    Raises:
        KeyError: If the contig ID is not found in the mapping.
        TypeError: If mag_mapping is None.
    """
    if mag_mapping is None:
        raise TypeError(
            "mag_mapping cannot be None. Check if the mapping was properly initialized."
        )

    if contig_id not in mag_mapping:
        raise KeyError(
            f"Contig ID '{contig_id}' not found in the MAG mapping. Please ensure your mapping file contains all contigs."
        )

    return mag_mapping[contig_id]


def load_mag_metadata_file(
    mag_metadata_file,
    mag_id,
    breath_threshold,
    coverage_threshold,
    data_type="longitudinal",
):
    """
    Load MAG metadata from a file and process it.

    Parameters:
        mag_metadata_file (str): Path to the MAG metadata file (tab-separated values).
        mag_id (str): The MAG identifier to be associated with each sample.
        breath_threshold (float): The breadth threshold value to be associated with each sample.
        coverage_threshold (float): The coverage threshold value to be associated with each sample.
        data_type (str): Type of data analysis, either "single" or "longitudinal". Default is "longitudinal".

    Returns:
        tuple: A tuple containing:
            - metadata_dict (dict): A dictionary where keys are sample IDs and values are dictionaries
              with keys 'group', 'subjectID', 'replicate', and optionally 'time' (for longitudinal data).
            - sample_files_with_mag_id (list): A list of tuples, each containing
              (sample_id, file_path, mag_id, breath_threshold, coverage_threshold).

    Raises:
        ValueError: If the MAG metadata file is missing required columns.
    """

    logger.info(f"Loading MAG metadata from file: {mag_metadata_file}")
    df = pd.read_csv(mag_metadata_file, sep="\t")

    if data_type == "longitudinal":
        required_columns = {
            "sample_id",
            "file_path",
            "subjectID",
            "group",
            "time",
            "replicate",
        }
    elif data_type == "single":  # single data
        required_columns = {"sample_id", "file_path", "subjectID", "group", "replicate"}

    missing_columns = required_columns - set(df.columns)
    if missing_columns:
        raise ValueError(f"Missing columns in mag metadata file: {missing_columns}")

    # Convert columns to string (only for the ones we require)
    common_cast = {
        "sample_id": str,
        "file_path": str,
        "subjectID": str,
        "group": str,
        "replicate": str,
    }
    if data_type == "longitudinal":
        cast_dict = {**common_cast, "time": str}
        df = df.astype(cast_dict)
        metadata_dict = df.set_index("sample_id")[
            ["group", "time", "subjectID", "replicate"]
        ].to_dict(orient="index")
    else:
        df = df.astype(common_cast)
        metadata_dict = df.set_index("sample_id")[
            ["group", "subjectID", "replicate"]
        ].to_dict(orient="index")

    # Build sample_files_with_mag_id: list of tuples with thresholds
    # Always include both breadth and coverage thresholds
    sample_files_with_mag_id = (
        df[["sample_id", "file_path"]]
        .apply(
            lambda row: (
                row["sample_id"],
                row["file_path"],
                mag_id,
                breath_threshold,
                coverage_threshold,
            ),
            axis=1,
        )
        .tolist()
    )

    return metadata_dict, sample_files_with_mag_id


# ---------------------------------------------------------------------------
# The one p-value rule shared by every per-site test
# ---------------------------------------------------------------------------
# Decided 2026-12-10.  A statistical test ALWAYS runs, and a p-value the test
# returns is ALWAYS kept -- including on "rounding dust" (frequency values around
# a billionth that are arithmetic noise, not biology).  A p-value is written by
# rule only where the test itself comes back empty (NaN) or raises its known
# error, and only when the data explain why:
#
#     the data show                                        p     label
#     nothing changed at all                               1     "flat"
#     no spread inside the groups, and the groups differ   0     "zero_spread"
#     anything else                                        none  (the step stops)
#
# Why these two fills are safe: a t statistic is (difference) / (spread).
#   "flat"        is 0 / 0: there is no difference to find            -> p = 1
#   "zero_spread" is x / 0: a difference with no noise at all around it -> p = 0
# (scipy returns p = 0 by itself in the x / 0 case; the mixed model sometimes
# returns nothing there, which is the hole this rule closes.)

# How close two frequency values must be to count as "the same" WHEN EXPLAINING
# AN EMPTY RESULT.  One millionth: the allele-frequency cache stores 32-bit
# numbers whose rounding noise is around 1e-8, and the smallest real change is
# far larger (one read in a 1,000x sample is 1e-3).  This tolerance is never
# used to override a p-value that a test returned.
ZERO_SPREAD_ATOL = 1e-6

STATUS_OK = "ok"  # the test's own p-value
STATUS_FLAT = "flat"  # test empty, nothing changed: p = 1 by rule
STATUS_ZERO_SPREAD = "zero_spread"  # test empty, no spread, groups differ: p = 0
# In-memory marker only: a test came back empty and the data do not explain it.
# It is never written to a table, because the step stops first.
STATUS_UNEXPLAINED = "unexplained"

_NOTE_FLAT = "test returned no p-value; nothing changed, p-value set to 1; "
_NOTE_ZERO_SPREAD = (
    "test returned no p-value; no spread inside the groups and the groups "
    "differ, p-value set to 0; "
)


class UnexplainedEmptyPValueError(ValueError):
    """A tested site has an empty p-value that no rule explains; the step must stop."""


def explain_empty_one_sample(values):
    """Say why a ONE-sample (or paired) test could come back empty on these values.

    ``values`` are what the test divides: one group's changes for the one-group
    test, or the pair differences for a paired test.

    Returns
    -------
    "flat"          every value is within ZERO_SPREAD_ATOL of zero (nothing changed)
    "zero_spread"   the values are all the same (max - min <= ZERO_SPREAD_ATOL) but
                    not zero (|mean| > ZERO_SPREAD_ATOL)
    None            anything else, including any missing value and FEWER THAN
                    TWO VALUES: the data do not explain an empty result

    Why two values at least: for a single number "max - min" is always 0, so one
    replicate would always look like "no spread" and get p = 0 or p = 1 from a
    sample of one.  Spread can only be judged from two values up.

    Example (4 replicates)
    ----------------------
    [0, 0, 0, 0]          -> "flat"         (0 / 0)
    [1, 1, 1, 1]          -> "zero_spread"  (1 / 0)
    [0.1, 0.3, 0.2, 0.2]  -> None           (an ordinary site; the test answers)
    [0.5]                 -> None           (one value: nothing can be said)
    """
    v = np.asarray(values, dtype=float)
    # Fewer than two values, or any missing value: no explanation (see above).
    if v.size < 2 or np.isnan(v).any():
        return None
    if np.all(np.abs(v) <= ZERO_SPREAD_ATOL):
        return STATUS_FLAT
    if np.ptp(v) <= ZERO_SPREAD_ATOL and abs(v.mean()) > ZERO_SPREAD_ATOL:
        return STATUS_ZERO_SPREAD
    return None


def explain_empty_two_sample(values_1, values_2):
    """Say why a TWO-group test could come back empty on these two sets of values.

    Returns
    -------
    "flat"          both groups are constant (max - min <= ZERO_SPREAD_ATOL each)
                    and their means are equal within ZERO_SPREAD_ATOL
    "zero_spread"   both groups are constant and their means differ
    None            anything else, including any missing value and a group with
                    FEWER THAN TWO VALUES (a single number always has
                    max - min = 0, so it cannot show "no spread")

    Example (control, treatment; 3 replicates each)
    -----------------------------------------------
    [0, 0, 0], [0, 0, 0]  -> "flat"
    [0, 0, 0], [1, 1, 1]  -> "zero_spread"
    [0, 0, 1], [1, 1, 1]  -> None  (one group has spread; the test answers)
    [0.5],     [1, 1, 1]  -> None  (a group of one value: nothing can be said)
    """
    a = np.asarray(values_1, dtype=float)
    b = np.asarray(values_2, dtype=float)
    # A group of fewer than two values, or any missing value: no explanation.
    if a.size < 2 or b.size < 2 or np.isnan(a).any() or np.isnan(b).any():
        return None
    if np.ptp(a) <= ZERO_SPREAD_ATOL and np.ptp(b) <= ZERO_SPREAD_ATOL:
        if abs(a.mean() - b.mean()) <= ZERO_SPREAD_ATOL:
            return STATUS_FLAT
        return STATUS_ZERO_SPREAD
    return None


def p_value_or_rule(run_test, explain_empty, test_errors):
    """Run one test; keep its p-value, or fill by rule when it comes back empty.

    Parameters
    ----------
    run_test : callable with no arguments returning the test's p-value (a float).
    explain_empty : callable with no arguments returning "flat", "zero_spread" or
        None.  It is called ONLY when the test came back empty, so the data never
        override a p-value the test returned.
    test_errors : tuple of exception classes that mean "this test cannot answer
        on these data" (scipy: ValueError; statsmodels: numpy.linalg.LinAlgError).
        Any other exception is a programming error and propagates.

    Returns
    -------
    (p_value, status, note)

        test returned a number           -> (that number, "ok", "")
        empty, data say "flat"           -> (1.0, "flat", note)
        empty, data say "zero_spread"    -> (0.0, "zero_spread", note)
        empty, data explain nothing      -> (nan, "unexplained", note with the reason)

    Example
    -------
    >>> p_value_or_rule(lambda: 0.03, lambda: "flat", (ValueError,))
    (0.03, 'ok', '')
    >>> p_value_or_rule(lambda: float("nan"), lambda: "zero_spread", (ValueError,))[:2]
    (0.0, 'zero_spread')
    """
    reason = "NaN"
    try:
        p_value = run_test()
    except test_errors as error:
        # The test refused these data.  Remember why, then treat it as empty.
        p_value = np.nan
        reason = f"{type(error).__name__}: {error}"

    if not pd.isna(p_value):
        return float(p_value), STATUS_OK, ""

    explanation = explain_empty()
    if explanation == STATUS_FLAT:
        return 1.0, STATUS_FLAT, _NOTE_FLAT
    if explanation == STATUS_ZERO_SPREAD:
        return 0.0, STATUS_ZERO_SPREAD, _NOTE_ZERO_SPREAD
    return (
        np.nan,
        STATUS_UNEXPLAINED,
        f"test returned no p-value and the data do not explain it ({reason}); ",
    )


def combine_base_statuses(statuses):
    """Combine the labels of a site's four bases into one label for the site.

    The site's p-value is the smallest of its bases' p-values, so the site's label
    is the label of the base that supplies that minimum:

        any base "unexplained"  -> "unexplained"  (the step will stop)
        any base "zero_spread"  -> "zero_spread"  (its p = 0 is the minimum)
        every base "flat"       -> "flat"         (the minimum is the rule's 1)
        otherwise               -> "ok"           (a test's own number is the minimum,
                                                   or ties with it)

    Example: ["flat", "zero_spread", "flat", "zero_spread"] -> "zero_spread"
    """
    statuses = list(statuses)
    if STATUS_UNEXPLAINED in statuses:
        return STATUS_UNEXPLAINED
    if STATUS_ZERO_SPREAD in statuses:
        return STATUS_ZERO_SPREAD
    if statuses and all(s == STATUS_FLAT for s in statuses):
        return STATUS_FLAT
    return STATUS_OK


def drop_untested_sites(results_df):
    """Leave out the sites that were NOT tested; keep every site that was.

    A site that was not tested (fewer replicates than the minimum) has no label
    in any ``status_*`` column.  A site that WAS tested has a label in each of
    them.  The labels decide, never the p-values: a tested site can have every
    p-value empty (for example a missing value in every base makes every test
    refuse), and such a site must stay in the table so that
    ``stop_on_unexplained`` lists it and stops the step.

    Parameters
    ----------
    results_df : one row per site, as built by the paired, unpaired and one-group
        test steps, with the ``status_*`` columns.

    Returns
    -------
    The rows with at least one ``status_*`` label (a copy).  A table with no rows
    at all is returned as it is.

    Raises
    ------
    ValueError
        If the table has rows but no ``status_*`` column: tested and untested
        sites cannot be told apart.

    Example
    -------
    position  A_p_value_tTest  status_tTest
    1         0.03             "ok"            kept
    2         (empty)          (empty)         left out: not tested
    3         (empty)          "unexplained"   kept: tested, the step will stop
    """
    if results_df.empty:
        return results_df
    status_cols = [c for c in results_df.columns if str(c).startswith("status_")]
    if not status_cols:
        raise ValueError(
            "The results table has no status_* column, so tested sites cannot be "
            "told apart from sites that were not tested."
        )
    was_tested = results_df[status_cols].notna().any(axis=1)
    return results_df.loc[was_tested].copy()


def stop_on_unexplained(results_df, id_cols, test_label):
    """Stop the step if any tested site has a p-value that is empty and unexplained.

    Called once per test table, AFTER every site was tried, so the error lists all
    such sites at once instead of the first one.

    A row is a problem when any ``status_*`` column holds "unexplained", or when any
    p-value column (name containing ``p_value_``) is empty.  The second check is a
    safety net: no table may ever be written with an empty p-value.

    Parameters
    ----------
    results_df : the test's result table (one row per tested site).
    id_cols : columns that identify a site in the message, e.g. ["contig", "position"].
    test_label : plain name of the test for the message, e.g. "mixed model".

    Raises
    ------
    UnexplainedEmptyPValueError
        With the number of problem rows and, for the first 20, the id columns and
        the ``notes`` text (which carries the reason).

    Example
    -------
    position  p_value_LMM  status_LMM
    10        0.03         "ok"
    20        0.0          "zero_spread"
    -> returns None; the table may be written.

    position  p_value_LMM  status_LMM
    10        0.03         "ok"
    20        (empty)      "unexplained"
    -> raises: "mixed model: 1 tested site(s) have a p-value that is empty ..."
       followed by the row of position 20.
    """
    status_cols = [c for c in results_df.columns if str(c).startswith("status_")]
    p_value_cols = [c for c in results_df.columns if "p_value_" in str(c)]

    bad = pd.Series(False, index=results_df.index)
    if status_cols:
        bad |= (results_df[status_cols] == STATUS_UNEXPLAINED).any(axis=1)
    if p_value_cols:
        bad |= results_df[p_value_cols].isna().any(axis=1)

    if not bad.any():
        return None

    show_cols = [c for c in list(id_cols) + ["notes"] if c in results_df.columns]
    listing = results_df.loc[bad, show_cols].head(20).to_string(index=False)
    raise UnexplainedEmptyPValueError(
        f"{test_label}: {int(bad.sum())} tested site(s) have a p-value that is empty "
        f"and that the data do not explain. Nothing was written. First rows:\n{listing}"
    )


def extract_relevant_columns(df, capture_str):
    """
    Extract columns from DataFrame based on a capture string pattern.

    Parameters:
        df (pandas.DataFrame): DataFrame containing columns to extract.
        capture_str (str): String pattern to look for in column names.

    Returns:
        dict: Dictionary mapping test names to lists of relevant column names.
    """

    test_columns_dict = {}
    str_columns = [col for col in df.columns if capture_str in col]
    if not str_columns:
        raise ValueError(f"No columns found containing '{capture_str}'")

    for col in str_columns:
        # Everything after 'capture_str' is part of the test name
        test_name = col.split(capture_str)[-1]

        test_columns_dict.setdefault(test_name, []).append(col)
    logger.info(f"Detected tests: {list(test_columns_dict.keys())}")
    return test_columns_dict


def calculate_score(df, test_columns_dict, group_by_column, p_value_threshold=0.05):

    results = []

    for test_name, test_cols in test_columns_dict.items():
        # Create a subset DataFrame with only the grouping column and test columns
        subset_cols = [group_by_column] + test_cols
        subdf = df[subset_cols].copy()
        subdf.dropna(subset=test_cols, how="all", inplace=True)

        # Check for NaNs in p-value columns and log them instead of raising an error
        nan_counts = subdf[test_cols].isnull().sum().sum()
        if nan_counts > 0:
            logger.warning(
                f"Found {nan_counts} NaN values in {test_name} p-value columns. NAs will be skipped in calculations."
            )

        # The `dropna=False` ensures that groups with NaN values are included as a separate group
        grouped = subdf.groupby(group_by_column, dropna=False)

        # Total sites = number of present sites per group
        total_sites_per_group = grouped.size()

        # Identify significant sites
        significant_col = f"is_significant_{test_name}"
        # This returns False for cells with NAs
        subdf[significant_col] = subdf[test_cols].lt(p_value_threshold).any(axis=1)

        # Number of significant sites per group
        significant_sites_per_group = grouped[significant_col].sum()

        # Percentage of significant sites per group
        percentage_significant = (
            significant_sites_per_group / total_sites_per_group
        ) * 100

        test_result = pd.DataFrame(
            {
                group_by_column: total_sites_per_group.index,
                f"total_sites_per_group_{test_name}": total_sites_per_group.values,
                f"significant_sites_per_group_{test_name}": significant_sites_per_group.values,
                f"score_{test_name} (%)": percentage_significant.values,
            }
        )

        results.append(test_result)

    # Merge all test results into a single DataFrame
    final_results = reduce(
        lambda left, right: pd.merge(left, right, on=group_by_column, how="outer"),
        results,
    )
    return final_results


def read_gtdb(gtdb_fpath):
    gtdb_df = pd.read_csv(
        gtdb_fpath,
        sep="\t",
        usecols=["user_genome", "classification"],
    )
    gtdb_df = gtdb_df.rename(columns={"user_genome": "MAG_ID"})
    taxon_data = gtdb_df["classification"].apply(parse_classification)
    taxon_df = pd.DataFrame(taxon_data.tolist())
    gtdb_df = pd.concat([gtdb_df, taxon_df], axis=1)
    gtdb_df = gtdb_df.drop(columns=["classification"])
    return gtdb_df


def parse_classification(classification_str):
    """
    Parses a taxonomic classification string and returns a dictionary with taxonomic ranks.

    Parameters:
        classification_str (str): A semicolon-separated string containing taxonomic classifications
                                  with prefixes (e.g., "d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria").

    Returns:
        dict: A dictionary where keys are taxonomic ranks (e.g., "domain", "phylum", "class", etc.)
              and values are the corresponding names from the classification string. If a rank is
              not specified in the input string, its value will be "unclassified".
    """
    # Define taxonomic ranks and prefixes
    taxonomic_ranks = [
        "domain",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "species",
    ]
    rank_prefixes = ["d__", "p__", "c__", "o__", "f__", "g__", "s__"]
    # Set all taxonomic ranks to unclassified
    taxon_dict = {rank: "unclassified" for rank in taxonomic_ranks}
    taxa = classification_str.split(";")
    for taxon in taxa:
        for prefix, rank in zip(rank_prefixes, taxonomic_ranks):
            if taxon.startswith(prefix):
                # remove the prefix and get the name
                name = taxon.replace(prefix, "").strip()
                if name == "":
                    name = "unclassified"
                taxon_dict[rank] = name
                # Exit the loop to avoid further unnecessary iterations
                break
    return taxon_dict


def load_allele_freq_inputs(paths, usecols=None, dtype=None):
    """Load one or more allele-frequency input files and concatenate.

    Files ending in ``.parquet`` are read with :func:`pandas.read_parquet`
    (using ``columns=usecols`` when provided); other extensions fall back to
    :func:`pandas.read_csv` with TSV settings.

    Parameters
    ----------
    paths : str or list of str
        Single path or list of paths.
    usecols : list of str, optional
        Columns to keep on read.
    dtype : dict, optional
        Dtype map applied after read (always after read for parquet, since
        parquet preserves dtypes from write).

    Returns
    -------
    pandas.DataFrame
    """
    if isinstance(paths, str):
        paths = [paths]

    frames = []
    for p in paths:
        path_str = str(p)
        if path_str.endswith(".parquet"):
            logger.info(f"Reading parquet input {path_str}")
            df = pd.read_parquet(
                path_str,
                columns=list(usecols) if usecols is not None else None,
            )
            if dtype:
                cast = {c: t for c, t in dtype.items() if c in df.columns}
                if cast:
                    df = df.astype(cast)
        else:
            logger.info(f"Reading TSV input {path_str}")
            df = pd.read_csv(
                path_str,
                sep="\t",
                usecols=list(usecols) if usecols is not None else None,
                dtype=dtype,
            )
        frames.append(df)

    if len(frames) == 1:
        return frames[0]
    return pd.concat(frames, ignore_index=True)


def load_and_filter_data(
    input_df_path,
    preprocessed_df_path: str,
    mag_id: str,
    dtype_map: dict,
    group_to_analyze: str = None,
) -> pd.DataFrame:
    """
    Load raw allele count data and filter it to include only positions present in a preprocessed dataset.

    Parameters:
        input_df_path (str or list of str): Path(s) to raw allele count data file(s)
            (TSV.gz or Parquet). Multiple paths are concatenated.
        preprocessed_df_path (str): Path to the preprocessed positions file (tab-separated values).
        mag_id (str): Identifier for the metagenome-assembled genome (MAG), used for logging and error messages.

    Returns:
        pd.DataFrame: Filtered DataFrame containing only rows from the raw count data whose (contig, position)
                      pairs are present in the preprocessed positions.

    Raises:
        ValueError: If no positions remain after filtering by the preprocessed data.
    """
    # Read the preprocessed positions for filtering
    logger.info(f"Loading preprocessed positions from {preprocessed_df_path}")
    preprocessed_df = pd.read_csv(
        preprocessed_df_path,
        sep="\t",
        usecols=["contig", "position", "group"],
    )
    logger.info(f"Loaded {preprocessed_df.shape[0]:,} preprocessed positions.")

    # Verify the requested group exists in the data. Required for LMM parallelism score.
    if group_to_analyze and group_to_analyze not in preprocessed_df["group"].unique():
        raise ValueError(f"Group '{group_to_analyze}' not found in the data")

    preprocessed_df.drop(columns=["group"], inplace=True)

    # Read the raw allele count data (TSV.gz or Parquet, single path or list).
    logger.info(f"Loading raw count data from {input_df_path}")
    raw_counts_df = load_allele_freq_inputs(
        input_df_path,
        usecols=list(dtype_map.keys()),
        dtype=dtype_map,
    )
    raw_counts_df = raw_counts_df.set_index(["contig", "position"])
    # Log basic row count quickly
    logger.info(f"Loaded {raw_counts_df.shape[0]:,} rows of raw count data.")
    # Detailed stats are debug level for performance
    logger.debug(
        f"Distinct contigs: {raw_counts_df.index.get_level_values('contig').nunique():,}",
    )
    logger.debug(
        f"Distinct positions: {raw_counts_df.index.nunique():,}",
    )
    # Get unique (contig, position) pairs to keep
    valid_positions = preprocessed_df.drop_duplicates(subset=["contig", "position"])
    valid_positions_index = pd.MultiIndex.from_frame(valid_positions)

    # Filter Raw Counts by Preprocessed Positions
    logger.info("Filtering raw counts to include only preprocessed positions.")

    # Keep only rows whose (contig, position) index is in the valid_positions_index
    filtered_counts_df = raw_counts_df[
        raw_counts_df.index.isin(valid_positions_index)
    ].reset_index()

    logger.info(
        f"Filtered to {filtered_counts_df.shape[0]:,} rows after applying preprocessed positions."
    )

    if filtered_counts_df.empty:
        raise ValueError(
            f"No positions remaining after filtering by preprocessed data for MAG {mag_id}. Exiting."
        )

    logger.debug(
        f"{len(filtered_counts_df['contig'].unique()):,} contigs and "
        f"{len(filtered_counts_df.groupby(['contig', 'position'], dropna=False)):,} unique positions remaining after filtering."
    )
    return filtered_counts_df


def input_has_column(paths, column: str) -> bool:
    """Return True if the first input file's header exposes ``column``.

    Cheap header/schema probe (no full data read): reads a parquet file's
    schema or a TSV's header row only.  This is the guard for the *other* half
    of the reuse-based null seam (see :func:`relabel_groups_from_metadata`): a
    permuted run forces the per-sample join key (``sample_id``) into the
    usecols-based read so the cache can be relabeled, but the wide
    ``across_time`` inputs (the ``allele_analysis`` output, already relabeled
    upstream) carry **no** ``sample_id`` — demanding it there would break the
    parquet read with ``ArrowInvalid``.  Probe first, force only when present.

    Parameters
    ----------
    paths : str | pathlib.Path | list | tuple
        Input path or list of paths; only the first is probed.
    column : str
        Column name to look for in the header/schema.

    Returns
    -------
    bool
        True if the (first) input file exposes ``column``.
    """
    sample_path = paths[0] if isinstance(paths, (list, tuple)) else paths
    sample_path = str(sample_path)
    if sample_path.endswith(".parquet"):
        return column in pq.read_schema(sample_path).names
    return column in pd.read_csv(sample_path, sep="\t", nrows=0).columns


def relabel_groups_from_metadata(df, permuted_metadata, key="sample_id"):
    """Overwrite the ``group`` column in ``df`` from a permuted metadata sheet.

    This is the in-memory seam of AlleleFlux's reuse-based null/permutation
    feature.  A permuted run **reuses** the real run's profiles / QC / allele-
    frequency cache, which still carry the *original* ``group`` labels.  Each
    group-dependent consumer (Stage-2 ``allele_freq``, ``eligibility``, ``CMH``,
    ``LMM`` across-time) calls this right after loading to re-derive the
    *permuted* group from the run's permuted metadata — joined on ``key``
    (``sample_id``) — before any group-dependent computation.  The expensive
    group-independent numbers (frequencies, coverage) are reused verbatim while
    the labels reflect the permutation.

    **Only ``group`` is overwritten.**  AlleleFlux's permutation
    (``permute_metadata.py``) relabels group assignments *only* — ``subjectID``,
    ``replicate``, ``sample_id`` and ``bam_path`` always stay tied to their
    original rows.  We therefore deliberately leave those columns untouched:
    rewriting an identity-valued ``subjectID`` would needlessly re-coerce its
    dtype (e.g. a numeric subjectID → ``str``), which could silently break the
    longitudinal merge key in Stage-2 that pairs timepoints on ``subjectID``.

    Rows whose ``key`` is absent from the metadata keep their existing group
    (logged).  The function is **idempotent** (applying the same metadata twice
    is a no-op) and preserves categorical dtype on ``group``.

    The join key and the replacement group values are cast to ``str`` on both
    sides to dodge the numeric-group coercion trap (e.g. DRIDO groups ``20`` /
    ``40`` sniffing as int64 on TSV read) that would otherwise silently fail to
    match the string group names used everywhere downstream.

    Parameters
    ----------
    df : pd.DataFrame
        The just-loaded frame to relabel **in place**.  Must contain ``key`` and
        ``group`` for relabeling to occur; if ``key`` is missing (e.g. an
        already-aggregated Stage-2 output that dropped ``sample_id``), the frame
        is returned unchanged with a warning — such inputs are already
        relabeled upstream.
    permuted_metadata : str | pathlib.Path | pd.DataFrame
        The permuted metadata sheet (path to a TSV, or an in-memory frame).
    key : str, default "sample_id"
        The per-sample join column linking ``df`` rows to metadata rows.

    Returns
    -------
    pd.DataFrame
        ``df`` with the ``group`` column relabeled (same object; mutated in place).
    """
    if key not in df.columns:
        logger.warning(
            f"relabel_groups_from_metadata: key '{key}' not in dataframe columns "
            f"{list(df.columns)}; returning unchanged (input is already relabeled "
            "or lacks the per-sample key)."
        )
        return df
    if "group" not in df.columns:
        logger.warning(
            "relabel_groups_from_metadata: no 'group' column in dataframe; "
            "returning unchanged."
        )
        return df

    if isinstance(permuted_metadata, (str, Path)):
        logger.info(f"Relabeling groups from permuted metadata: {permuted_metadata}")
        meta = pd.read_csv(permuted_metadata, sep="\t")
    else:
        meta = permuted_metadata

    for col in (key, "group"):
        if col not in meta.columns:
            raise ValueError(
                f"Permuted metadata is missing the required column '{col}'. "
                f"Present columns: {list(meta.columns)}."
            )

    # Build {sample_id -> permuted group} as strings (str-cast both sides for a
    # dtype-agnostic match), then map onto df's rows.
    group_map = dict(zip(meta[key].astype(str), meta["group"].astype(str)))
    mapped = df[key].astype(str).map(group_map)
    missing = sorted(df.loc[mapped.isna(), key].astype(str).unique())
    if missing:
        raise ValueError(
            f"relabel_groups_from_metadata: {len(missing)} sample(s) in the "
            f"dataframe have no entry in the permuted metadata — the permuted "
            f"sheet must cover every sample. Missing: {missing}"
        )
    was_categorical = isinstance(df["group"].dtype, pd.CategoricalDtype)
    df["group"] = mapped.astype("category") if was_categorical else mapped
    logger.info("Relabeled 'group' from permuted metadata.")
    return df
