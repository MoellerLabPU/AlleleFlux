"""Shared helpers for allele frequency cache and analysis steps.

Pipeline architecture
---------------------
Allele frequency processing is split into two stages to eliminate redundant
work when the same timepoint appears in multiple (timepoint_combination,
group_combination) pairs:

  Stage 1 — allele_freq_cache.py  (``alleleflux-cache-allele-freq``)
      Runs ONCE per (MAG, timepoint).
      Reads raw profile TSV files → computes per-base frequencies → writes
      one Parquet file: ``{OUTDIR}/allele_freq_cache/{mag}_{tp}.parquet``.

  Stage 2 — allele_freq.py  (``alleleflux-allele-freq``)
      Runs ONCE per (MAG, timepoint_combination, group_combination).
      Reads one or two Stage-1 Parquet files → computes per-subject diffs
      → writes ``_changes_mean.tsv.gz`` and optional ``_no_zero-diff.tsv.gz``.

This module (``_allele_freq_common.py``) holds the shared helpers that both
stages import.  Nothing else in the codebase should import from this module
directly; use the public API of allele_freq_cache.py or allele_freq.py.
"""

import logging

import pandas as pd
import pyarrow as pa

from alleleflux.scripts.utilities.site_depth_filter import (
    SiteDepthFilter,
    apply_site_depth_filter,
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Column names for per-base nucleotide *frequencies* (0–1 values computed
# from raw counts).  Used as the canonical list in both the cache writer
# (calculate_frequencies) and the analyzer (diff / filter steps).
NUCLEOTIDES = ["A_frequency", "T_frequency", "G_frequency", "C_frequency"]

# Columns retained in the Parquet cache.  Everything else written by
# process_mag_files (MAG_ID, breadth, genome_size, average_coverage) is
# dropped before writing to avoid bloating the file with data no downstream
# consumer reads.  ref_base (the reference genome's base at the position, as
# mpileup copied it from the FASTA) IS kept (2026-10-17): dN/dS checks its
# Prodigal gene parsing and strand handling against it and uses it as the
# major-allele tie-breaker, and the cache is the only per-site source after
# QC.  Four values, dictionary-encoded, ~1 byte per row.
#
# Downstream consumers and the columns each needs:
#   allele_freq.py (Stage 2): contig, position, gene_id, total_coverage,
#       sample_id, group, subjectID, replicate, time, *_frequency
#   CMH.py (raw-count mode): contig, gene_id, position, group, replicate,
#       A, T, G, C, time
#   LMM.py (across_time):    subjectID, contig, gene_id, position, group,
#       replicate, time, *_frequency
CACHE_COLUMNS_BASE = [
    "contig",
    "position",
    "ref_base",
    "gene_id",
    "total_coverage",
    "A",
    "C",
    "G",
    "T",
    "sample_id",
    "group",
    "subjectID",
    "replicate",
    "A_frequency",
    "T_frequency",
    "G_frequency",
    "C_frequency",
]
# Longitudinal adds the "time" column so Stage 2 can pair timepoints.
CACHE_COLUMNS_LONGITUDINAL = CACHE_COLUMNS_BASE + ["time"]

# Explicit dtypes for reading raw profile TSVs.  Default pandas dtypes use
# int64/float64 which double the in-memory footprint of large profiles
# unnecessarily — coverage/positions/counts fit comfortably in int32
# (range ±2.1B), and 0–1 frequencies need only float32 precision (~7
# decimal digits).  Without these casts, a single MAG×timepoint cache
# can balloon to hundreds of GB in pandas.
PROFILE_READ_DTYPES = {
    "position": "int32",
    "total_coverage": "int32",
    "A": "int32",
    "C": "int32",
    "G": "int32",
    "T": "int32",
    # gene_id may be non-numeric (e.g. "k141_0_1") — keep as string.
    "gene_id": "string",
    "contig": "string",
    "ref_base": "string",  # one letter per row; made categorical below
}

# Low/medium-cardinality string columns that should be encoded as Arrow
# dictionary (pandas category) in the Parquet cache.  This is the largest
# single memory saving in the cache: pandas object strings are ~50 B/row,
# dictionary-encoded categories collapse to ~4 B/row (an int32 code).
# Excluded: gene_id and contig (high cardinality per MAG — dictionary
# helps but only modestly, and the code overhead is real).  We still
# dictionary-encode them in Parquet via use_dictionary=True at write time,
# but keep them as plain string in pandas to avoid category-merging cost
# during downstream concat.
CACHE_CATEGORICAL_COLUMNS = [
    "sample_id",
    "group",
    "subjectID",
    "replicate",
    "time",
    "ref_base",  # A/C/G/T (N for a masked reference position): 4-5 categories
]

logger = logging.getLogger(__name__)


def empty_cache_table(data_type):
    """A cache table with the normal columns and types and NO rows.

    Written by ``alleleflux-cache-allele-freq --allow_empty`` for a genome
    that has no QC-passing sample at a timepoint.  The workflow fixes its list
    of cache files before any QC table is read, so such a job must still
    produce a file; its readers (``utilities/cache_io``) then find no sample
    and no row in it.

    The columns and types are spelled from the constants above, never guessed
    from data, and equal those of a cache that has rows:

    * the label columns of ``CACHE_CATEGORICAL_COLUMNS`` -> dictionary-encoded
      text (what a pandas category becomes in Arrow);
    * ``position``, ``total_coverage`` and the four counts -> int32
      (``PROFILE_READ_DTYPES``);
    * the four ``*_frequency`` columns -> float32 (``calculate_frequencies``);
    * ``contig`` and ``gene_id`` -> plain text.

    Parameters
    ----------
    data_type : str
        ``"longitudinal"`` (columns ``CACHE_COLUMNS_LONGITUDINAL``, with
        ``time``) or ``"single"`` (``CACHE_COLUMNS_BASE``, without).

    Returns
    -------
    pyarrow.Table
        Zero rows.  Example: ``empty_cache_table("longitudinal").num_rows``
        is 0 and its column names are ``CACHE_COLUMNS_LONGITUDINAL``.

    Raises
    ------
    ValueError
        On any other ``data_type``.
    """
    if data_type not in ("single", "longitudinal"):
        raise ValueError(
            f"data_type must be 'single' or 'longitudinal', got {data_type!r}"
        )
    columns = (
        CACHE_COLUMNS_LONGITUDINAL
        if data_type == "longitudinal"
        else CACHE_COLUMNS_BASE
    )
    fields = []
    for name in columns:
        if name in CACHE_CATEGORICAL_COLUMNS:
            # Checked first: ref_base is read as text from the profile and
            # made a category afterwards, so it is listed in both constants.
            # int8 codes are what pandas hands Arrow for a category with
            # fewer than 128 values (one sample per row group in a real cache).
            arrow_type = pa.dictionary(pa.int8(), pa.string())
        elif PROFILE_READ_DTYPES.get(name) == "int32":
            arrow_type = pa.int32()
        elif name in NUCLEOTIDES:
            arrow_type = pa.float32()
        else:
            arrow_type = pa.string()  # contig, gene_id
        fields.append(pa.field(name, arrow_type))
    return pa.schema(fields).empty_table()


# ---------------------------------------------------------------------------
# QC loading
# ---------------------------------------------------------------------------


def load_qc_results(qc_file_path, mag_id):
    """Load a per-MAG QC TSV and return only the samples that passed.

    Called by ``allele_freq_cache.py`` to decide which samples go into the
    cache of one genome at one timepoint.  The table is the genome's QC table
    of that timepoint (``QC/QC_{timepoint}/{mag}_QC.tsv``); it lists every
    sample of the timepoint, passing or not, and is header-only when the
    genome has no profiled sample there.

    Parameters
    ----------
    qc_file_path : str
        Path to the QC TSV for this MAG (written by quality_control.py).
    mag_id : str
        MAG identifier used only for logging.

    Returns
    -------
    pd.DataFrame
        Rows where ``coverage_threshold_passed == True``, with at minimum:
        sample_id, file_path, group, subjectID, replicate, breadth,
        average_coverage, genome_size, and ``time`` (for longitudinal data).
        MAY BE EMPTY (no sample passed, or a header-only table): the caller
        decides whether that is an error (``--allow_empty``).

    Raises
    ------
    ValueError
        If the QC file has no ``coverage_threshold_passed`` column.
    """
    logger.info(f"Loading QC results from {qc_file_path}")

    qc_df = pd.read_csv(qc_file_path, sep="\t", dtype={"sample_id": str})

    if "coverage_threshold_passed" not in qc_df.columns:
        raise ValueError(
            f"QC file {qc_file_path} missing 'coverage_threshold_passed' column. "
            "Ensure quality_control.py was run properly."
        )

    # Keep only samples that cleared both breadth and average-coverage thresholds.
    # This mirrors the original allele_freq.py filter — the QC step has already
    # computed the boolean; we just respect it here.
    # Zero passing rows is returned as it is, not raised: under --allow_empty
    # the cache writer turns it into a zero-row cache, otherwise it stops.
    passed_df = qc_df[qc_df["coverage_threshold_passed"] == True].copy()

    logger.info(
        f"MAG {mag_id}: {len(passed_df)} samples (out of {len(qc_df)} total) "
        f"passed coverage and breadth thresholds"
    )

    return passed_df


# ---------------------------------------------------------------------------
# Multiprocessing helpers
# ---------------------------------------------------------------------------


# Overwritten by init_worker in every worker process; the module-level value
# is what process_mag_files sees when called without a pool (tests, scripts).
SITE_FILTER = SiteDepthFilter()


def init_worker(metadata, data_type, site_filter=None):
    """Initialise each worker process with shared, read-only state.

    Called as the ``initializer`` argument of the worker pool (``WorkerPool``
    in ``utilities/worker_pool.py``).
    Both ``allele_freq_cache.py`` and (previously) ``allele_freq.py`` use
    this to avoid pickling the potentially-large ``metadata`` dict on every
    ``imap_unordered`` call.

    After initialisation, worker processes access ``metadata_dict`` and
    ``DATA_TYPE`` as module-level globals inside ``process_mag_files``.

    Parameters
    ----------
    metadata : dict
        Maps ``sample_id -> {group, subjectID, replicate, breadth, ...}``.
        Built by ``build_metadata_from_qc()``.
    data_type : str
        ``"single"`` or ``"longitudinal"``.  Controls whether a ``time``
        column is attached to each row in ``process_mag_files``.
    site_filter : SiteDepthFilter or None
        Per-site depth rule applied to every profile before frequencies are
        computed.  ``None`` means the house defaults (filter on, no floor,
        ratio 3.0); pass ``SiteDepthFilter(enabled=False)`` to switch it off.
    """
    global metadata_dict
    global DATA_TYPE
    global SITE_FILTER
    metadata_dict = metadata
    SITE_FILTER = site_filter if site_filter is not None else SiteDepthFilter()
    DATA_TYPE = data_type


def calculate_frequencies(df):
    """Compute per-base nucleotide frequencies in-place and return the frame.

    Divides each of the four raw count columns (A, T, G, C) by
    ``total_coverage`` to produce 0–1 frequency values stored as float32.
    The resulting columns match the ``NUCLEOTIDES`` constant defined above.

    Float32 precision (~7 decimal digits) is more than sufficient for
    frequencies in [0, 1]; using float64 doubles the memory footprint of
    these four columns without any meaningful downstream benefit.  The
    division is performed against a float32 ``total_coverage`` view so the
    output dtype is float32 without an extra promotion-then-cast pass.

    Parameters
    ----------
    df : pd.DataFrame
        Must contain columns ``A``, ``T``, ``G``, ``C``, ``total_coverage``.

    Returns
    -------
    pd.DataFrame
        The same frame with four additional float32 columns:
        ``A_frequency``, ``T_frequency``, ``G_frequency``, ``C_frequency``.
    """
    # Compute against float32 total_coverage so each division stays in float32
    # rather than promoting through float64 and back.
    total_coverage_f32 = df["total_coverage"].astype("float32", copy=False)
    df["A_frequency"] = (df["A"] / total_coverage_f32).astype("float32", copy=False)
    df["T_frequency"] = (df["T"] / total_coverage_f32).astype("float32", copy=False)
    df["G_frequency"] = (df["G"] / total_coverage_f32).astype("float32", copy=False)
    df["C_frequency"] = (df["C"] / total_coverage_f32).astype("float32", copy=False)
    return df


def process_mag_files(args):
    """Worker function: load one sample's profile TSV and annotate with metadata.

    This is the core I/O function executed in parallel by ``allele_freq_cache.py``.
    Each call handles exactly one sample at one timepoint.

    Previously this logic lived inside ``allele_freq.py``.  It was extracted
    here so the cache writer (``allele_freq_cache.py``) can reuse it without
    duplicating the expensive ``pd.read_csv`` + metadata-join + frequency
    calculation for samples that appear in multiple group combinations.

    Flow
    ----
    1. Read the gzipped profile TSV from ``filepath`` (``total_coverage`` is
       A + C + G + T by construction, see profile_mags.build_profile_row).
    2. Attach ``sample_id`` (so rows can be traced back after concatenation),
       then apply the per-site depth filter against this sample's QC
       ``average_coverage`` (``SITE_FILTER``, set by ``init_worker``).
    3. Look up per-sample metadata (group, subjectID, replicate, time) from
       the ``metadata_dict`` global populated by ``init_worker``.
    4. Call ``calculate_frequencies`` to add the four frequency columns.
    5. Select only the columns in ``CACHE_COLUMNS_*`` — dropping MAG_ID,
       ref_base, breadth, genome_size, average_coverage (and N in older
       profiles) which no downstream cache consumer reads.

    Parameters
    ----------
    args : tuple
        ``(sample_id, filepath, mag_id)`` — the only data passed per-call
        to keep pickle overhead minimal.

    Returns
    -------
    pd.DataFrame or None
        Annotated frame with only the cache columns on success; ``None`` if
        the sample_id is missing from ``metadata_dict`` (logged as an error).
    """
    sample_id, filepath, mag_id = args

    # Read the per-base coverage profile written by profile_mags.py.
    # Explicit dtypes (int32 counts/coverage/position; string contig/gene_id)
    # are critical for memory: default pandas inference uses int64/float64
    # which doubles the in-memory size of the cache for no precision benefit.
    df = pd.read_csv(filepath, sep="\t", dtype=PROFILE_READ_DTYPES)

    df["sample_id"] = sample_id

    # Retrieve the pre-built metadata row for this sample.  The dict was
    # populated in the parent process by build_metadata_from_qc() and
    # broadcast to workers via init_worker().
    metadata_info = metadata_dict.get(sample_id)
    if metadata_info is None:
        logger.error(f"Sample ID not found for sample {sample_id}")
        return None

    # Per-site depth filter, per sample, BEFORE anything downstream sees the
    # rows: a site whose depth is far above this sample's mean coverage of the
    # MAG carries reads from another organism, and its "frequency" would be a
    # mixing ratio, not an allele frequency.  The mean is QC's covered-sites
    # average_coverage for this sample (build_metadata_from_qc checked the QC
    # table is new enough for that column to mean that).  The frame that comes
    # back is what calculate_frequencies below divides by total_coverage, so
    # the filter must run here, before the frequencies, never after.
    df, filter_summary = apply_site_depth_filter(
        df, SITE_FILTER, metadata_info["average_coverage"]
    )
    filter_summary.update({"sample_id": sample_id, "mag_id": mag_id})

    df["group"] = metadata_info["group"]
    df["subjectID"] = metadata_info["subjectID"]
    df["replicate"] = metadata_info["replicate"]

    # ``time`` is only meaningful for longitudinal data; for single data the
    # QC file may not have a time column at all.
    if DATA_TYPE == "longitudinal" and "time" in metadata_info:
        df["time"] = metadata_info["time"]

    df = calculate_frequencies(df)

    # Drop columns not consumed by any downstream cache reader.
    # Excluded: MAG_ID (redundant — derivable from filename) and
    # breadth/genome_size/average_coverage (QC metrics that downstream rules
    # re-read from QC TSVs if needed).  ref_base stays: see CACHE_COLUMNS_BASE.
    keep = (
        CACHE_COLUMNS_LONGITUDINAL
        if DATA_TYPE == "longitudinal" and "time" in df.columns
        else CACHE_COLUMNS_BASE
    )
    df = df[[c for c in keep if c in df.columns]]

    # Convert low-cardinality string columns to categorical so the resulting
    # pyarrow Table uses dictionary encoding.  This is by far the largest
    # memory saving in Stage 2: a 50 B/row object string becomes a 4 B/row
    # int code, and pandas reads them back as ``category`` automatically.
    # gene_id / contig stay as plain strings (high cardinality per MAG; the
    # parquet writer still dictionary-encodes them on disk via use_dictionary
    # but we don't pay the pandas category overhead in downstream readers).
    for col in CACHE_CATEGORICAL_COLUMNS:
        if col in df.columns:
            df[col] = df[col].astype("category")

    # The per-sample filter summary rides along for the cache writer's sidecar
    # TSV; pandas ``attrs`` survive the column selection and casts above.
    df.attrs["site_depth_filter"] = filter_summary
    return df


# ---------------------------------------------------------------------------
# Metadata helpers
# ---------------------------------------------------------------------------


def build_metadata_from_qc(qc_df):
    """Convert a QC DataFrame into the structures needed by the worker pool.

    Returns
    -------
    metadata : dict
        Maps ``sample_id (str) -> {group, subjectID, replicate, breadth,
        genome_size, average_coverage, [time]}``.  Passed to ``init_worker``
        so every worker process can look up its sample's metadata without
        re-reading the QC file.
    tuples : list of (sample_id, file_path)
        One entry per sample.  The caller appends ``mag_id`` to make the
        three-element ``args`` tuple that ``process_mag_files`` expects.

    Notes
    -----
    The ``mag_id`` slot is intentionally left out here so this function
    stays generic — the caller fills it in before handing off to the pool.
    """
    metadata = {}
    tuples = []
    # The site-depth filter divides each sample's site depths by this table's
    # ``average_coverage``, which is the covered-sites mean ONLY in QC tables
    # written from 2026-10-15 on; older tables store the genome-size mean under
    # that name and would make every site look like a pile.  The newer tables
    # also carry ``average_coverage_including_zeros``: require it as the marker.
    if "average_coverage_including_zeros" not in qc_df.columns:
        raise ValueError(
            "QC table has no 'average_coverage_including_zeros' column, so its "
            "'average_coverage' is not the covered-sites mean the site-depth "
            "filter needs. Re-run QC with the current AlleleFlux version."
        )
    for _, row in qc_df.iterrows():
        sample_id = str(row["sample_id"])
        meta = {
            "group": str(row["group"]),
            "subjectID": row["subjectID"],
            "replicate": row["replicate"],
            "breadth": row["breadth"],
            "genome_size": row["genome_size"],
            "average_coverage": row["average_coverage"],
        }
        # Only include ``time`` when the column is present and non-null.
        # Absence is normal for single-data QC files.
        if "time" in row and pd.notna(row["time"]):
            meta["time"] = row["time"]
        metadata[sample_id] = meta
        tuples.append((sample_id, row["file_path"]))
    return metadata, tuples
