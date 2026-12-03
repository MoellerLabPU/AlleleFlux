"""Gene-level de novo accumulation: which genes collect new alleles, per cage.

The question (spec section 3).  Every cage keeps a diary of the new letters
that appeared in a genome between the two timepoints of a comparison.  Each
entry is filed under the gene it landed in.  Test A asks whether a gene got
more entries than its share of the readable genome inside one group; Test B
asks whether a gene collected entries per readable base faster in one group
than in the other.  The cage is the replicate throughout.

This module holds the COUNTING side as pure functions over frames and the
command line that streams one comparison's files through them
(``alleleflux-gene-de-novo``: ``hunt_the_hot_genes`` orchestrates, one
``_count_one_mag`` worker per MAG); the two Poisson tests live in
``statistics/poisson_rate_tests.py``.  Four files come out per comparison:
``{mag}_gene_de_novo_events.tsv`` (every candidate rise with its verdict),
``{mag}_gene_de_novo_genes.tsv`` (gene x cage), ``{mag}_gene_de_novo_cages.tsv``
(cage totals) and ``gene_de_novo_tests_{comparison}.tsv`` (one row per MAG x
gene, both tests, BH q-values).  The counting functions:

* ``cage_rises``: from the pipeline's mean-change table (``allele_freq.py``,
  one row per position x cage: the cage-average change in each base's share,
  over the mice sampled at both timepoints, after the zero-diff filter) the
  letters whose share went UP, one row per (cage, position, letter).  These
  are the candidates; nothing else can be a de novo event;
* ``paired_samples``: the samples of the mice sampled at both timepoints --
  the ONLY mice the mean-change table saw, hence the only reads that count
  as "searched" for the denominator (a cage of unpaired mice is "not
  searched", never "no mutations");
* ``CoverageMask``: per cage and timepoint, one bit per contig position, set
  where some paired sample has at least ``min_cov`` reads (the same
  ``min_cov`` the presence verdicts use).  Readable = set at both timepoints.
  A cage is the pair (group, replicate): replicate labels may repeat across
  groups (the bundled data names the cages of both groups A..D), so the
  replicate alone would merge two cages;
  Bits, not rows: a genome of 5 Mb and 100 cages is 1 GB of booleans, where
  a frame of readable positions would be 500 million rows;
* ``covered_bp_by_gene`` / ``covered_bp_total``: readable positions inside a
  gene's span (Prodigal coordinates made 0-based inclusive, as
  ``profile_mags.map_genes`` does) and over the whole genome -- the
  denominators of the two tests.  Readable bases, never gene length: a gene
  read over 300 of its 1,200 bases was searched over 300.

Worked cage (min_cov 5).  Cage A has mice m1 and m2 at both timepoints.
Position 10: m1 has 5 reads before and 4 after, m2 has 7 after -> readable
(some paired mouse >= 5 at each timepoint).  Position 11: m1 has 9 reads
before and no row after -> not readable.  Gene g1 spans 100..200 and cage A
is readable at 99, 100, 150, 201 -> ``covered_bp`` 2, genome total 4.  The
mean-change table says at position 10 the share of T rose by 0.30 in cage A
-> one candidate row (cageA, c1, 10, T).

Positions are 0-based everywhere (cache and ``map_genes``); a position at or
past the contig length is an error, never silently dropped.
"""

from __future__ import annotations

import argparse
import glob
import logging
import multiprocessing
import os
from dataclasses import dataclass

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from alleleflux.scripts.analysis.allele_frequency._allele_freq_common import (
    NUCLEOTIDES,
)
from alleleflux.scripts.analysis.ani.null_model import build_error_model
from alleleflux.scripts.analysis.ani.classify import BASES
from alleleflux.scripts.analysis.baseline_presence import (
    EVIDENCE_BELOW_DETECTION,
    EVIDENCE_CODE_WORDS,
    EVIDENCE_NOT_COVERED,
    EVIDENCE_PRESENT,
    Timepoints,
    assess_counts,
    baseline_cutoff,
    baseline_rows,
    parse_comparison,
)
from alleleflux.scripts.analysis.de_novo_rules import (
    BLOCK_EVENT,
    CARRIER_NEW_STRAIN,
    CARRIER_UNDETERMINED,
    DE_NOVO_ORIGINS,
    FIRST_SEEN_AFTER_TREATMENT,
    STANDING_VARIATION,
    assign_blocks,
    carried_allele_origin,
    carrier_strain_verdicts,
)

# load_genes is re-exported here: tests and callers import it from this module.
from alleleflux.scripts.statistics.poisson_rate_tests import test_every_gene
from alleleflux.scripts.utilities.cache_io import SiteMatcher, iter_cache_views
from alleleflux.scripts.utilities.genes import load_genes  # noqa: F401 (re-export)
from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.sample_metadata import (
    META_OPTIONAL,
    add_witness_args,
    checked_pre_treatment_timepoints,
    cohort_witness_rows,
    validate_collection_dates,
)
from alleleflux.scripts.utilities.utilities import build_contig_length_index
from alleleflux.scripts.utilities.worker_pool import run_in_worker_pool

logger = logging.getLogger(__name__)

# The per-cage origin words.  The three "counted" ones come from
# de_novo_rules (DE_NOVO_ORIGINS + BLOCK_EVENT); the rest mirror rising
# origin's vocabulary so a reader of both tables meets one set of words.
ORIGIN_STANDING = STANDING_VARIATION
# With --pre_treatment_timepoints: a baseline witness carried the allele, but
# none sampled before treatment began.  Reported, never counted as an event
# (is_event): counting it would count one mutation again at every later
# timepoint and in every cage it spreads to.
ORIGIN_FIRST_SEEN_AFTER_TREATMENT = FIRST_SEEN_AFTER_TREATMENT
ORIGIN_DE_NOVO, ORIGIN_DE_NOVO_BELOW_DETECTION = DE_NOVO_ORIGINS
ORIGIN_NEW_STRAIN = "new_strain"
ORIGIN_NOT_PRESENT_LATER = "not_present_later"
ORIGIN_BASELINE_NOT_COVERED = "baseline_not_covered"
BASELINE_SCOPES = ("individual", "own_group", "comparison", "cohort")
STRAIN_GATES = ("carrier", "none")  # no group vote at cage level
BLOCK_RULES = ("exclude", "once")

VERDICT_COLUMNS = [
    "origin",
    "block_id",
    "n_de_novo_neighbours",
    "carriers",
    "n_carriers",
    "carrier_strain_status",
    "n_carriers_determined",
    "n_carriers_strain_changed",
    "n_baseline_samples_covered",
    "n_baseline_samples_present",
]

# The mean-change table's per-base columns (``A_frequency_diff_mean`` ...) and
# the one-letter allele each stands for.  Derived from the ONE constant the
# allele-frequency step uses for its frequency columns, so a renamed column
# there breaks loudly here instead of silently matching nothing.
DIFF_MEAN_COLUMNS = {f"{col}_diff_mean": col.split("_")[0] for col in NUCLEOTIDES}

RISE_COLUMNS = [
    "contig",
    "position",
    "gene_id",
    "replicate",
    "group",
    "allele",
    "diff_mean",
    "subjectID_count",
]
# The events file: every candidate rise with its verdict (``classify_cage_rises``).
EVENT_COLUMNS = RISE_COLUMNS + VERDICT_COLUMNS

# Rows of a mean-change file that ``read_cage_rises`` decodes at a time.  A
# piece of this size is some tens of MB; a heavy MAG's whole file is tens of
# millions of rows.
MEAN_CHANGE_BATCH_ROWS = 262_144


def _require_change_columns(columns) -> None:
    """Raise ValueError unless ``columns`` hold the four per-base change columns."""
    missing = [c for c in DIFF_MEAN_COLUMNS if c not in columns]
    if missing:
        raise ValueError(
            f"mean-change table lacks the per-base change column(s) {missing}; "
            f"expected {sorted(DIFF_MEAN_COLUMNS)}"
        )


def cage_rises(mean_changes: pd.DataFrame, groups: tuple[str, str]) -> pd.DataFrame:
    """The letters whose cage-average share went up, one row per (cage, position, letter).

    ``mean_changes`` is one MAG's ``{mag}_allele_frequency_changes_mean.parquet``
    (columns ``contig, gene_id, position, replicate, group,
    {A,T,G,C}_frequency_diff_mean, subjectID_count``; the diff is later minus
    earlier in the comparison's listed order, averaged over the cage's paired
    mice).  ``groups`` are the comparison's two group names; rows of any
    other group are dropped.  Labels come back as plain text (the parquet
    stores categoricals whose category order differs between runs) and a
    missing ``gene_id`` becomes ``""`` so "between genes" has one spelling.

    A rise is strictly ``> 0``: a letter whose share did not move is not a
    candidate, and a letter that fell is the other side of someone else's
    rise.  At a three-letter site two letters can rise at once; both become
    rows (the de novo checks judge each letter on its own).

    Example: cage A at position 10 with A -0.3 / T +0.3 and cage B at 30 with
    A +0.1 / T -0.1 -> two rows: (cageA, 10, T, 0.3) and (cageB, 30, A, 0.1).
    """
    _require_change_columns(mean_changes.columns)
    wanted = {str(g) for g in groups}
    df = mean_changes.copy()
    # Text, not categories: a category code is meaningless across tables.
    df["replicate"] = df["replicate"].astype(str)
    df["group"] = df["group"].astype(str)
    df = df[df["group"].isin(wanted)]
    df["gene_id"] = df["gene_id"].fillna("").astype(str)
    df["contig"] = df["contig"].astype(str)
    df["position"] = df["position"].astype("int64")
    # One stacked frame of (row, letter, change), then keep the rises.
    pieces = []
    for col, allele in DIFF_MEAN_COLUMNS.items():
        change = df[col].astype("float64")
        up = change > 0
        if not up.any():
            continue
        piece = df.loc[
            up, ["contig", "position", "gene_id", "replicate", "group"]
        ].copy()
        piece["allele"] = allele
        piece["diff_mean"] = change[up].to_numpy()
        piece["subjectID_count"] = (
            df.loc[up, "subjectID_count"].astype("int64").to_numpy()
        )
        pieces.append(piece)
    if not pieces:
        return pd.DataFrame(columns=RISE_COLUMNS)
    out = pd.concat(pieces, ignore_index=True)
    # Deterministic order: by cage, contig, position, then letter.
    out = out.sort_values(["replicate", "contig", "position", "allele"], kind="stable")
    return out[RISE_COLUMNS].reset_index(drop=True)


def read_cage_rises(
    path, groups: tuple[str, str], *, batch_rows: int = MEAN_CHANGE_BATCH_ROWS
) -> pd.DataFrame:
    """``cage_rises`` straight from a mean-change FILE, never holding the table.

    ``path`` is one MAG's ``{mag}_allele_frequency_changes_mean.parquet``.  The
    table has a row for every (position, cage) with data and only a few
    percent of them carry a rise: a heavy MAG's file is tens of millions of
    rows (61.8 million in one cohort run), and read in one go, with its labels
    turned into text, it cost 30 GB and more before the first cache row was
    looked at.  So the file is decoded ``batch_rows`` rows at a time, and of
    each piece only the rows where some letter's change is ``> 0`` are kept.
    ``cage_rises`` then runs on the kept rows; it drops the other groups'
    rows and every letter that did not rise itself, so the result is the one
    it gives for the whole table: same rows, same order, same types (pinned
    by ``TestReadCageRises``).

    Raises ValueError when a per-base change column is missing, like
    ``cage_rises``.

    Example: a file with (cageA, 10: T +0.3, A -0.3), (cageA, 20: nothing
    moved), (cageB, 30: A +0.1, T -0.1) -> the row at 20 is dropped while
    reading, and the result is the two rises (cageA, 10, T) and (cageB, 30, A).
    """
    source = pq.ParquetFile(path)
    schema = source.schema_arrow
    _require_change_columns(schema.names)
    kept = []
    for piece in source.iter_batches(batch_size=batch_rows):
        # "Some letter rose" in this row.  A missing change (null or NaN) is
        # not a rise, exactly as ``change > 0`` reads it in cage_rises.
        rose = None
        for col in DIFF_MEAN_COLUMNS:
            up = pc.greater(piece.column(col), 0)
            rose = up if rose is None else pc.or_kleene(rose, up)
        piece = piece.filter(pc.fill_null(rose, False))
        if piece.num_rows:
            kept.append(piece)
    # The file's own schema, so a file without any rise still gives a table
    # with every column (and the labels come back as the categories pandas
    # would have read).
    return cage_rises(pa.Table.from_batches(kept, schema=schema).to_pandas(), groups)


def paired_samples(sheet: pd.DataFrame, earlier: str, later: str) -> pd.DataFrame:
    """The samples of mice present at BOTH timepoints: the denominator's mice.

    The mean-change table is built from exactly these mice (``allele_freq.py``
    inner-joins each subject's two timepoints), so only their reads can have
    revealed a rise; a cage made of unpaired mice was never searched, and its
    readable bases must be zero rather than "zero mutations in N bases".
    ``sheet`` is the run's metadata (``sample_id, subjectID, replicate, group,
    time``; other columns ignored); labels are compared as text.  A mouse with
    two samples at one of the timepoints raises, naming it: these designs
    sample a mouse once per timepoint, and picking one would hide a sheet
    error.

    Example: m1 (pre, post), m2 (pre only), m4 (pre, mid, post) -> the four
    samples of m1 and m4 at pre and post; m2's and the mid sample are out.
    """
    cols = ["sample_id", "subjectID", "replicate", "group", "time"]
    rows = sheet[cols].astype(str)
    rows = rows[rows["time"].isin([str(earlier), str(later)])]
    counts = rows.groupby(["subjectID", "time"]).size()
    doubled = counts[counts > 1]
    if len(doubled):
        who = sorted({s for s, _ in doubled.index})
        raise ValueError(
            f"mouse/mice {who} have more than one sample at a timepoint of "
            f"[{earlier}, {later}]; one sample per mouse and timepoint is required"
        )
    per_subject = rows.groupby("subjectID")["time"].nunique()
    both = per_subject[per_subject == 2].index
    return rows[rows["subjectID"].isin(both)].reset_index(drop=True)


def _label_codes(values: pd.Series) -> tuple[np.ndarray, list[str]]:
    """One label column as (a code per row, the names the codes point at).

    ``values`` is a label column of a cache batch: categories (what a reading
    with ``labels="category"`` hands out: a short list of names plus a small
    number per row) or plain text.  The names come back as ``str`` either way,
    so the two forms mean the same thing; a missing label reads ``"nan"``, as
    it does when a column is turned into text.  Categories cost nothing per
    row; text is numbered once here.

    Example: categories ["cageA", "cageB"] with codes [1, 1, 0] -> ([1, 1, 0],
    ["cageA", "cageB"]); text ["x", "y", "x"] -> ([0, 1, 0], ["x", "y"]).
    """
    if isinstance(values.dtype, pd.CategoricalDtype):
        codes = values.cat.codes.to_numpy().astype(np.int64)
        names = [str(name) for name in values.cat.categories]
    else:
        codes, uniques = pd.factorize(values.astype(str))
        codes, names = codes.astype(np.int64), [str(name) for name in uniques]
    missing = codes < 0
    if missing.any():
        codes[missing] = len(names)
        names.append("nan")
    return codes, names


def _label_combinations(
    rows: pd.DataFrame, columns: list[str]
) -> tuple[np.ndarray, list[tuple[str, ...]]]:
    """Which combination of labels each row carries, without text per row.

    Returns (a number per row, the distinct combinations as tuples of text in
    the order of ``columns``).  The combinations are numbered in the order
    they first appear in ``rows``.  A batch is mostly one sample's rows, so
    there are a handful of combinations for a million rows: the text is built
    for the handful, never per row.

    Example: columns [group, replicate], rows (fat, cageA), (ctl, cageA),
    (fat, cageA) -> ([0, 1, 0], [("fat", "cageA"), ("ctl", "cageA")]).
    """
    per_column = [_label_codes(rows[col]) for col in columns]
    # The columns' codes packed into ONE number per row (mixed radix), so the
    # distinct combinations are found with one pass over integers.
    width = 1
    for _, names in per_column:
        width *= max(len(names), 1)
    if width >= 2**62:
        raise ValueError(
            f"cannot number the label combinations of {columns}: "
            f"{[len(names) for _, names in per_column]} names per column"
        )
    packed = np.zeros(len(rows), dtype=np.int64)
    for codes, names in per_column:
        packed = packed * max(len(names), 1) + codes
    number, distinct = pd.factorize(packed)  # numbered by first appearance
    # One row of each combination (its first), to read the names from.
    first_row = np.zeros(len(distinct), dtype=np.int64)
    first_row[number[::-1]] = np.arange(len(number) - 1, -1, -1)
    combinations = [
        tuple(names[codes[row]] for codes, names in per_column) for row in first_row
    ]
    return number, combinations


class CoverageMask:
    """One bit per contig position, per cage and timepoint: "some sample had >= min_cov reads here".

    Built up from cache batches (``cache_io.iter_cache_views``; the caller
    restricts the samples to ``paired_samples``), then asked for the readable
    positions of a comparison: set at ``earlier`` AND at ``later``.

    ``contig_lengths`` (``utilities.build_contig_length_index``) sizes the
    arrays; a row at a position >= its contig's length, or on an unknown
    contig, raises -- a silent drop would shrink the denominator.

    Example (min_cov 5): rows m1_pre c1:10 cov 5, m1_post c1:10 cov 4, m2_post
    c1:10 cov 7, m1_pre c1:11 cov 9 (cage A) -> readable("pre", "post")
    ["cageA"]["c1"] is True at 10 only (11 has no later-timepoint row).
    """

    def __init__(self, contig_lengths: dict[str, int], min_cov: int):
        self.contig_lengths = {str(c): int(n) for c, n in contig_lengths.items()}
        self.min_cov = int(min_cov)
        # (group, replicate, timepoint) -> {contig -> bool array}; arrays are
        # created on first sight of a (cage, timepoint) so idle cages cost nothing.
        self._bits: dict[tuple[str, str, str], dict[str, np.ndarray]] = {}

    def _arrays(
        self, group: str, replicate: str, timepoint: str
    ) -> dict[str, np.ndarray]:
        key = (group, replicate, timepoint)
        if key not in self._bits:
            self._bits[key] = {
                c: np.zeros(n, dtype=bool) for c, n in self.contig_lengths.items()
            }
        return self._bits[key]

    def add(self, rows: pd.DataFrame) -> None:
        """Set the bits for one batch of cache rows.

        ``rows`` need ``group, replicate, timepoint, contig, position,
        total_coverage`` (``sample_id`` is not consulted: which samples are in
        is the caller's filter).  Rows under ``min_cov`` are ignored; the rest
        set ``bits[(group, replicate, timepoint)][contig][position]``.
        """
        deep = rows[rows["total_coverage"].astype("int64") >= self.min_cov]
        if deep.empty:
            return
        # Which (group, replicate, timepoint, contig) each deep row belongs
        # to, as a number; the labels themselves are read once per
        # combination.  Grouping the rows by four text columns instead took
        # most of this step's time on a whole-genome batch.
        number, combinations = _label_combinations(
            deep, ["group", "replicate", "timepoint", "contig"]
        )
        unknown = sorted(
            {contig for *_, contig in combinations} - set(self.contig_lengths)
        )
        if unknown:
            raise ValueError(
                f"cache rows on contig(s) {unknown} that the contig length index "
                "does not know; the MAG mapping and the cache disagree"
            )
        position = deep["position"].to_numpy(dtype="int64")
        # The rows of one combination as one slice: sort by combination number
        # (stable, so nothing else moves) and cut where the number changes.
        order = np.argsort(number, kind="stable")
        starts = np.searchsorted(number[order], np.arange(len(combinations) + 1))
        for k, (group, replicate, timepoint, contig) in enumerate(combinations):
            positions = position[order[starts[k] : starts[k + 1]]]
            length = self.contig_lengths[contig]
            if positions.size and (positions.max() >= length or positions.min() < 0):
                raise ValueError(
                    f"contig {contig}: position {int(positions.max())} outside "
                    f"0..{length - 1} (positions are 0-based; is the length index stale?)"
                )
            self._arrays(group, replicate, timepoint)[contig][positions] = True

    def cages(self) -> list[tuple[str, str]]:
        """Every (group, replicate) seen at any timepoint, sorted."""
        return sorted({(group, replicate) for group, replicate, _ in self._bits})

    def readable(
        self, earlier: str, later: str
    ) -> dict[tuple[str, str], dict[str, np.ndarray]]:
        """Per cage (group, replicate), per contig: True where deep at BOTH timepoints.

        A cage seen at only one timepoint gets all-False arrays (present in
        the result so it appears in the tables with zeros, never missing).
        """
        out: dict[tuple[str, str], dict[str, np.ndarray]] = {}
        for group, replicate in self.cages():
            t0 = self._bits.get((group, replicate, str(earlier)))
            t1 = self._bits.get((group, replicate, str(later)))
            if t0 is None or t1 is None:
                out[(group, replicate)] = {
                    c: np.zeros(n, dtype=bool) for c, n in self.contig_lengths.items()
                }
                continue
            out[(group, replicate)] = {c: t0[c] & t1[c] for c in self.contig_lengths}
        return out


def covered_bp_by_gene(
    readable: dict[tuple[str, str], dict[str, np.ndarray]], genes: pd.DataFrame
) -> pd.DataFrame:
    """Readable positions inside each gene, per cage: one row per (cage, gene), zeros kept.

    ``genes`` has ``gene_id, contig, start, end`` with 0-based INCLUSIVE
    coordinates (``profile_mags.map_genes`` subtracts 1 from both Prodigal
    ends).  A gene on a contig the mask does not know raises: the gene file
    and the reference disagree.

    Example: cage A readable at 99, 100, 150, 201 on c1; gene g1 = 100..200
    -> ``covered_bp`` 2 (100 and 150; 99 and 201 are outside).
    """
    records = []
    gene_rows = list(
        zip(
            genes["gene_id"].astype(str),
            genes["contig"].astype(str),
            genes["start"].astype("int64"),
            genes["end"].astype("int64"),
        )
    )
    for group, replicate in sorted(readable):
        arrays = readable[(group, replicate)]
        for gene_id, contig, start, end in gene_rows:
            if contig not in arrays:
                raise ValueError(
                    f"gene {gene_id} sits on contig {contig}, which the coverage "
                    "mask does not know; the gene file and the reference disagree"
                )
            # end is inclusive, hence the + 1; a span past the contig end
            # simply counts what exists (numpy slices clip).
            covered = int(arrays[contig][start : end + 1].sum())
            records.append(
                {
                    "group": group,
                    "replicate": replicate,
                    "gene_id": gene_id,
                    "covered_bp": covered,
                }
            )
    return pd.DataFrame(
        records, columns=["group", "replicate", "gene_id", "covered_bp"]
    )


def covered_bp_total(
    readable: dict[tuple[str, str], dict[str, np.ndarray]],
) -> pd.DataFrame:
    """Readable positions over the whole genome, per cage (the genome-wide denominator)."""
    records = [
        {
            "group": group,
            "replicate": replicate,
            "covered_bp_total": int(sum(int(a.sum()) for a in arrays.values())),
        }
        for (group, replicate), arrays in sorted(readable.items())
    ]
    return pd.DataFrame(records, columns=["group", "replicate", "covered_bp_total"])


# ---------------------------------------------------------------------------
# Task 2: the Phase 2 rules, cage by cage
# ---------------------------------------------------------------------------


def _cage_key(group: str, replicate: str) -> str:
    """The cluster key handed to ``assign_blocks`` as ``rose_in``: one cage."""
    return f"{group}|{replicate}"


def _cohort_cutoff(
    dates: np.ndarray, cage_later: np.ndarray, covered: np.ndarray, present: np.ndarray
):
    """``baseline_presence.baseline_cutoff`` on arrays: the date one cage's baseline is cut at.

    ``dates`` are the site's rows' collection dates (NaT when blank),
    ``cage_later`` flags the cage's later-timepoint rows, ``covered`` /
    ``present`` flag the rows where the letter has a verdict other than
    "not covered" / the verdict "present".  The first carrier's date when the
    cage has a covered carrier (None if any carrier is undated); otherwise the
    cage's earliest later sampling day (None if any of those rows is undated
    or there is none).  Returned as ``datetime64`` for a direct ``<``.

    Example: carriers dated 2024-04-15 and 2024-05-01 -> 2024-04-15; the
    second one blank -> None.
    """
    carriers = dates[cage_later & covered & present]
    if len(carriers):
        return None if np.isnat(carriers).any() else carriers.min()
    later = dates[cage_later]
    if not len(later) or np.isnat(later).any():
        return None
    return later.min()


# The presence verdict of one (site, sample) row for one letter, as ONE BYTE.
# Words and numbers are baseline_presence's (``EVIDENCE_CODE_WORDS``, the code
# ``assess_counts`` returns): 0 not covered, 1 absent, 2 below detection,
# 3 present.  A row costs one byte per letter instead of a Python string.
_STATUS_CODE = {word: code for code, word in enumerate(EVIDENCE_CODE_WORDS)}
_NOT_COVERED = _STATUS_CODE[EVIDENCE_NOT_COVERED]
_BELOW_DETECTION = _STATUS_CODE[EVIDENCE_BELOW_DETECTION]
_PRESENT = _STATUS_CODE[EVIDENCE_PRESENT]
# The labels that belong to a SAMPLE, not to a row: every row of one sample
# repeats them, so they are stored once per sample (``SiteEvidence``).
_SAMPLE_LABELS = ["sample_id", "subjectID", "replicate", "group", "timepoint"]


@dataclass
class SiteEvidence:
    """What the verdicts read from the cache for one MAG, kept as small numbers.

    One row = one (candidate site, sample) pair that has a cache row.  A large
    MAG has more than a hundred million such rows (tens of thousands of sites
    x thousands of samples under the cohort scope).  Kept as a table with
    text labels each row costs a few hundred bytes; here it costs 4 bytes plus
    one byte per letter that rose.

    Per row (all arrays the same length, rows SORTED BY SITE):

    * ``sample``: int32, the row's sample as a number into the per-sample arrays;
    * ``status[letter]``: uint8, the presence verdict of that letter in that
      row (``_STATUS_CODE``: 0 not covered, 1 absent, 2 below detection, 3 present).

    Per site: ``sites`` is the list of candidate sites (contig, position);
    the rows of site number ``i`` are ``site_start[i] : site_start[i + 1]``.

    Per sample (indexed by the numbers in ``sample``): ``sample_ids``,
    ``subject``, ``replicate``, ``group``, ``timepoint``, all text.

    Example: sites [(c1, 2000), (c1, 2100)], samples [m1_pre, m1_post], T rose.
    m1_pre has 40 A at both sites, m1_post has 20 A / 20 T at 2000 and no row
    at 2100 -> ``site_start`` [0, 2, 3], ``sample`` [0, 1, 0],
    ``status["T"]`` [1, 3, 1] (absent, present, absent).
    """

    sites: pd.MultiIndex
    site_start: np.ndarray
    sample: np.ndarray
    status: dict[str, np.ndarray]
    sample_ids: np.ndarray
    subject: np.ndarray
    replicate: np.ndarray
    group: np.ndarray
    timepoint: np.ndarray

    @property
    def n_rows(self) -> int:
        """Number of (site, sample) rows held."""
        return int(len(self.sample))


def _slots_in_arrival_order(site: np.ndarray, next_free: np.ndarray) -> np.ndarray:
    """Where each row of ONE stored piece goes in the final, site-sorted arrays.

    ``site`` holds the piece's site number per row (not empty); ``next_free``
    holds, per site, the next unfilled slot of that site's stretch of the
    final arrays.  Rows of the same site take consecutive slots in the order
    they stand in the piece, and ``next_free`` is moved past them IN PLACE,
    so pieces handed over in arrival order end up, within every site, in
    arrival order (what one stable sort of all rows would give).

    Example: site 0 owns slots 0-2 and site 1 slots 3-5, nothing placed yet
    (``next_free`` [0, 3]).  A piece with sites [1, 0, 1] gets slots
    [3, 0, 4] and leaves ``next_free`` at [1, 5]; the next piece, sites
    [0, 0], gets [1, 2].
    """
    # The piece's rows grouped by site, rows of one site kept in piece order.
    order = np.argsort(site, kind="stable")
    by_site = site[order]
    # Where each site's run of rows starts in that grouped order, which site
    # it is and how many rows it has.
    first = np.flatnonzero(np.r_[True, by_site[1:] != by_site[:-1]])
    run_site = by_site[first]
    run_length = np.diff(np.r_[first, len(by_site)])
    # Row number j (in grouped order) of a run that starts at `first` goes to
    # its site's next free slot + (j - first).
    slot = np.empty(len(site), dtype=np.int64)
    slot[order] = np.repeat(next_free[run_site] - first, run_length) + np.arange(
        len(by_site)
    )
    next_free[run_site] += run_length  # a site occurs once among the runs
    return slot


class SiteEvidenceGatherer:
    """Boils cache rows down to a ``SiteEvidence``, one batch at a time.

    Made for one MAG from its candidate rises (``cage_rises``): their
    (contig, position) pairs are the candidate sites, their ``allele`` values
    the letters a verdict is needed for.  ``model``, ``min_freq``, ``min_cov``
    are the presence rule (``baseline_presence.assess_counts``), applied per
    batch in ``add``.  The rule judges each row on its own reads, so judging
    batch by batch gives the same verdicts as judging all rows at once
    (pinned by ``TestGatherSiteEvidence``).

    Use: ``add`` every batch, then ``finish`` once.  In between,
    ``sites_needing_a_baseline`` says which candidate sites the files not yet
    read still have to be searched at, so the caller can read the comparison's
    later timepoint first and ask the other files for fewer sites.

    Example (cage A = m1 + m2, T rose at 2000 and at 2100): after adding the
    later timepoint's rows, where m1 has 20 A / 20 T at 2000 and everyone has
    40 A at 2100 -> ``sites_needing_a_baseline`` returns (c1, 2000) only: at
    2100 no mouse carries T, the rise is "not present later" whatever the
    earlier samples show.
    """

    def __init__(
        self, rises: pd.DataFrame, *, model: np.ndarray, min_freq: float, min_cov: int
    ):
        self._model, self._min_freq, self._min_cov = model, min_freq, min_cov
        if rises.empty:
            # No candidate, no question to ask: no site and no letter.
            self.letters: list[str] = []
            self.sites = pd.MultiIndex.from_arrays(
                [[], []], names=["contig", "position"]
            )
            self._rise_site = np.empty(0, dtype=np.int64)
            self._rise_cage: list[tuple[str, str]] = []
            self._rise_letter = np.empty(0, dtype=object)
        else:
            contig = rises["contig"].astype(str)
            position = rises["position"].astype("int64")
            self.letters = sorted(set(rises["allele"].astype(str)))
            site_frame = pd.DataFrame(
                {"contig": contig, "position": position}
            ).drop_duplicates()
            self.sites = pd.MultiIndex.from_frame(site_frame)
            # Row k of site_frame is site number k: the lookup add() uses to
            # file a cache row under its site by integer comparison.
            self._site_lookup = SiteMatcher(site_frame)
            # Per rise: its site number, its cage and its letter.  Read only by
            # sites_needing_a_baseline.
            self._rise_site = self.sites.get_indexer(
                pd.MultiIndex.from_arrays([contig, position])
            ).astype(np.int64)
            self._rise_cage = list(
                zip(rises["group"].astype(str), rises["replicate"].astype(str))
            )
            self._rise_letter = rises["allele"].astype(str).to_numpy(dtype=object)
        self._number_of: dict[str, int] = {}  # sample id -> its number
        self._labels_of: list[tuple] = []  # number -> the sample's _SAMPLE_LABELS
        self._site_parts: list[np.ndarray] = []
        self._sample_parts: list[np.ndarray] = []
        self._status_parts: dict[str, list] = {letter: [] for letter in self.letters}
        self._finished = False

    @property
    def candidate_sites(self) -> pd.DataFrame:
        """Every candidate site as a frame with ``contig`` and ``position``."""
        return self.sites.to_frame(index=False)

    def add(self, batch: pd.DataFrame) -> None:
        """Keep what the verdicts need from one frame of cache rows.

        ``batch`` (``iter_cache_views`` / ``iter_cache_batches``) has ``contig,
        position, sample_id, subjectID, replicate, group, timepoint, A, C, G,
        T``; the label columns may be text or categories (the reader's
        ``labels="category"`` form, which costs nothing per row), with the
        same result.  Rows at a site that is not a candidate are ignored.
        Samples are numbered in the order they first appear.  Raises
        ValueError when one sample id comes with two different sets of labels
        (the cache contradicts itself).

        Example: a batch with m1_post's rows at candidate sites 2000 and 2100
        and at 2150 (not a candidate) -> two rows kept; m1_post gets the next
        free sample number and its labels are stored once.
        """
        if self._finished:
            raise RuntimeError("add() after finish(): this gatherer is spent")
        if batch.empty or not len(self.sites):
            return
        # Which candidate site each row sits at (-1 = not a candidate site),
        # by integer lookup: no text is built per row.
        site_number = self._site_lookup.site_rows(
            batch["contig"], batch["position"].astype("int64").to_numpy()
        )
        keep = site_number >= 0
        if not keep.any():
            return
        if not keep.all():
            batch, site_number = batch.loc[keep], site_number[keep]

        # The sample of each row as a number; its labels are stored once.  A
        # batch holds a handful of samples (mostly one), so the labels are
        # read per sample, not per row.  The same sample id with other labels
        # would silently move a sample to another cage, group or timepoint, so
        # it stops the run.
        number_of, labels_of = self._number_of, self._labels_of
        in_batch, combinations = _label_combinations(batch, _SAMPLE_LABELS)
        sample_number = np.empty(len(combinations), dtype=np.int32)
        for k, row in enumerate(combinations):  # in order of first appearance
            known = number_of.get(row[0])
            if known is None:
                known = number_of[row[0]] = len(labels_of)
                labels_of.append(row)
            elif labels_of[known] != row:
                raise ValueError(
                    f"sample {row[0]!r} has two different sets of labels in the "
                    f"cache: {dict(zip(_SAMPLE_LABELS, labels_of[known]))} and "
                    f"{dict(zip(_SAMPLE_LABELS, row))}"
                )
            sample_number[k] = known
        self._sample_parts.append(sample_number[in_batch])
        self._site_parts.append(site_number.astype(np.int32))

        # One verdict per row and letter, from the ONE presence rule the
        # site-level analysis uses (assess_counts), kept as its one-byte code.
        counts = batch[list(BASES)].to_numpy(dtype=np.int64)
        for letter in self.letters:
            self._status_parts[letter].append(
                assess_counts(
                    counts, letter, self._model, self._min_freq, self._min_cov
                )["status_code"]
            )

    def sites_needing_a_baseline(self, later: str) -> pd.DataFrame:
        """The candidate sites the files NOT yet read must still be searched at.

        Call it when every row of the comparison's ``later`` timepoint has
        been added.  A rise whose cage has no later-timepoint mouse with the
        letter ``present`` is ``not_present_later`` (stage 2 of
        ``classify_cage_rises``) and that verdict reads no other row.  So a
        site is still needed only when

        * some rise at it has such a carrier (its baseline rows are then read
          from the other timepoints), or
        * it has no later-timepoint row at all: whether it has a row anywhere
          decides between ``not_present_later`` and the "candidate without a
          cache row" error, and only the other files can tell.

        Dropping the other sites changes no verdict (pinned by
        ``TestLaterTimepointFirst``).  Returns a frame with ``contig`` and
        ``position``.  Example: see the class docstring.
        """
        n_sites = len(self.sites)
        if not n_sites:
            return self.sites.to_frame(index=False)

        # Per sample: is it a later-timepoint sample, and of which cage.  The
        # labels are _SAMPLE_LABELS: (id, subject, replicate, group, timepoint).
        cage_number: dict[tuple[str, str], int] = {}
        cage_of_sample = np.full(len(self._labels_of), -1, dtype=np.int64)
        for k, (_, _, replicate, group, timepoint) in enumerate(self._labels_of):
            if timepoint == str(later):
                cage_of_sample[k] = cage_number.setdefault(
                    (group, replicate), len(cage_number)
                )
        n_cages = max(len(cage_number), 1)

        # The stored rows are walked ONE PIECE AT A TIME (a piece = the rows
        # one ``add`` kept, at most one batch of one sample).  A heavy MAG
        # holds hundreds of millions of later-timepoint rows here; joining
        # the pieces into 64-bit arrays first cost three times the stored
        # rows again (a worker went from 30 GB to 62 GB in a cohort run).
        # What is kept across pieces is small: one flag per site, and per
        # letter the (site, cage) pairs that carry it, as one number each
        # (site * n_cages + cage).
        has_later_row = np.zeros(n_sites, dtype=bool)
        carried_pairs: dict[str, list[np.ndarray]] = {
            letter: [] for letter in self.letters
        }
        for k, (site, sample) in enumerate(zip(self._site_parts, self._sample_parts)):
            row_cage = cage_of_sample[sample]  # -1 = not a later-timepoint row
            row_is_later = row_cage >= 0
            if not row_is_later.any():
                continue
            has_later_row[site[row_is_later]] = True
            for letter in self.letters:
                carried = row_is_later & (self._status_parts[letter][k] == _PRESENT)
                if carried.any():
                    carried_pairs[letter].append(
                        np.unique(
                            site[carried].astype(np.int64) * n_cages + row_cage[carried]
                        )
                    )

        # (a) a site without any later-timepoint row stays wanted
        needed = ~has_later_row

        # (b) a site where some rise has a carrier: the rises' own (site, cage)
        # pairs matched against the carried pairs of their letter.
        rise_cage = np.array(
            [cage_number.get(cage, -1) for cage in self._rise_cage], dtype=np.int64
        )
        for letter in self.letters:
            pairs = carried_pairs[letter]
            if not pairs:
                continue  # nobody carries this letter later: no site added
            # rises of this letter whose cage has a later-timepoint sample
            mine = np.flatnonzero((self._rise_letter == letter) & (rise_cage >= 0))
            has_carrier = np.isin(
                self._rise_site[mine] * n_cages + rise_cage[mine],
                np.unique(np.concatenate(pairs)),
            )
            needed[self._rise_site[mine[has_carrier]]] = True
        return self.sites[needed].to_frame(index=False)

    def finish(self) -> SiteEvidence:
        """Everything added so far as a ``SiteEvidence``; the gatherer is then spent.

        The stored rows are filed under their sites: a site's rows become one
        contiguous slice (``site_start``), in the order they arrived, and the
        per-row site number is dropped.  A heavy MAG holds more than a
        billion rows here, so nothing as long as all the rows is built beside
        the result (one sort of everything needed an 8-byte order number per
        row and took a worker from 23 GB to 54 GB).  Two passes over the
        stored pieces instead:

        1. count the rows of every site; the running total is where each
           site's slice starts;
        2. drop each piece's rows straight into their final slots
           (``_slots_in_arrival_order``) and release the piece.

        Example: pieces with sites [1, 0] and [0, 1], samples [5, 6] and
        [7, 8] -> counts [2, 2], ``site_start`` [0, 2, 4]; piece one goes to
        slots [2, 0], piece two to [1, 3] -> ``sample`` [6, 7, 5, 8]: site
        0's rows (6, then 7), then site 1's (5, then 8).
        """
        if self._finished:
            raise RuntimeError("finish() called twice: this gatherer is spent")
        self._finished = True
        sites, letters = self.sites, self.letters
        site_parts, sample_parts = self._site_parts, self._sample_parts
        status_parts = self._status_parts

        # Pass 1: rows per site, counted into site_start[1:], then summed up
        # in place: site_start[k] = rows of all sites before site k.
        site_start = np.zeros(len(sites) + 1, dtype=np.int64)
        per_site = site_start[1:]  # a view: no second array
        for part in site_parts:
            np.add.at(per_site, part, 1)
        np.cumsum(per_site, out=per_site)
        n_rows = int(site_start[-1])

        # Pass 2: the final arrays, filled piece by piece in arrival order.
        # Each piece is released as soon as it is placed, so the stored rows
        # shrink while the result fills up.
        sample = np.empty(n_rows, dtype=np.int32)
        status = {letter: np.empty(n_rows, dtype=np.uint8) for letter in letters}
        next_free = site_start[:-1].copy()  # per site: its next unfilled slot
        for k in range(len(site_parts)):
            slot = _slots_in_arrival_order(site_parts[k], next_free)
            site_parts[k] = None
            sample[slot] = sample_parts[k]
            sample_parts[k] = None
            for letter in letters:
                status[letter][slot] = status_parts[letter][k]
                status_parts[letter][k] = None
        site_parts.clear()
        sample_parts.clear()
        status_parts.clear()

        labels_of = self._labels_of

        def per_sample(k: int) -> np.ndarray:
            return np.array([row[k] for row in labels_of], dtype=object)

        return SiteEvidence(
            sites=sites,
            site_start=site_start,
            sample=sample,
            status=status,
            sample_ids=per_sample(0),
            subject=per_sample(1),
            replicate=per_sample(2),
            group=per_sample(3),
            timepoint=per_sample(4),
        )


def classify_cage_rises(
    rises: pd.DataFrame,
    evidence: SiteEvidence,
    sheet: pd.DataFrame,
    *,
    mag_id: str,
    tps: Timepoints,
    scope: str,
    window_bp: int,
    max_neighbours: int,
    strain_gate: str,
    min_determined_carriers: int,
    turnover: pd.DataFrame | None,
    pre_treatment=None,
) -> pd.DataFrame:
    """Phase 2's three questions, asked of every candidate rise with the CAGE as the unit.

    For each row of ``rises`` (one MAG; Task 1's ``cage_rises``) the cache rows
    of that site for EVERY loaded sample (under the cohort scope every
    timepoint of the run, otherwise the comparison's two) are judged in this
    fixed order.  The rows arrive as ``evidence`` (a ``SiteEvidenceGatherer``
    made for these same ``rises``): compact, with the presence verdicts
    already in it.  The evidence may lack the rows a verdict never reads (see
    ``SiteEvidenceGatherer.sites_needing_a_baseline``).

    1. **presence verdicts** (``baseline_presence.assess_counts``, applied by
       ``SiteEvidenceGatherer.add``): per sample, ``present`` /
       ``below_detection`` / ``absent`` / ``not_covered`` for the rising
       letter, with the bar (the null model), ``min_freq`` and ``min_cov``;
    2. **carriers**: the cage's later-timepoint mice with the letter
       ``present``.  None -> ``not_present_later`` (a cage-average tick with no
       mouse clearing the bar is noise);
    3. **baseline** (``baseline_presence.baseline_rows`` with ``scope``):
       ``individual`` = the carriers' own earlier samples, ``own_group`` = the
       cage's group's earlier samples, ``comparison`` = both groups' earlier
       samples, ``cohort`` = every sample dated before the first carrier
       (``baseline_cutoff``).  No covered baseline sample ->
       ``baseline_not_covered``; any ``present`` -> ``standing_variation``; any
       ``below_detection`` -> ``de_novo_below_detection``; else ``de_novo``.
       With ``pre_treatment`` (the timepoints sampled before treatment began;
       None = no split) "any ``present``" is split by who carries the letter:
       a baseline sample at a pre-treatment timepoint ->
       ``standing_variation``; only baseline samples at other timepoints ->
       ``first_seen_after_treatment_began``
       (``de_novo_rules.carried_allele_origin``, the same rule the site-level
       command uses);
    4. **blocks** (``de_novo_rules.assign_blocks``) over the de novo rows of
       one cage (``rose_in`` = the cage): neighbours within ``window_bp`` on a
       contig, more than ``max_neighbours`` of them -> ``block_event`` with a
       ``block_id``.  Two cages never cluster together;
    5. **strain gate** on the two de novo flavours only:
       ``carrier`` asks ``de_novo_rules.carrier_strain_verdicts`` about the
       cage's carriers for the period ``{earlier}_{later}`` in ``turnover``
       (this MAG's ``{mag}_strain_turnover.tsv``; None = no table):
       ``new_strain_carriers`` -> ``new_strain``, undetermined ->
       ``strain_undetermined``, same strain -> kept.  ``none`` skips the gate.
       ``group`` / ``both`` are refused: a cage has no group vote.

    ``sheet`` supplies ``collection_date`` by ``sample_id``; without dates the
    cohort baseline is the comparison's earlier timepoint (``baseline_rows``).

    Returns ``rises``' columns plus ``VERDICT_COLUMNS``, same row order.
    Which rows count as events is ``is_event``'s decision, not this one's
    (``first_seen_after_treatment_began`` never does, and neither the cluster
    rule nor the strain gate touches it: both act on the two de novo origins).

    Example (cohort, min_cov 5, bar 3 at 40x): cage A = m1 + m2, candidate T
    at 3000; every earlier sample has 40 A and 0 T, m1's later sample 20 A /
    20 T -> carriers "m1", 4 covered baseline samples, none present ->
    ``de_novo``; add 6 T in another group's earlier sample -> ``standing_variation``;
    add a second de novo rise in cage A at 3300 -> both ``block_event``.
    """
    if scope not in BASELINE_SCOPES:
        raise ValueError(
            f"baseline scope must be one of {BASELINE_SCOPES}, got {scope!r}"
        )
    if strain_gate not in STRAIN_GATES:
        raise ValueError(
            f"strain_gate must be one of {STRAIN_GATES} for the gene-level analysis "
            f"(a cage has no group vote), got {strain_gate!r}"
        )
    out_columns = list(rises.columns) + VERDICT_COLUMNS
    if rises.empty:
        return pd.DataFrame(columns=out_columns)

    # --- what every verdict is read from.  The presence rule already ran once
    # per letter over every row (SiteEvidenceGatherer.add), so a candidate is a
    # slice of small arrays plus a few lookups.  Everything that belongs to a
    # SAMPLE (mouse, cage, group, timepoint, collection date) is looked up by
    # the row's sample number; dates come from the sheet by sample id (the
    # cohort baseline is cut by date).
    meta = sheet.set_index(sheet["sample_id"].astype(str))
    dated = (
        pd.to_datetime(meta["collection_date"], format="%Y-%m-%d", errors="coerce")
        if "collection_date" in meta.columns
        else pd.Series(pd.NaT, index=meta.index)
    )
    sample_date = dated.reindex(evidence.sample_ids).to_numpy(dtype="datetime64[ns]")
    sample_is_later = evidence.timepoint == str(tps.later)
    sample_is_earlier = evidence.timepoint == str(tps.earlier)
    # Which samples were taken before treatment began (labels compared as
    # text, like every other label here).  Only read when the split is on.
    sample_is_pre_treatment = (
        np.isin(evidence.timepoint, [str(t) for t in pre_treatment])
        if pre_treatment is not None
        else None
    )
    site_number = {key: i for i, key in enumerate(evidence.sites)}
    # Per cage: which samples are that cage's later-timepoint samples.  Asked
    # once per cage instead of once per candidate.
    cage_later_samples: dict[tuple[str, str], np.ndarray] = {}

    # --- stages 1-3, one candidate at a time over the arrays.  The baseline
    # selection mirrors baseline_presence.baseline_rows / baseline_cutoff word
    # for word (the unit test TestClassifyInBulk pins the two against each
    # other on random sites), so the cage-level and site-level analyses can
    # never disagree on what "absent at baseline" means.
    records = []
    for rise in rises.itertuples(index=False):
        key = (str(rise.contig), int(rise.position))
        g, r, letter = str(rise.group), str(rise.replicate), str(rise.allele)
        rec = {
            "carriers": "",
            "n_carriers": 0,
            "carrier_strain_status": "",
            "n_carriers_determined": 0,
            "n_carriers_strain_changed": 0,
            "n_baseline_samples_covered": 0,
            "n_baseline_samples_present": 0,
        }
        number = site_number.get(key)
        if number is None or letter not in evidence.status:
            # The evidence must be gathered from the very rises classified here.
            raise ValueError(
                f"{mag_id} {key[0]}:{key[1]} {letter}: the evidence was gathered "
                f"for other candidate rises (site or letter missing)"
            )
        lo, hi = evidence.site_start[number], evidence.site_start[number + 1]
        if lo == hi:
            # A candidate with no cache row anywhere is a contract violation:
            # the candidate list was derived from this very cache.
            raise ValueError(
                f"{mag_id} {key[0]}:{key[1]}: candidate rise but no cache row at the site"
            )
        # The site's rows: their samples and the letter's verdict in each.
        samples = evidence.sample[lo:hi]
        code = evidence.status[letter][lo:hi]
        present = code == _PRESENT
        has_verdict = code != _NOT_COVERED  # covered deeply enough to be judged
        # stage 2: the cage's later-timepoint mice that carry the letter.
        cage = cage_later_samples.get((g, r))
        if cage is None:
            cage = sample_is_later & (evidence.group == g) & (evidence.replicate == r)
            cage_later_samples[(g, r)] = cage
        cage_later = cage[samples]
        subject = evidence.subject[samples]
        carriers = np.unique(subject[cage_later & present])
        rec["carriers"] = ",".join(carriers.tolist())
        rec["n_carriers"] = int(len(carriers))
        if not len(carriers):
            rec["origin"] = ORIGIN_NOT_PRESENT_LATER
            records.append(rec)
            continue
        # stage 3: which of the site's rows are the baseline (baseline_rows):
        if scope == "individual":
            base = sample_is_earlier[samples] & np.isin(subject, carriers)
        elif scope == "own_group":
            base = sample_is_earlier[samples] & (evidence.group[samples] == g)
        elif scope == "comparison":
            base = sample_is_earlier[samples]
        else:  # cohort: every row dated before the cutoff (baseline_cutoff);
            # an undated sheet narrows to the earlier timepoint, as baseline_rows does.
            dates = sample_date[samples]
            cutoff = _cohort_cutoff(dates, cage_later, has_verdict, present)
            if cutoff is not None and not np.isnat(dates).any():
                base = dates < cutoff
            else:
                base = sample_is_earlier[samples]
        covered = base & has_verdict
        rec["n_baseline_samples_covered"] = int(covered.sum())
        rec["n_baseline_samples_present"] = int((covered & present).sum())
        if not covered.any():
            rec["origin"] = ORIGIN_BASELINE_NOT_COVERED
        elif (covered & present).any():
            # Some covered baseline sample carries the letter.  Without the
            # split that is standing variation; with it, standing variation
            # needs one of the carrying samples to be a pre-treatment one.
            rec["origin"] = (
                ORIGIN_STANDING
                if sample_is_pre_treatment is None
                else carried_allele_origin(
                    bool((covered & present & sample_is_pre_treatment[samples]).any())
                )
            )
        elif (covered & (code == _BELOW_DETECTION)).any():
            rec["origin"] = ORIGIN_DE_NOVO_BELOW_DETECTION
        else:
            rec["origin"] = ORIGIN_DE_NOVO
        records.append(rec)

    out = pd.concat([rises.reset_index(drop=True), pd.DataFrame(records)], axis=1)

    # --- stage 4: blocks within a cage.  assign_blocks clusters by rose_in,
    # so the cage key keeps two cages' rises apart even at the same positions.
    alleles = out[["contig", "position", "allele", "origin"]].copy()
    alleles["mag_id"] = mag_id
    alleles["rose_in"] = [
        _cage_key(g, r)
        for g, r in zip(out["group"].astype(str), out["replicate"].astype(str))
    ]
    blocked = assign_blocks(alleles, window_bp, max_neighbours)
    out["origin"] = blocked["origin"].to_numpy()
    out["block_id"] = blocked["block_id"].to_numpy()
    out["n_de_novo_neighbours"] = blocked["n_de_novo_neighbours"].to_numpy()

    # --- stage 5: the carrier gate, de novo rows only, after the blocks.
    if strain_gate == "carrier":
        period = f"{tps.earlier}_{tps.later}"
        gated = out.index[out["origin"].isin(DE_NOVO_ORIGINS)]
        for i in gated:
            mice = [m for m in str(out.at[i, "carriers"]).split(",") if m]
            if turnover is None:
                status, n_det, n_chg = CARRIER_UNDETERMINED, 0, 0
            else:
                status, n_det, n_chg = carrier_strain_verdicts(
                    mice, turnover, period, min_determined_carriers
                )
            out.at[i, "carrier_strain_status"] = status
            out.at[i, "n_carriers_determined"] = n_det
            out.at[i, "n_carriers_strain_changed"] = n_chg
            if status == CARRIER_NEW_STRAIN:
                out.at[i, "origin"] = ORIGIN_NEW_STRAIN
            elif status == CARRIER_UNDETERMINED:
                out.at[i, "origin"] = CARRIER_UNDETERMINED
    return out[out_columns]


def is_event(origin: pd.Series, block_rule: str) -> pd.Series:
    """Which origins count as a de novo event for the gene tables.

    ``de_novo`` and ``de_novo_below_detection`` always; ``block_event`` only
    under ``block_rule == "once"`` (one event per block; ``exclude``, the
    default, drops blocks as Phase 2 does).  Nothing else ever counts:
    ``first_seen_after_treatment_began`` is a reported label only (design
    D12), so the gene and cage counts and both tests are the same with and
    without ``--pre_treatment_timepoints``.

    Example: origins [de_novo, block_event, standing_variation] -> exclude:
    [True, False, False]; once: [True, True, False].
    """
    if block_rule not in BLOCK_RULES:
        raise ValueError(f"block_rule must be one of {BLOCK_RULES}, got {block_rule!r}")
    counted = set(DE_NOVO_ORIGINS) | ({BLOCK_EVENT} if block_rule == "once" else set())
    return origin.isin(counted)


# ---------------------------------------------------------------------------
# Task 3: gene tables
# ---------------------------------------------------------------------------

GENE_CAGE_COLUMNS = [
    "mag_id",
    "gene_id",
    "contig",
    "group",
    "replicate",
    "n_de_novo",
    # of the counted events, those worded exactly "de_novo"; reported only
    "n_de_novo_strict",
    "n_block_excluded",
    "covered_bp",
    "gene_length",
    "covered_fraction",
    "entered",
    "rate",
]
CAGE_TOTAL_COLUMNS = [
    "mag_id",
    "group",
    "replicate",
    "n_de_novo_total",
    "covered_bp_total",
]


def one_row_per_named_gene(events: pd.DataFrame) -> pd.DataFrame:
    """Each event once per gene it sits in; an event between genes drops out.

    The profiles name a position inside two overlapping genes with both ids
    joined by a comma (``profile_mags.lookup_gene``).  Splitting the
    id gives such an event one row per gene, the same reading the gene scores
    use (``gene_scores.py`` splits and explodes the same column).

    Worked example (``gene_id`` must hold text, ``""`` for "between genes"):

        position  gene_id         becomes
        150       "g1"            one row:  g1
        390       "g2,g1"         two rows: g2 and g1
        1100      ""              no row
    """
    per_gene = events.assign(gene_id=events["gene_id"].str.split(",")).explode(
        "gene_id"
    )
    return per_gene[per_gene["gene_id"] != ""]


def gene_tables(
    events: pd.DataFrame,
    readable: dict[tuple[str, str], dict[str, np.ndarray]],
    genes: pd.DataFrame,
    cages: pd.DataFrame,
    *,
    mag_id: str,
    block_rule: str,
    min_gene_covered_fraction: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The two tables the tests read: one row per gene x cage, one row per cage.

    ``events`` is Task 2's classified rise table; ``is_event`` with
    ``block_rule`` decides which rows count.  ``readable`` is
    ``CoverageMask.readable``; ``genes`` is ``load_genes``; ``cages`` lists
    the comparison's (group, replicate) pairs so a cage with nothing readable
    still gets its zero rows.

    Gene x cage: ``n_de_novo`` (counted events in the gene),
    ``n_de_novo_strict`` (how many of those are worded exactly ``de_novo``; see
    "The strict count" below), ``n_block_excluded``
    (block rows dropped by ``block_rule: exclude``), ``covered_bp`` (readable bases inside the
    gene; the denominator, decision 7), ``gene_length``, ``covered_fraction =
    covered_bp / gene_length``, ``entered`` (``covered_bp > 0`` and the
    fraction at least ``min_gene_covered_fraction``, decision 5) and ``rate =
    n_de_novo / covered_bp`` (NaN when not entered).  A cage that does not
    enter for a gene reports ``covered_bp 0`` and ``n_de_novo 0`` so the tests
    never see it, while ``covered_fraction`` keeps the real number.

    The strict count.  ``n_de_novo`` counts two words: ``de_novo`` (no covered
    earlier sample holds a single read of the allele) and
    ``de_novo_below_detection`` (some earlier sample holds a read or more,
    under the detection bar).  ``n_de_novo_strict`` is the part of
    ``n_de_novo`` that carries the first word.  It is reported so a reader can
    see how much of a gene's count rests on the stricter evidence; the rate,
    the cage total and both tests keep using ``n_de_novo``.  Why it matters:
    the more earlier samples are searched, the likelier one stray read turns
    up, so in a large cohort most counted events can carry the weaker word.
    Example: a gene with events at 150 (``de_novo``) and 160
    (``de_novo_below_detection``) in one cage has ``n_de_novo`` 2 and
    ``n_de_novo_strict`` 1.  A block row counted under ``block_rule: once`` is
    worded ``block_event``, so it is in ``n_de_novo`` and never in the strict
    count.  A cage that does not enter reports 0, as for ``n_de_novo``; an
    event inside two overlapping genes is strict for each of them.

    Cage: ``n_de_novo_total`` = every counted event of the cage, inside a gene
    or not (an intergenic event is part of the genome's rate), and
    ``covered_bp_total``.

    An event whose ``gene_id`` is not in ``genes`` raises.

    Overlapping genes (ruling 2026-11-24).  A position inside two genes
    carries both ids joined by a comma, and an event there counts for EACH
    gene it names (``one_row_per_named_gene``), while the cage total still
    counts it once.  So the genes' counts can sum to more than the cage
    total.  Example: g1 100..399 and g2 380..699 share 380..399; events at
    150 (g1), 390 ("g2,g1") and 500 (g2) give g1 2, g2 2, cage total 3.  An
    excluded block is reported for each gene the same way.  Each name of a
    two-gene id must be in ``genes``.

    No synonymous / nonsynonymous split (decision 4, deferred 2026-11-03): a
    class computed against the assembly's codon is wrong wherever the
    population differs from the reference, which with an unrelated catalog
    genome is at every fixed difference.  When the split returns it must be
    computed against the baseline codon, the way dN/dS reconstructs its
    ancestral sequence, as extra columns that leave ``n_de_novo`` untouched.

    Worked example (the unit test ``TestGeneTables``).  One 1,200 bp contig
    with three genes: g1 100..399 (+), g2 400..699 (-), g3 700..999 (+).
    Three cages: treatment A and B, control C.  Readable: A all 1,200 bases,
    B bases 0..599 only, C all 1,200.  Counted events: A at 150 and 160 (both
    in g1) and at 1,100 (between genes); B at 450 (in g2).  C caught nothing.

    Gene x cage rows (9 in all; the zero rows are kept):

        gene  cage  n_de_novo  covered_bp  fraction  entered  rate
        g1    A     2          300         1.00      True     2/300
        g2    A     0          300         1.00      True     0
        g2    B     1          200         0.67      True     1/200
        g3    B     0          0           0.00      False    NaN
        g1    C     0          300         1.00      True     0

    With ``min_gene_covered_fraction`` 0.8 the g2/B row no longer enters:
    ``entered`` False, ``covered_bp`` 0, ``n_de_novo`` 0, rate NaN, while
    ``covered_fraction`` still reads 0.67.

    Cage rows: A 3 events over 1,200 bases (the intergenic one counts), B 1
    over 600, C 0 over 1,200.  These are Test A's "fair share" numbers: cage
    A caught 3 in 1,200 bases, so a 300-base gene deserves 0.75 by chance.
    """
    if not 0.0 <= min_gene_covered_fraction <= 1.0:
        raise ValueError(
            f"min_gene_covered_fraction must be within [0, 1], got {min_gene_covered_fraction}"
        )
    gene_index = genes.set_index(genes["gene_id"].astype(str))
    cage_keys = [(str(g), str(r)) for g, r in zip(cages["group"], cages["replicate"])]

    # --- readable bases per gene and per cage; cages absent from the mask
    # (no paired sample at all) get zeros.
    known = {k: readable[k] for k in cage_keys if k in readable}
    by_gene = (
        covered_bp_by_gene(known, genes).set_index(["group", "replicate", "gene_id"])[
            "covered_bp"
        ]
        if known
        else pd.Series(dtype="int64")
    )
    totals_bp = (
        covered_bp_total(known).set_index(["group", "replicate"])["covered_bp_total"]
        if known
        else pd.Series(dtype="int64")
    )

    # --- the counted events, each placed in its gene (or none).
    ev = (
        events.copy()
        if len(events)
        else pd.DataFrame(
            columns=["origin", "gene_id", "group", "replicate", "position"]
        )
    )
    for col in ("gene_id", "group", "replicate"):
        ev[col] = ev[col].fillna("").astype(str) if col in ev.columns else ""
    counted = ev[is_event(ev["origin"], block_rule)].copy()
    excluded_blocks = ev[
        (ev["origin"] == BLOCK_EVENT) & ~is_event(ev["origin"], block_rule)
    ]
    # One row per event and gene it sits in.  An event inside two overlapping
    # genes ("g2,g1") becomes two rows and so counts for each gene: each gene's
    # covered_bp already includes the shared bases, so its count must too.
    counted_per_gene = one_row_per_named_gene(counted)
    # An event naming a gene the gene file does not know is a contract
    # violation (the gene ids come from the same Prodigal file), never a
    # silent zero.  Each name of a two-gene id is checked on its own.
    unknown = counted_per_gene[~counted_per_gene["gene_id"].isin(gene_index.index)]
    if len(unknown):
        e = unknown.iloc[0]
        raise ValueError(
            f"event at {e.position} names gene {e.gene_id!r}, not in the gene file"
        )
    cage_and_gene = ["group", "replicate", "gene_id"]
    n_by_gene = counted_per_gene.groupby(cage_and_gene).size()
    # The strict part of the same rows: the counted events whose word is
    # exactly "de_novo".  Taken from counted_per_gene, so it can never exceed
    # n_by_gene and it follows the same two-gene rule.
    strict_by_gene = (
        counted_per_gene[counted_per_gene["origin"] == ORIGIN_DE_NOVO]
        .groupby(cage_and_gene)
        .size()
    )
    blocks_by_gene = (
        one_row_per_named_gene(excluded_blocks).groupby(cage_and_gene).size()
    )

    # --- gene x cage rows.
    records = []
    for group, replicate in cage_keys:
        for gene in genes.itertuples(index=False):
            gid = str(gene.gene_id)
            length = int(gene.end) - int(gene.start) + 1
            covered = int(by_gene.get((group, replicate, gid), 0))
            fraction = covered / length if length else 0.0
            entered = covered > 0 and fraction >= min_gene_covered_fraction
            n = int(n_by_gene.get((group, replicate, gid), 0)) if entered else 0
            records.append(
                {
                    "mag_id": mag_id,
                    "gene_id": gid,
                    "contig": str(gene.contig),
                    "group": group,
                    "replicate": replicate,
                    "n_de_novo": n,
                    # zero when the cage did not enter, like n_de_novo
                    "n_de_novo_strict": (
                        int(strict_by_gene.get((group, replicate, gid), 0))
                        if entered
                        else 0
                    ),
                    "n_block_excluded": int(
                        blocks_by_gene.get((group, replicate, gid), 0)
                    ),
                    "covered_bp": covered if entered else 0,
                    "gene_length": length,
                    "covered_fraction": fraction,
                    "entered": bool(entered),
                    "rate": (n / covered) if entered else np.nan,
                }
            )
    gene_cage = pd.DataFrame(records, columns=GENE_CAGE_COLUMNS)

    # --- cage totals: every counted event (intergenic included) over every readable base.
    totals = pd.DataFrame(
        [
            {
                "mag_id": mag_id,
                "group": group,
                "replicate": replicate,
                "n_de_novo_total": int(
                    (
                        (counted["group"] == group)
                        & (counted["replicate"] == replicate)
                    ).sum()
                ),
                "covered_bp_total": int(totals_bp.get((group, replicate), 0)),
            }
            for group, replicate in cage_keys
        ],
        columns=CAGE_TOTAL_COLUMNS,
    )
    return gene_cage, totals


# ---------------------------------------------------------------------------
# Task 6: the command line (one comparison, every MAG of it)
# ---------------------------------------------------------------------------

MEAN_CHANGE_SUFFIX = "_allele_frequency_changes_mean.parquet"


def _mags_in(allele_analysis_dir: str) -> list[str]:
    """Every MAG with a mean-change table in the comparison's allele-analysis folder."""
    paths = glob.glob(os.path.join(allele_analysis_dir, f"*{MEAN_CHANGE_SUFFIX}"))
    mags = sorted(os.path.basename(p)[: -len(MEAN_CHANGE_SUFFIX)] for p in paths)
    if not mags:
        raise ValueError(
            f"no *{MEAN_CHANGE_SUFFIX} in {allele_analysis_dir}: nothing to count"
        )
    return mags


def _per_mag_paths(output_dir: str, mag_id: str) -> dict[str, str]:
    return {
        kind: os.path.join(output_dir, f"{mag_id}_gene_de_novo_{kind}.tsv")
        for kind in ("events", "genes", "cages")
    }


def _read_turnover(turnover_dir: str, mag_id: str) -> pd.DataFrame | None:
    """This MAG's per-mouse strain verdicts, or None (then every event is undetermined)."""
    path = os.path.join(turnover_dir, f"{mag_id}_strain_turnover.tsv")
    if not os.path.exists(path):
        logger.warning(
            f"{mag_id}: no turnover table at {path}; every de novo event of this "
            f"MAG is strain_undetermined and not counted"
        )
        return None
    return pd.read_csv(path, sep="\t", dtype=str)


def _count_one_mag(job: dict) -> tuple[str, pd.DataFrame, pd.DataFrame, dict]:
    """Worker: one MAG from its mean-change table and cache to its three files.

    ``job`` carries the MAG id, its genes and contig lengths, the paths, the
    comparison and every knob (see ``hunt_the_hot_genes``).  Steps: candidate
    rises -> ONE streamed pass over each cache file that feeds both the
    readable bases per cage (every position of the paired samples) and the
    candidates' rows for every loaded sample, kept as a few bytes per row
    (``SiteEvidenceGatherer``) -> verdicts -> gene x cage and cage tables ->
    written.  Returns the two tables for the tests plus the origin tally for
    the log.

    The files are read in this order: the comparison's LATER timepoint, its
    earlier one, then every other timepoint.  After the later one the
    gatherer names the sites that still need a baseline
    (``sites_needing_a_baseline``); the remaining files are searched at those
    sites only.  Every file named in ``job["timepoints"]`` is opened even when
    no site is left, so a missing cache still stops the run.
    """
    mag_id = job["mag_id"]
    tps: Timepoints = job["tps"]
    earlier, later = str(tps.earlier), str(tps.later)
    # Only the rows with a rise are ever held (read_cage_rises): the table
    # itself is tens of millions of rows for a heavy MAG.
    rises = read_cage_rises(job["mean_change_path"], job["groups"])

    # Readable bases: one bit per position per cage and timepoint, from the
    # paired mice only (decision 7), at the comparison's two timepoints.
    mask = CoverageMask(job["contig_lengths"], job["min_cov"])
    # Both readings ask for the labels in compact form (names once, a small
    # number per row): every row of the genome goes through them.
    coverage_reading = {
        "sample_ids": job["paired_sample_ids"],
        "columns": ["total_coverage", "group", "replicate"],
        "labels": "category",
    }
    # The candidates' rows for every loaded sample: each batch is boiled down
    # to a few bytes per row and dropped, so a MAG with a hundred million
    # (site, sample) rows stays in a few GB.
    gatherer = SiteEvidenceGatherer(
        rises, model=job["model"], min_freq=job["min_freq"], min_cov=job["min_cov"]
    )
    # Without a rise there is no candidate question: only the comparison's two
    # files are read, for the readable bases.
    candidate_timepoints = [] if rises.empty else [str(tp) for tp in job["timepoints"]]
    wanted_sites = gatherer.candidate_sites  # shrinks after the later timepoint
    read_order = [later, earlier] + [
        tp for tp in candidate_timepoints if tp not in (earlier, later)
    ]
    for tp in read_order:
        readings = {}
        if tp in (earlier, later):
            readings["coverage"] = coverage_reading
        if tp in candidate_timepoints:
            readings["candidates"] = {
                "sites": wanted_sites,
                "sample_ids": job["loaded_sample_ids"],
                # the four read counts (the presence rule sums them itself)
                # and the three labels the cache carries per sample
                "columns": ["A", "C", "G", "T", "subjectID", "replicate", "group"],
                "labels": "category",
            }
        # One pass serves both readings; a file with no site left to search is
        # opened (it must exist) but its rows are not read.
        for got in iter_cache_views(job["cache_dir"], mag_id, tp, readings):
            if "coverage" in got:
                mask.add(got["coverage"])
            if "candidates" in got:
                gatherer.add(got["candidates"])
        if tp == later:
            # Every later-timepoint row is in: a site where no rise has a
            # carrier needs nothing from the files still to come.
            wanted_sites = gatherer.sites_needing_a_baseline(later)
    readable = mask.readable(tps.earlier, tps.later)

    if rises.empty:
        events = pd.DataFrame(columns=EVENT_COLUMNS)
    else:
        evidence = gatherer.finish()
        turnover = (
            _read_turnover(job["turnover_dir"], mag_id)
            if job["strain_gate"] == "carrier"
            else None
        )
        events = classify_cage_rises(
            rises,
            evidence,
            job["sheet"],
            mag_id=mag_id,
            tps=tps,
            scope=job["baseline_scope"],
            window_bp=job["cluster_window_bp"],
            max_neighbours=job["max_de_novo_neighbours"],
            strain_gate=job["strain_gate"],
            min_determined_carriers=job["min_determined_carriers"],
            turnover=turnover,
            pre_treatment=job["pre_treatment"],
        )
    gene_cage, totals = gene_tables(
        events,
        readable,
        job["genes"],
        job["cages"],
        mag_id=mag_id,
        block_rule=job["block_rule"],
        min_gene_covered_fraction=job["min_gene_covered_fraction"],
    )
    paths = _per_mag_paths(job["output_dir"], mag_id)
    events[EVENT_COLUMNS].to_csv(paths["events"], sep="\t", index=False)
    gene_cage.to_csv(paths["genes"], sep="\t", index=False)
    totals.to_csv(paths["cages"], sep="\t", index=False)
    tally = events["origin"].value_counts().to_dict() if len(events) else {}
    return mag_id, gene_cage, totals, tally


def hunt_the_hot_genes(args: argparse.Namespace) -> int:
    """Orchestrator: one comparison -> per-MAG tables -> one tests table.

    1. The sample sheet: the comparison's samples (both groups, both
       timepoints) decide the cages and, through ``paired_samples``, the
       denominators; under the cohort scope every sample of the sheet is
       loaded as potential baseline, and its dates must be all-or-nothing
       (a partly dated sheet is an error, an undated one narrows the baseline
       to the earlier timepoint with a warning), as in baseline presence.
    2. Genes and contig lengths once (``load_genes``,
       ``build_contig_length_index``), split per MAG through the MAG mapping.
    3. One worker per MAG (``_count_one_mag``), the MAGs being every
       mean-change table in ``--allele_analysis_dir``.
    4. ``poisson_rate_tests.test_every_gene`` over every MAG's tables ->
       ``gene_de_novo_tests_{comparison}.tsv`` (one row per MAG x gene).
    """
    earlier, later, group_a, group_b = parse_comparison(args.comparison)
    tps = Timepoints(earlier, later)
    groups = (group_a, group_b)
    os.makedirs(args.output_dir, exist_ok=True)

    # ---- 1. the sheet
    meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
    if "replicate" not in meta.columns:
        meta["replicate"] = meta["subjectID"]  # same default as mag_metadata.py
    for col in META_OPTIONAL:
        if col not in meta.columns:
            meta[col] = np.nan
    validate_collection_dates(meta)
    in_comparison = meta["group"].isin(groups) & meta["time"].isin((earlier, later))
    comparison_meta = meta[in_comparison]
    if comparison_meta.empty:
        raise ValueError(
            f"no samples in {args.metadata} for groups {groups} at {earlier}/{later}"
        )
    for g in groups:
        if not (comparison_meta["group"] == g).any():
            raise ValueError(
                f"group {g!r} has no sample at {earlier}/{later} in {args.metadata}"
            )
    paired = paired_samples(comparison_meta, earlier, later)
    if paired.empty:
        raise ValueError(
            f"no mouse of groups {groups} is sampled at both {earlier} and {later}: "
            f"nothing was searched for a rise (check subjectID spelling)"
        )
    cages = (
        comparison_meta[["group", "replicate"]]
        .drop_duplicates()
        .sort_values(["group", "replicate"])
        .reset_index(drop=True)
    )
    logger.info(
        f"{len(paired)} paired samples ({paired['subjectID'].nunique()} mice) over "
        f"{len(cages)} cages: "
        + ", ".join(f"{g}={int((cages['group'] == g).sum())}" for g in groups)
    )
    # Which samples and timepoints the verdicts read: the comparison's own,
    # plus every other sample of the sheet under a DATED cohort scope.
    loaded = comparison_meta
    timepoints = [earlier, later]
    sheet_dated = False  # asked under the cohort scope only (below)
    if args.baseline_scope == "cohort":
        dated = meta["collection_date"].notna() & (
            meta["collection_date"].astype(str).str.strip() != ""
        )
        sheet_dated = bool(dated.all())
        if dated.any() and not dated.all():
            missing = sorted(meta.loc[~dated, "sample_id"])
            raise ValueError(
                f"--baseline_scope cohort needs a collection_date (YYYY-MM-DD) for "
                f"every sample or for none; {len(missing)} of {len(meta)} are blank: "
                f"{missing}"
            )
        if dated.all():
            # Who may testify: a sample outside the comparison is read only
            # when its timepoint and its group are in the two lists the
            # workflow built caches for (no list = no restriction; the same
            # filter as alleleflux-baseline-presence).  The comparison's own
            # samples are always read.
            read = cohort_witness_rows(
                meta, in_comparison, args.witness_timepoints, args.witness_groups
            )
            if not read.all():
                left_out = meta[~read]
                logger.info(
                    f"cohort scope: {len(left_out)} sample(s) of the sheet not read "
                    f"as baseline witnesses (timepoint outside --witness_timepoints "
                    f"{args.witness_timepoints} or group outside --witness_groups "
                    f"{args.witness_groups}): groups "
                    f"{sorted(left_out['group'].unique())}, timepoints "
                    f"{sorted(left_out['time'].unique())}"
                )
            loaded = meta[read]
            # Every one of these timepoints must have a cache file per MAG
            # (cache_io raises on a missing one); a zero-row file is a
            # timepoint with no QC-passing sample of that MAG.
            timepoints = list(dict.fromkeys(loaded["time"]))
            logger.info(
                f"cohort scope: {len(loaded) - len(comparison_meta)} samples outside "
                f"the comparison loaded as potential baseline (timepoints {timepoints})"
            )
        else:
            logger.warning(
                f"cohort scope: no collection_date in the metadata, so the baseline "
                f"is the comparison's earlier timepoint {earlier!r} only (as under "
                f"--baseline_scope comparison).  Add a collection_date column to "
                f"use the full cohort."
            )
    # Which of the timepoints read were sampled before treatment began (None =
    # flag not given = no split); the same check as alleleflux-baseline-presence,
    # made before any table is read or written.
    pre_treatment = checked_pre_treatment_timepoints(
        args.pre_treatment_timepoints, args.baseline_scope, sheet_dated, timepoints
    )
    if pre_treatment is not None:
        on_treatment = sorted(set(timepoints) - set(pre_treatment))
        logger.info(
            f"pre-treatment timepoint(s) {pre_treatment}: "
            f"{int(loaded['time'].isin(pre_treatment).sum())} of {len(loaded)} samples "
            f"read; a witness at {on_treatment} counts as sampled after treatment began"
        )

    # ---- 2. genes and contig lengths, once, then per MAG
    genes = load_genes(args.prodigal_fasta)
    mapping = pd.read_csv(args.mag_mapping, sep="\t", dtype=str)
    contig_lengths = build_contig_length_index(args.fasta, args.mag_mapping)
    contigs_of = mapping.groupby("mag_id")["contig_id"].apply(list).to_dict()
    mags = _mags_in(args.allele_analysis_dir)
    logger.info(
        f"{len(mags)} MAGs with a mean-change table in {args.allele_analysis_dir}; "
        f"{len(genes)} genes in {args.prodigal_fasta}"
    )
    model = build_error_model(min_base_quality=args.min_base_quality, fdr=args.fdr)
    jobs = []
    for mag_id in mags:
        contigs = contigs_of.get(mag_id)
        if not contigs:
            raise ValueError(f"MAG {mag_id} has no contig in {args.mag_mapping}")
        missing = [c for c in contigs if c not in contig_lengths]
        if missing:
            raise ValueError(
                f"MAG {mag_id}: contig(s) {missing[:5]} not in {args.fasta}"
            )
        jobs.append(
            {
                "mag_id": mag_id,
                "mean_change_path": os.path.join(
                    args.allele_analysis_dir, f"{mag_id}{MEAN_CHANGE_SUFFIX}"
                ),
                "genes": genes[genes["contig"].isin(contigs)].reset_index(drop=True),
                "contig_lengths": {c: contig_lengths[c] for c in contigs},
                "cages": cages,
                "sheet": meta,
                "groups": groups,
                "tps": tps,
                "timepoints": timepoints,
                "paired_sample_ids": list(paired["sample_id"]),
                "loaded_sample_ids": list(loaded["sample_id"]),
                "cache_dir": args.cache_dir,
                "turnover_dir": args.turnover_dir,
                "output_dir": args.output_dir,
                "model": model,
                "min_cov": args.min_cov,
                "min_freq": args.min_freq,
                "baseline_scope": args.baseline_scope,
                # None unless --pre_treatment_timepoints was given (dated
                # cohort scope): the third label in the events table
                "pre_treatment": pre_treatment,
                "cluster_window_bp": args.cluster_window_bp,
                "max_de_novo_neighbours": args.max_de_novo_neighbours,
                "strain_gate": args.strain_gate,
                "min_determined_carriers": args.min_determined_carriers,
                "block_rule": args.block_rule,
                "min_gene_covered_fraction": args.min_gene_covered_fraction,
            }
        )

    # ---- 3. one worker per MAG.  The pool raises as soon as a worker process
    # dies without an answer (the kernel kills one when the job runs past its
    # memory limit); multiprocessing.Pool would wait for that answer forever
    # and the job would sit idle until its time limit.
    gene_frames, cage_frames = [], []
    for mag_id, gene_cage, totals, tally in run_in_worker_pool(
        _count_one_mag, jobs, args.cpus
    ):
        gene_frames.append(gene_cage)
        cage_frames.append(totals)
        counted = int(totals["n_de_novo_total"].sum())
        logger.info(
            f"{mag_id}: {sum(tally.values()):,} candidate rises -> {tally}; "
            f"{counted} events counted over {len(totals)} cages"
        )

    # ---- 4. the tests, over every MAG of the comparison
    gene_cage = pd.concat(gene_frames, ignore_index=True)
    totals = pd.concat(cage_frames, ignore_index=True)
    tests = test_every_gene(
        gene_cage,
        totals,
        groups,
        min_cages=args.min_cages,
        fdr_by_mag=args.fdr_group_by_mag_id,
        # the level the q-values are read against; it decides which genes the
        # between-group test corrects over (poisson_rate_tests.tarone_family)
        alpha=args.significance_level,
    )
    path = os.path.join(args.output_dir, f"gene_de_novo_tests_{args.comparison}.tsv")
    tests.to_csv(path, sep="\t", index=False)
    # The closing line reports the between-group test by its result column,
    # the exact p-value (the chi2 and F columns beside it are second opinions).
    exact_between = tests["p_value_exact_between"]
    n_between = int(exact_between.notna().sum()) if len(tests) else 0
    logger.info(
        f"wrote {len(tests):,} MAG x gene rows to {path}; {n_between:,} genes tested "
        f"between groups at the floor of {args.min_cages} cages per group"
        + (
            f"; smallest p_value_exact_between {exact_between.min():.3g} "
            f"({tests.loc[exact_between.idxmin(), 'gene_id']})"
            if n_between
            else ""
        )
    )
    return 0


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Gene-level de novo accumulation for one comparison: which genes "
        "collect new alleles faster than their genome (per group) or than the other "
        "group, with the cage as the replicate.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--comparison",
        required=True,
        help="Comparison label, e.g. pre_post-fat_control",
    )
    parser.add_argument(
        "--cache_dir",
        required=True,
        help="The run's allele_freq_cache/ directory (QC-passing samples, site-filtered)",
    )
    parser.add_argument(
        "--allele_analysis_dir",
        required=True,
        help="The comparison's allele_analysis folder: one "
        "{mag}_allele_frequency_changes_mean.parquet per MAG = the MAGs analysed",
    )
    parser.add_argument(
        "--metadata",
        required=True,
        help="Sample metadata TSV (sample_id, subjectID, group, time[, replicate, collection_date])",
    )
    parser.add_argument(
        "--prodigal_fasta", required=True, help="Prodigal gene file (.fna)"
    )
    parser.add_argument(
        "--fasta", required=True, help="Reference FASTA (contig lengths)"
    )
    parser.add_argument(
        "--mag_mapping",
        required=True,
        help="MAG-to-contig mapping TSV (mag_id, contig_id)",
    )
    parser.add_argument("--output_dir", required=True)
    parser.add_argument(
        "--turnover_dir",
        default=None,
        help="alleleflux-strain-turnover outputs ({mag}_strain_turnover.tsv); the carrier gate reads them",
    )
    parser.add_argument(
        "--baseline_scope",
        choices=BASELINE_SCOPES,
        default="cohort",
        help="What 'absent at baseline' is judged against (as alleleflux-baseline-presence)",
    )
    add_witness_args(parser)
    parser.add_argument(
        "--cluster_window_bp",
        type=int,
        default=1000,
        help="cluster rule: de novo alleles within this many bp on one contig IN ONE CAGE are neighbours",
    )
    parser.add_argument(
        "--max_de_novo_neighbours",
        type=int,
        default=0,
        help="cluster rule: more de novo neighbours than this -> block_event",
    )
    parser.add_argument(
        "--strain_gate",
        choices=STRAIN_GATES,
        default="carrier",
        help="carrier = the event's own carriers' turnover verdicts (needs --turnover_dir); none = no gate",
    )
    parser.add_argument(
        "--min_determined_carriers",
        type=int,
        default=1,
        help="carrier gate: carriers with a verdict needed; fewer -> strain_undetermined",
    )
    parser.add_argument(
        "--block_rule",
        choices=BLOCK_RULES,
        default="exclude",
        help="block events: exclude (not counted) or once (one event per block row)",
    )
    parser.add_argument(
        "--min_gene_covered_fraction",
        type=float,
        default=0.0,
        help="a cage enters a gene only when at least this fraction of it is readable",
    )
    parser.add_argument(
        "--min_cages",
        type=int,
        required=True,
        help="cages per group a gene needs for a test (quality_control.min_sample_num)",
    )
    parser.add_argument(
        "--fdr_group_by_mag_id",
        action="store_true",
        help="Benjamini-Hochberg per MAG instead of over every gene of the comparison",
    )
    parser.add_argument(
        "--significance_level",
        type=float,
        required=True,
        help="the level the q-values are read against (statistics.p_value_threshold); "
        "the between-group test corrects only over the genes whose best possible "
        "p-value is at or below this level divided by Tarone's factor K (a bar "
        "stricter than the level itself), the others read out_of_reach",
    )
    parser.add_argument(
        "--min_cov", type=int, default=5, help="Reads before any verdict"
    )
    parser.add_argument(
        "--min_freq", type=float, default=0.05, help="Presence frequency floor"
    )
    parser.add_argument(
        "--fdr", type=float, default=1e-6, help="Null-model false-discovery rate"
    )
    parser.add_argument(
        "--min_base_quality",
        type=int,
        default=30,
        help="Base quality the null model assumes",
    )
    parser.add_argument("--cpus", type=int, default=multiprocessing.cpu_count())
    args = parser.parse_args()
    if args.strain_gate == "carrier" and not args.turnover_dir:
        parser.error("--strain_gate carrier needs --turnover_dir")
    if args.min_cages < 1:
        parser.error("--min_cages must be >= 1")
    # Checked here, before any counting: the tests step would refuse a bad
    # level too, but only after every genome has been counted, which is the
    # long part of the job.  (NaN fails the comparison, so it is refused.)
    if not 0.0 < args.significance_level < 1.0:
        parser.error(
            f"--significance_level must be strictly between 0 and 1, "
            f"got {args.significance_level}"
        )
    return hunt_the_hot_genes(args)


if __name__ == "__main__":
    raise SystemExit(main())
