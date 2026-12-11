#!/usr/bin/env python3
"""Gather one dN/dS cell's per-mouse results into four tables.

A **cell** is a scope (a timepoint pair, or one comparison) plus one group;
the workflow runs ``alleleflux-dnds-from-timepoints`` once per mouse of the
cell, each in its own folder.  That leaves one folder per mouse and, inside
it, one folder per genome: hundreds of small files per cell.  This command
reads them all and writes:

``mouse_genome``
    one row per mouse and genome with significant sites: the mouse's status
    for that genome (``analysed`` or ``sample_not_in_cache``), its count of
    changed codons, and its own dN, dS and dN/dS (empty when nothing
    changed).  Possible sites are counted over EVERY base of the genes that
    changed (the command's genome summary).
``mouse_gene``
    one row per mouse and gene with at least one changed codon.
``genome``
    one row per genome: how many mice could be examined, how many were not
    in the genome's cache, how many showed a change and in how many cages,
    and the median, lowest and highest of the per-mouse ratios.
``mouse_genome_global``
    the same rows as ``mouse_genome`` with the mouse's GLOBAL dN/dS instead
    (the command's global table): possible sites counted over ONLY the
    codons that changed (``global_potential_NS_sites``,
    ``global_potential_S_sites``), giving ``global_dN``, ``global_dS`` and
    ``global_dN_dS_ratio``.  Same observed changes (``total_frac_ns``,
    ``total_frac_s``), other yardstick.  Kept in its own table so the main
    tables carry one ratio only; nothing summarises it across mice.

What it does NOT do: build one dN/dS per genome by adding mice up.  Mice of
one cage can carry the same mutation, so a sum would count it several times;
which counting rule to use is a method choice left to the user.  Nothing is
combined across cells either.

When the strain-turnover step ran, each mouse-and-genome row (of both
per-mouse tables) also carries the
mouse's strain word for that genome and transition (``strain_background``,
e.g. ``strain_replacement``): a dN/dS measured across a strain replacement
compares two strains, not one population over time.  The word is copied, never
used as a filter.

Example: a cell of three mice and one genome where mouse 1 has dN/dS 0.67,
mouse 2 changed but has no silent change (no ratio), and mouse 3 is not in
the genome's cache -> the genome row reads ``n_mice_examined 2,
n_mice_not_in_cache 1, n_mice_with_changes 2, n_mice_ratio_defined 1,
median_dN_dS 0.67``.

Worked example of the two ratios (one mouse, one genome; 2 protein-changing
and 2 silent changes in 4 codons of 2 genes):

=====================  =====================  ===============================
table                  possible sites NS / S  dN/dS
=====================  =====================  ===============================
mouse_genome           20 / 4 (both genes)    (2/20) / (2/4) = 0.2
mouse_genome_global    9 / 3 (the 4 codons)   (2/9) / (2/3) = 0.333
=====================  =====================  ===============================
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from alleleflux.scripts.utilities.logging_config import setup_logging

logger = logging.getLogger(__name__)

# Status words written by dnds_from_timepoints.py (one row per genome and mouse).
STATUS_ANALYSED = "analysed"
STATUS_SAMPLE_NOT_IN_CACHE = "sample_not_in_cache"
# A mouse with no row for a genome in its strain-turnover table.
NOT_IN_STRAIN_TABLE = "not_in_strain_table"

# Columns of the per-genome summary the dN/dS command writes for a mouse.
_GENOME_SUMMARY_NUMBERS = [
    "num_genes",
    "total_frac_ns",
    "total_frac_s",
    "potential_NS_sites",
    "potential_S_sites",
    "dN",
    "dS",
    "dN_dS_ratio",
]
_GENE_SUMMARY_NUMBERS = [
    "num_codon_events",
    "total_frac_ns",
    "total_frac_s",
    "potential_NS_sites_gene",
    "potential_S_sites_gene",
    "dN",
    "dS",
    "dN_dS_ratio",
]
# The command's global table is long (two columns, Metric and Value); each
# label it writes -> the column it becomes here.  The labels are copied from
# calculate_global_dnds_for_sites in dnds_from_timepoints.py; a test runs
# the real command so a renamed label fails there instead of going blank.
# The observed counts equal the genome summary's total_frac_ns / total_frac_s
# (both sum the same valid codons); they are read from the global table so
# the global table needs no other file.
_GLOBAL_METRICS = {
    "Observed Non-Synonymous Substitutions (NS)": "total_frac_ns",
    "Observed Synonymous Substitutions (S)": "total_frac_s",
    "Total Potential Non-Synonymous Sites (ns)": "global_potential_NS_sites",
    "Total Potential Synonymous Sites (s)": "global_potential_S_sites",
    "pNS (NS / ns)": "global_dN",
    "pS (S / s)": "global_dS",
    "Global dN/dS (pNS/pS)": "global_dN_dS_ratio",
}
_GLOBAL_NUMBERS = list(_GLOBAL_METRICS.values())
MOUSE_GENOME_COLUMNS = [
    "subjectID",
    "replicate",
    "mag_id",
    "status",
    "n_significant_sites",
    "n_codon_events",
] + _GENOME_SUMMARY_NUMBERS
MOUSE_GENE_COLUMNS = ["subjectID", "replicate", "mag_id", "gene_id"] + (
    _GENE_SUMMARY_NUMBERS
)
GENOME_COLUMNS = [
    "mag_id",
    "n_mice_examined",
    "n_mice_not_in_cache",
    "n_mice_with_changes",
    "n_cages_with_changes",
    "n_mice_ratio_defined",
    "median_dN_dS",
    "min_dN_dS",
    "max_dN_dS",
]
# The global table: the per-mouse keys, then the global table's numbers.
MOUSE_GENOME_GLOBAL_COLUMNS = [
    "subjectID",
    "replicate",
    "mag_id",
    "status",
    "n_codon_events",
] + _GLOBAL_NUMBERS
# Name columns read as text: a mouse, cage or genome named with digits would
# otherwise come back as a number.
_TEXT = {"subjectID": str, "replicate": str, "mag_id": str, "gene_id": str}


def mouse_replicates(metadata_path, subjects, group, timepoints):
    """The replicate (cage) of each mouse of the cell, from the sample sheet.

    Only the mouse's samples in ``group`` at the two timepoints of
    ``timepoints`` (``EARLIER_LATER``) are looked at.  A sheet without a
    ``replicate`` column makes each mouse its own replicate, as the rest of
    the pipeline does.

    Returns ``{subject: replicate}``.  Raises ``ValueError`` when a mouse is
    missing from the sheet or sits in two cages across its two samples (which
    cage counts would be a guess).

    Example: m1 sampled at pre and post in cage c4 -> ``{"m1": "c4"}``.
    """
    sheet = pd.read_csv(metadata_path, sep="\t", dtype=str)
    if "replicate" not in sheet.columns:
        sheet["replicate"] = sheet["subjectID"]
    rows = sheet[
        (sheet["group"] == str(group))
        & sheet["time"].isin(timepoints.split("_"))
        & sheet["subjectID"].isin(subjects)
    ]
    cages = rows.groupby("subjectID")["replicate"].unique()
    replicates = {}
    for subject in subjects:
        if subject not in cages.index:
            raise ValueError(
                f"Mouse {subject} has no sample in group {group} at {timepoints} "
                f"in the sample sheet {metadata_path}"
            )
        found = [str(cage).strip() for cage in cages[subject]]
        if len(found) != 1:
            raise ValueError(
                f"Mouse {subject} sits in more than one replicate {found} across "
                f"its samples at {timepoints}; its cage would be a guess"
            )
        replicates[subject] = found[0]
    return replicates


def _one_file(folder, subject, mag_id, ending):
    """Path of the mouse's one file for a genome ending in ``ending``, or None.

    The dN/dS command names its files ``<subject>_<mag>_<test>_<p column>_
    <ending>`` inside ``<mouse folder>/<mag>/``; none is written when no
    valid codon changed.  Two matches (e.g. two test types in one folder)
    stop the run: which one is current would be a guess.
    """
    found = sorted((folder / mag_id).glob(f"{subject}_{mag_id}_*_{ending}"))
    if len(found) > 1:
        raise ValueError(
            f"Mouse {subject}, genome {mag_id}: more than one *_{ending} "
            f"({[f.name for f in found]}); cannot tell which run is current"
        )
    return found[0] if found else None


def _one_summary(folder, subject, mag_id, kind):
    """The mouse's ``kind`` (``mag`` or ``gene``) summary of one genome, or None."""
    path = _one_file(folder, subject, mag_id, f"{kind}_summary_ng86.tsv")
    return None if path is None else pd.read_csv(path, sep="\t", dtype=_TEXT)


def read_global_table(path):
    """The global dN/dS numbers of one mouse and genome, as columns.

    The command writes the table long: one row per metric, columns
    ``Metric`` and ``Value``.  Returns ``{column: number}`` with the keys of
    ``_GLOBAL_NUMBERS`` (observed counts, the changed codons' possible
    sites, dN, dS, ratio); a blank ratio (no silent change) stays NaN.

    Raises ``ValueError`` when a needed label is missing (the command's
    wording changed, so the roll-up would otherwise write blanks).

    Example: rows ``Total Potential Non-Synonymous Sites (ns) 9``, ...,
    ``Global dN/dS (pNS/pS) 0.333`` -> ``{"global_potential_NS_sites": 9.0,
    ..., "global_dN_dS_ratio": 0.333}``.
    """
    table = pd.read_csv(path, sep="\t")
    values = dict(zip(table["Metric"], table["Value"]))
    missing = [label for label in _GLOBAL_METRICS if label not in values]
    if missing:
        raise ValueError(f"Global dN/dS table {path} has no row for {missing}")
    return {column: float(values[label]) for label, column in _GLOBAL_METRICS.items()}


def _mouse_and_genome_table(rows, columns):
    """One row per mouse and genome from ``rows``, with exactly ``columns``.

    Args:
        rows: list of dicts, one per mouse and genome (may be EMPTY: a cell
            where no genome had a significant site, so every mouse's status
            table is header-only).
        columns: the table's columns, in order; a column no row has is blank.

    Returns:
        DataFrame sorted by mouse and genome.  Its name columns
        (``subjectID``, ``replicate``, ``mag_id``, ``status``) are text-typed
        even when there is no row.

    Why the type is set here: a table built from zero rows has no values to
    take a type from, and pandas gives every column of it a number type.
    The strain step then joins on ``mag_id`` and ``subjectID`` against a
    text-typed lookup, and pandas refuses to join a number column to a text
    column, so an empty cell stopped the roll-up.  With rows present the
    name columns are text already and this changes nothing.

    Example: ``rows = []`` and ``columns = ["subjectID", "mag_id", "dN"]``
    -> a table with those three columns and no row, where ``subjectID`` and
    ``mag_id`` are text columns.
    """
    table = pd.DataFrame(rows).reindex(columns=columns)
    name_columns = [
        column
        for column in ("subjectID", "replicate", "mag_id", "status")
        if column in columns
    ]
    # ``object`` is how pandas stores text here; it never rewrites a value.
    table[name_columns] = table[name_columns].astype(object)
    return table.sort_values(["subjectID", "mag_id"]).reset_index(drop=True)


def gather_mouse_tables(cell_dir, subjects, replicates):
    """Read every listed mouse's status table and summaries in one cell folder.

    Args:
        cell_dir: ``dnds_analysis/<scope>/<group>``; one sub-folder per mouse.
        subjects: the cell's mice (the workflow passes them; nothing is
            guessed from the folders present).
        replicates: ``{subject: replicate}`` from ``mouse_replicates``.

    Returns:
        ``(mouse_genome, mouse_gene, mouse_genome_global)`` with
        ``MOUSE_GENOME_COLUMNS``, ``MOUSE_GENE_COLUMNS`` and
        ``MOUSE_GENOME_GLOBAL_COLUMNS``, sorted by mouse and genome (and
        gene).  The two per-mouse-and-genome tables have the same rows.  A
        mouse examined with no change, or not in a genome's cache, has rows
        with empty numbers and no gene row.

    Raises:
        FileNotFoundError: a listed mouse has no status table (its dN/dS job
        did not finish, or wrote somewhere else), or a genome has only one
        of its genome summary and global dN/dS table.
    """
    cell_dir = Path(cell_dir)
    genome_rows, gene_rows, global_rows = [], [], []
    for subject in subjects:
        folder = cell_dir / subject
        status_path = folder / f"{subject}_genome_status.tsv"
        if not status_path.exists():
            raise FileNotFoundError(
                f"Mouse {subject}: no dN/dS status table at {status_path}"
            )
        status = pd.read_csv(status_path, sep="\t", dtype=_TEXT)
        for row in status.itertuples(index=False):
            record = {
                "subjectID": subject,
                "replicate": replicates[subject],
                "mag_id": row.mag_id,
                "status": row.status,
                "n_significant_sites": int(row.n_significant_sites),
                "n_codon_events": int(row.n_codon_events),
            }
            # Same keys for the global table's row (it has no site count).
            global_record = {
                key: record[key] for key in MOUSE_GENOME_GLOBAL_COLUMNS[:5]
            }
            if row.status == STATUS_ANALYSED and int(row.n_codon_events) > 0:
                genome = _one_summary(folder, subject, row.mag_id, "mag")
                global_path = _one_file(
                    folder, subject, row.mag_id, "global_dnds_ng86_summary.tsv"
                )
                # The command writes the genome summary and the global table
                # under the same condition (at least one valid codon changed),
                # so exactly one of them present means a broken folder.
                if (genome is None) != (global_path is None):
                    have = "genome summary" if genome is not None else "global table"
                    raise FileNotFoundError(
                        f"Mouse {subject}, genome {row.mag_id}: only the {have} "
                        f"is in {folder / row.mag_id}; the genome summary and the "
                        f"global dN/dS table are written together"
                    )
                if genome is not None:
                    record.update(genome.iloc[0][_GENOME_SUMMARY_NUMBERS].to_dict())
                    global_record.update(read_global_table(global_path))
                genes = _one_summary(folder, subject, row.mag_id, "gene")
                if genes is not None:
                    gene_rows.append(
                        genes.assign(subjectID=subject, replicate=replicates[subject])[
                            MOUSE_GENE_COLUMNS
                        ]
                    )
            genome_rows.append(record)
            global_rows.append(global_record)

    # Both per-mouse-and-genome tables go through one builder, so an empty
    # cell gives them text-typed name columns like any other cell.
    mouse_genome = _mouse_and_genome_table(genome_rows, MOUSE_GENOME_COLUMNS)
    mouse_gene = (
        pd.concat(gene_rows, ignore_index=True)
        if gene_rows
        else pd.DataFrame(columns=MOUSE_GENE_COLUMNS)
    )
    mouse_gene = mouse_gene.sort_values(["subjectID", "mag_id", "gene_id"]).reset_index(
        drop=True
    )
    mouse_genome_global = _mouse_and_genome_table(
        global_rows, MOUSE_GENOME_GLOBAL_COLUMNS
    )
    return mouse_genome, mouse_gene, mouse_genome_global


def add_strain_word(mouse_genome, strain_dir, timepoints):
    """Copy each mouse's strain word for each genome onto its row.

    Reads ``<strain_dir>/<mag>_strain_turnover.tsv`` (one row per mouse and
    transition; the word is its ``background`` column) for every genome of
    the table, keeps this cell's transition (``timepoints``) and adds the
    column ``strain_background``.  A mouse without a row for that genome and
    transition gets ``not_in_strain_table``.  No row is dropped.

    Raises ``FileNotFoundError`` when a genome has no strain-turnover table:
    every genome dN/dS reports on was tested, so the strain step made one.

    Example: m1's row for M1 at a_b reads ``strain_replacement`` -> the
    mouse-and-genome row (m1, M1) gets ``strain_background =
    strain_replacement``.
    """
    words = []
    for mag_id in sorted(mouse_genome["mag_id"].unique()):
        path = Path(strain_dir) / f"{mag_id}_strain_turnover.tsv"
        if not path.exists():
            raise FileNotFoundError(f"No strain-turnover table for {mag_id}: {path}")
        table = pd.read_csv(
            path,
            sep="\t",
            usecols=["subjectID", "transition", "background"],
            dtype=str,
        )
        table = table[table["transition"] == timepoints]
        words.append(table.assign(mag_id=mag_id)[["mag_id", "subjectID", "background"]])
    lookup = (
        pd.concat(words, ignore_index=True)
        if words
        else pd.DataFrame(columns=["mag_id", "subjectID", "background"])
    ).rename(columns={"background": "strain_background"})
    lookup = lookup.drop_duplicates(subset=["mag_id", "subjectID"])
    out = mouse_genome.merge(lookup, on=["mag_id", "subjectID"], how="left")
    out["strain_background"] = out["strain_background"].fillna(NOT_IN_STRAIN_TABLE)
    return out


def summarise_genomes(mouse_genome):
    """One row per genome: mice and cages counted, per-mouse ratios spread.

    ``n_mice_examined``: mice ``analysed`` for the genome.
    ``n_mice_not_in_cache``: mice whose sample was not in the genome's cache.
    ``n_mice_with_changes``: examined mice with at least one changed codon;
    ``n_cages_with_changes`` counts their distinct replicates.
    ``n_mice_ratio_defined``: mice with a finite dN/dS (it needs at least one
    silent change); ``median/min/max_dN_dS`` are taken over those mice.
    With strain words present, ``mice_with_changes_by_strain_background``
    counts the mice with changes per word (``word:count, ...``).

    No ratio is built by adding mice up (see the module docstring).

    Example: mice with ratios 0.5, 0.7 and 1.2 in three cages ->
    ``median 0.7, min 0.5, max 1.2, n_cages_with_changes 3``.
    """
    with_strain = "strain_background" in mouse_genome.columns
    columns = GENOME_COLUMNS + (
        ["mice_with_changes_by_strain_background"] if with_strain else []
    )
    rows = []
    for mag_id, mice in mouse_genome.groupby("mag_id", sort=True):
        examined = mice[mice["status"] == STATUS_ANALYSED]
        changed = examined[examined["n_codon_events"].astype(int) > 0]
        row = {
            "mag_id": mag_id,
            "n_mice_examined": len(examined),
            "n_mice_not_in_cache": int(
                (mice["status"] == STATUS_SAMPLE_NOT_IN_CACHE).sum()
            ),
            "n_mice_with_changes": len(changed),
            "n_cages_with_changes": changed["replicate"].nunique(),
        }
        # Spread over the mice with a ratio (blank = no silent change, or no
        # change at all).
        ratios = pd.to_numeric(examined["dN_dS_ratio"], errors="raise")
        ratios = ratios[np.isfinite(ratios)]
        row["n_mice_ratio_defined"] = len(ratios)
        row["median_dN_dS"] = ratios.median() if len(ratios) else np.nan
        row["min_dN_dS"] = ratios.min() if len(ratios) else np.nan
        row["max_dN_dS"] = ratios.max() if len(ratios) else np.nan
        if with_strain:
            counts = changed["strain_background"].value_counts().sort_index()
            row["mice_with_changes_by_strain_background"] = ", ".join(
                f"{word}:{count}" for word, count in counts.items()
            )
        rows.append(row)
    return pd.DataFrame(rows, columns=columns)


def round_up_the_mice(args):
    """Gather the cell named on the command line and write its four tables."""
    replicates = mouse_replicates(
        args.metadata, args.subjects, args.group, args.timepoints
    )
    mouse_genome, mouse_gene, mouse_genome_global = gather_mouse_tables(
        args.cell_dir, args.subjects, replicates
    )
    if args.strain_turnover_dir:
        mouse_genome = add_strain_word(
            mouse_genome, args.strain_turnover_dir, args.timepoints
        )
        mouse_genome_global = add_strain_word(
            mouse_genome_global, args.strain_turnover_dir, args.timepoints
        )
    genome = summarise_genomes(mouse_genome)

    for frame, path in (
        (mouse_genome, args.out_mouse_genome),
        (mouse_gene, args.out_mouse_gene),
        (genome, args.out_genome),
        (mouse_genome_global, args.out_mouse_genome_global),
    ):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False)
    logger.info(
        f"Cell {args.cell_dir}: {len(args.subjects)} mice, {len(genome)} genome(s); "
        f"{len(mouse_genome)} mouse-and-genome rows "
        f"({mouse_genome['status'].value_counts().to_dict()}), "
        f"{len(mouse_gene)} mouse-and-gene rows"
    )


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Gather one dN/dS cell's per-mouse results into four tables.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--cell_dir",
        required=True,
        type=Path,
        help="The cell's folder (dnds_analysis/<scope>/<group>): one sub-folder per mouse.",
    )
    parser.add_argument(
        "--subjects",
        required=True,
        nargs="+",
        help="The cell's mice; each must have a finished dN/dS folder.",
    )
    parser.add_argument(
        "--metadata", required=True, type=Path, help="The run's sample sheet."
    )
    parser.add_argument("--group", required=True, help="The cell's group.")
    parser.add_argument(
        "--timepoints",
        required=True,
        help="The cell's timepoint pair, EARLIER_LATER (cages and strain words).",
    )
    parser.add_argument(
        "--strain_turnover_dir",
        type=Path,
        default=None,
        help="The strain-turnover folder; when given, each row gets the mouse's strain word.",
    )
    parser.add_argument("--out_mouse_genome", required=True, type=Path)
    parser.add_argument("--out_mouse_gene", required=True, type=Path)
    parser.add_argument("--out_genome", required=True, type=Path)
    parser.add_argument(
        "--out_mouse_genome_global",
        required=True,
        type=Path,
        help="The per-mouse global dN/dS table (changed codons as yardstick).",
    )
    round_up_the_mice(parser.parse_args())


if __name__ == "__main__":
    main()
