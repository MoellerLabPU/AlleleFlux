"""Tests for the reader of the CMH scores step (``cmh_scores.load_cmh_results``).

A between-groups CMH table of a longitudinal run holds the rows of BOTH
timepoints.  The scores step reads it twice, once per timepoint, and keeps the
rows whose ``timepoint_analyzed`` equals the timepoint asked for.

What these tests pin down:
  * the filter is on ``timepoint_analyzed`` (the old ``time`` column is gone);
  * a table without that column is refused -- it is never scored unfiltered;
  * a timepoint that looks like a number ("20") is still matched as text;
  * a timepoint without rows gives an empty table (the scores step then writes
    score 0 for that genome), it is not an error.
"""

import pandas as pd
import pytest

from alleleflux.scripts.analysis.scoring.cmh_scores import load_cmh_results


def _write_cmh_table(path, timepoints, column="timepoint_analyzed"):
    """Write a small between-groups CMH table: two sites per timepoint.

    Parameters:
        path: where the TSV goes.
        timepoints: the timepoint names, one block of two rows each.
        column: name of the column that holds the timepoint (the tests pass the
            old name ``time`` to build a table the reader must refuse).

    Example: ``timepoints=["pre", "post"]`` gives four rows:
        position 10 pre, position 20 pre, position 10 post, position 20 post.
    """
    rows = []
    for number, timepoint in enumerate(timepoints):
        for position in (10, 20):
            rows.append(
                {
                    "mag_id": "genome_1",
                    "contig": "contig_1",
                    "gene_id": "gene_1",
                    "position": position,
                    "group_analyzed": "",
                    column: timepoint,
                    # A different p-value per timepoint, so a mix-up would show.
                    "p_value_CMH": 0.01 * (number + 1),
                    "status_CMH": "ok",
                }
            )
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def test_filters_on_timepoint_analyzed(tmp_path):
    """Two timepoints in, only the rows of the one asked for come out."""
    table = _write_cmh_table(tmp_path / "cmh.tsv", ["pre", "post"])

    kept = load_cmh_results(table, timepoint="post")

    assert len(kept) == 2
    assert set(kept["timepoint_analyzed"]) == {"post"}
    # The "post" block was written with p = 0.02 (the "pre" block with 0.01).
    assert set(kept["p_value_CMH"]) == {0.02}


def test_missing_timepoint_column_raises(tmp_path):
    """A table that only has the old ``time`` column is refused by name."""
    table = _write_cmh_table(tmp_path / "old.tsv", ["pre", "post"], column="time")

    with pytest.raises(ValueError, match="timepoint_analyzed"):
        load_cmh_results(table, timepoint="post")


def test_numeric_looking_timepoint_is_matched_as_text(tmp_path):
    """Timepoints named "20" and "40" are text, not numbers.

    Read without a text type, pandas turns the column into whole numbers and
    the comparison with the text "20" then matches no row at all.
    """
    table = _write_cmh_table(tmp_path / "cmh.tsv", ["20", "40"])

    kept = load_cmh_results(table, timepoint="20")

    assert len(kept) == 2
    assert set(kept["timepoint_analyzed"]) == {"20"}


def test_timepoint_without_rows_gives_an_empty_table(tmp_path):
    """No site was tested at the timepoint asked for: empty table, no error.

    This is a real state of the data (too few replicates at one timepoint), and
    the scores step answers it with score 0 for the genome.
    """
    table = _write_cmh_table(tmp_path / "cmh.tsv", ["pre"])

    kept = load_cmh_results(table, timepoint="post")

    assert kept.empty
    assert "timepoint_analyzed" in kept.columns


def test_no_timepoint_asked_returns_every_row(tmp_path):
    """Separate-files mode: no timepoint is given, so nothing is filtered."""
    table = _write_cmh_table(tmp_path / "cmh.tsv", ["pre", "post"])

    assert len(load_cmh_results(table)) == 4
