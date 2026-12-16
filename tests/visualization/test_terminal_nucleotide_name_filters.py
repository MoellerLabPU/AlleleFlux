"""Tests for the two name filters of the terminal-nucleotide step:
``--group_analyzed`` and ``--timepoint_analyzed``.

The step reads a p-value summary table.  A between-groups CMH table of a
two-timepoint run holds every site twice, once per timepoint; the timepoint is
in ``timepoint_analyzed`` (the group column is empty there).  To study one
timepoint's sites, the rows are narrowed with ``--timepoint_analyzed``.

What these tests pin down:
  * the filter keeps exactly the rows of the name asked for;
  * a name that looks like a number ("20") is matched as text;
  * a filter on a column the table does not have is refused (never ignored);
  * a filter that leaves no row is refused.
"""

import pandas as pd
import pytest

from alleleflux.scripts.visualization.accessory.terminal_nucleotide_analysis import (
    keep_rows_named,
    load_significant_sites,
)


def _write_sites(path, timepoints, drop=None):
    """A between-groups CMH summary: sites 10 and 20, once per timepoint.

    Example: ``timepoints=["pre", "post"]`` gives four rows; ``group_analyzed``
    is empty on all of them.  ``drop`` names a column to leave out.
    """
    rows = [
        {
            "mag_id": "M1",
            "contig": "c1",
            "position": position,
            "gene_id": "g1",
            "test_type": "CMH",
            "group_analyzed": "",
            "timepoint_analyzed": timepoint,
            "min_p_value": 0.001,
            "q_value": 0.01,
        }
        for timepoint in timepoints
        for position in (10, 20)
    ]
    frame = pd.DataFrame(rows)
    if drop:
        frame = frame.drop(columns=[drop])
    frame.to_csv(path, sep="\t", index=False)
    return path


def test_keeps_only_the_rows_of_the_timepoint_asked_for(tmp_path):
    sites = load_significant_sites(_write_sites(tmp_path / "s.tsv", ["pre", "post"]))

    kept = keep_rows_named(sites, "timepoint_analyzed", "post")

    assert len(kept) == 2
    assert set(kept["timepoint_analyzed"]) == {"post"}
    assert sorted(kept["position"]) == [10, 20]


def test_numeric_looking_timepoint_is_matched_as_text(tmp_path):
    """Timepoints "20" and "40": read as numbers, "20" would match no row."""
    sites = load_significant_sites(_write_sites(tmp_path / "s.tsv", ["20", "40"]))

    kept = keep_rows_named(sites, "timepoint_analyzed", "20")

    assert len(kept) == 2
    assert set(kept["timepoint_analyzed"]) == {"20"}


def test_empty_cells_are_read_as_empty_text(tmp_path):
    """The empty group column of a between-groups table is "", not missing."""
    sites = load_significant_sites(_write_sites(tmp_path / "s.tsv", ["pre"]))

    assert set(sites["group_analyzed"]) == {""}


@pytest.mark.parametrize("column", ["group_analyzed", "timepoint_analyzed"])
def test_filter_on_a_missing_column_is_refused(tmp_path, column):
    """Asked to filter on a column the table lacks: an error, not a warning."""
    sites = load_significant_sites(
        _write_sites(tmp_path / "s.tsv", ["pre", "post"], drop=column)
    )

    with pytest.raises(ValueError, match=column):
        keep_rows_named(sites, column, "pre")


def test_filter_that_leaves_no_row_is_refused(tmp_path):
    sites = load_significant_sites(_write_sites(tmp_path / "s.tsv", ["pre", "post"]))

    with pytest.raises(ValueError, match="later"):
        keep_rows_named(sites, "timepoint_analyzed", "later")
