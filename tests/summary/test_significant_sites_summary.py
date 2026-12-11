"""Tests for the roll-up of the p-value summary tables
(``significant_sites_summary.py``): the two name columns ``group_analyzed`` and
``timepoint_analyzed``.

Which test fills which column (the same table as in ``p_value_summary.py``):

    test                                         group_analyzed   timepoint_analyzed
    one-group test, mixed model / CMH over time   the group        ""
    CMH between groups, two timepoints            ""               the row's timepoint
    every other between-group test                ""               ""

What these tests pin down:
  * the two timepoints of a between-groups CMH table stay two separate cells,
    in every output, and ``group_analyzed`` is empty on all of their rows;
  * the pivot's column labels are the same strings as before the change;
  * a summary table without one of the two columns stops the roll-up;
  * a name that looks like a number ("20") stays the text "20";
  * the written tables carry ``timepoint_analyzed`` right after ``group_analyzed``.
"""

from pathlib import Path

import pandas as pd
import pytest

from alleleflux.scripts.summary import significant_sites_summary as sss

COMPARISON = "pre_post-fat_control"


def _rows(test_type, group, timepoint, mag_id, q_values):
    """Summary rows of one genome in one cell: one site per q-value.

    Example: ``_rows("CMH", "", "post", "M1", [0.01, 0.5])`` gives two rows,
    positions 1 and 2, with q = 0.01 and q = 0.5 (the raw p is set to the same
    number, so "significant by p" and "by q" agree in these tests).
    """
    return [
        {
            "period": "pre_post",
            "mag_id": mag_id,
            "contig": f"{mag_id}_contig_1",
            "position": position,
            "gene_id": f"{mag_id}_gene_1",
            "test_type": test_type,
            "group_analyzed": group,
            "timepoint_analyzed": timepoint,
            "min_p_value": q,
            "source_file": "made_up.tsv.gz",
            "q_value": q,
            "p_value_status": "ok",
        }
        for position, q in enumerate(q_values, start=1)
    ]


def _write_summary(root: Path, family: str, rows, drop=None) -> Path:
    """Write one p-value summary table where the roll-up looks for it:
    ``<root>/<comparison>/p_value_summary_<family>_<comparison>.tsv``.

    ``drop`` names a column to leave out (to build a table the roll-up refuses).
    """
    folder = root / COMPARISON
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"p_value_summary_{family}_{COMPARISON}.tsv"
    frame = pd.DataFrame(rows)
    if drop:
        frame = frame.drop(columns=[drop])
    frame.to_csv(path, sep="\t", index=False)
    return path


def _cmh_two_timepoints(root: Path) -> Path:
    """A between-groups CMH table, genome M1, three sites at each timepoint.

    "pre":  q = 0.01, 0.50, 0.90   -> 1 of 3 significant at 0.05
    "post": q = 0.01, 0.02, 0.90   -> 2 of 3 significant at 0.05
    """
    rows = _rows("CMH", "", "pre", "M1", [0.01, 0.50, 0.90]) + _rows(
        "CMH", "", "post", "M1", [0.01, 0.02, 0.90]
    )
    return _write_summary(root, "cmh", rows)


def test_cmh_timepoints_stay_separate_cells(tmp_path):
    """Two timepoints in one CMH table -> two cells, never one pooled cell."""
    path = _cmh_two_timepoints(tmp_path)

    sig, universe, cell = sss.harvest_significant_sites(path, q_threshold=0.05)

    # ``group_analyzed`` is empty everywhere: a between-groups test is about no
    # single group.
    for table in (sig, universe, cell):
        assert set(table["group_analyzed"]) == {""}

    # Cell statistics: one row per timepoint, 3 sites each, 1 and 2 significant.
    by_timepoint = cell.set_index("timepoint_analyzed")
    assert sorted(by_timepoint.index) == ["post", "pre"]
    assert by_timepoint.loc["pre", "n_total_sites"] == 3
    assert by_timepoint.loc["post", "n_total_sites"] == 3
    assert by_timepoint.loc["pre", "n_sig_q"] == 1
    assert by_timepoint.loc["post", "n_sig_q"] == 2

    # Significant sites: 1 "pre" row and 2 "post" rows.
    assert sig["timepoint_analyzed"].value_counts().to_dict() == {"post": 2, "pre": 1}

    # The list of tested cells names both timepoints.
    assert set(universe["timepoint_analyzed"]) == {"pre", "post"}

    # Counts per genome keep the two apart as well.
    counts = sss.build_mag_counts_long(sig).set_index("timepoint_analyzed")
    assert counts.loc["pre", "n_sig_sites"] == 1
    assert counts.loc["post", "n_sig_sites"] == 2


def test_pivot_labels_unchanged():
    """The pivot's column label is the same string as before the change.

    Before, the CMH timepoint sat in ``group_analyzed`` and the label was
    ``comparison|CMH|post``.  Now it sits in ``timepoint_analyzed``; empty parts
    are skipped, so the label is the same.
    """
    assert (
        sss._pivot_col_label(COMPARISON, "CMH", "", "post") == f"{COMPARISON}|CMH|post"
    )
    assert (
        sss._pivot_col_label(COMPARISON, "single_sample_tTest", "fat", "")
        == f"{COMPARISON}|single_sample_tTest|fat"
    )
    assert (
        sss._pivot_col_label(COMPARISON, "two_sample_paired_tTest", "", "")
        == f"{COMPARISON}|two_sample_paired_tTest"
    )


def test_pivot_has_one_column_per_cmh_timepoint(tmp_path):
    """The pivot shows the two CMH timepoints as two columns with their counts."""
    path = _cmh_two_timepoints(tmp_path)
    sig, universe, _ = sss.harvest_significant_sites(path, q_threshold=0.05)

    pivot = sss.build_mag_counts_pivot(sss.build_mag_counts_long(sig), universe)

    assert list(pivot.columns) == [
        "mag_id",
        f"{COMPARISON}|CMH|post",
        f"{COMPARISON}|CMH|pre",
    ]
    row = pivot.set_index("mag_id").loc["M1"]
    assert row[f"{COMPARISON}|CMH|pre"] == 1
    assert row[f"{COMPARISON}|CMH|post"] == 2


@pytest.mark.parametrize("missing", ["group_analyzed", "timepoint_analyzed"])
def test_missing_name_column_stops_the_roll_up(tmp_path, missing):
    """A summary table without one of the two columns is refused by name."""
    rows = _rows("CMH", "", "pre", "M1", [0.01, 0.50])
    path = _write_summary(tmp_path, "cmh", rows, drop=missing)

    with pytest.raises(sss.DataIntegrityError, match=missing):
        sss.harvest_significant_sites(path, q_threshold=0.05)


def test_numeric_looking_names_stay_text(tmp_path):
    """A group called "20" and a timepoint called "40" are text, not numbers.

    Read without a text type, a column of such names becomes whole numbers (and
    a column that also has empty cells becomes "20.0").
    """
    one_group = _write_summary(
        tmp_path, "single_sample", _rows("single_sample_tTest", "20", "", "M1", [0.01])
    )
    sig, universe, cell = sss.harvest_significant_sites(one_group, q_threshold=0.05)
    for table in (sig, universe, cell):
        assert list(table["group_analyzed"]) == ["20"]
        assert list(table["timepoint_analyzed"]) == [""]

    cmh = _write_summary(tmp_path, "cmh", _rows("CMH", "", "40", "M1", [0.01]))
    sig, universe, cell = sss.harvest_significant_sites(cmh, q_threshold=0.05)
    for table in (sig, universe, cell):
        assert list(table["group_analyzed"]) == [""]
        assert list(table["timepoint_analyzed"]) == ["40"]


def test_drop_empty_tests_judges_each_timepoint_alone(tmp_path):
    """``--drop-empty tests`` drops the timepoint without any significant site
    and keeps the other one.

    "pre":  q = 0.5, 0.9  -> nothing significant -> dropped
    "post": q = 0.01, 0.9 -> one significant     -> kept
    """
    rows = _rows("CMH", "", "pre", "M1", [0.5, 0.9]) + _rows(
        "CMH", "", "post", "M1", [0.01, 0.9]
    )
    path = _write_summary(tmp_path, "cmh", rows)
    _, _, cell = sss.harvest_significant_sites(path, q_threshold=0.05)

    kept = sss.drop_empty_cells(sss.build_mag_cell_stats_long(cell), mode="tests")

    assert list(kept["timepoint_analyzed"]) == ["post"]


def test_written_tables_have_timepoint_after_group(tmp_path, monkeypatch):
    """The three long tables on disk carry ``timepoint_analyzed`` directly after
    ``group_analyzed``, and the values read back as written."""
    input_dir = tmp_path / "p_value_summary"
    _cmh_two_timepoints(input_dir)
    _write_summary(
        input_dir,
        "single_sample",
        _rows("single_sample_tTest", "fat", "", "M1", [0.01, 0.9]),
    )
    outdir = tmp_path / "out"
    monkeypatch.setattr(
        "sys.argv",
        [
            "significant_sites_summary",
            "--input-dir",
            str(input_dir),
            "--outdir",
            str(outdir),
            "--cpus",
            "1",
        ],
    )

    sss.main()

    for name in ("mag_counts_long", "sig_sites", "mag_cell_stats_long"):
        table = pd.read_csv(
            outdir / f"significant_sites_{name}.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        columns = list(table.columns)
        where = columns.index("group_analyzed")
        assert columns[where + 1] == "timepoint_analyzed", name
        # Three cells: the group "fat" (no timepoint) and the two CMH timepoints
        # (no group).
        cells = set(
            zip(
                table["test_type"], table["group_analyzed"], table["timepoint_analyzed"]
            )
        )
        assert cells == {
            ("single_sample_tTest", "fat", ""),
            ("CMH", "", "pre"),
            ("CMH", "", "post"),
        }, name
