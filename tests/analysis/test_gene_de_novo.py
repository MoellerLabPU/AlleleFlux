"""Tests for the gene-level de novo accumulation counter (gene_de_novo.py).

Everything here is a pure function over small hand-built frames; the CLI
(Task 6) only streams real files through the same functions.  Fixture sizes
are chosen so every expected number can be checked by eye:

* ``cage_rises``: a mean-change table of three positions -> the letters whose
  cage-average share went UP, nothing else;
* ``paired_samples``: which samples belong to mice sampled at both timepoints
  (the mice the pipeline's mean-change table is built from, hence the ONLY
  mice whose reads count as "searched");
* ``CoverageMask``: per cage and timepoint, a bit per contig position set
  where some sample has at least ``min_cov`` reads; readable = set at both
  timepoints;
* ``covered_bp_by_gene`` / ``covered_bp_total``: readable positions inside a
  gene's span, and over the whole genome.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from alleleflux.scripts.analysis.gene_de_novo import (
    CoverageMask,
    cage_rises,
    covered_bp_by_gene,
    covered_bp_total,
    paired_samples,
    read_cage_rises,
)
from tests.text_columns import is_plain_text

BASES = ("A", "T", "G", "C")


def _mean_changes(rows):
    """rows: (contig, gene_id, position, replicate, group, dA, dT, dG, dC)."""
    cols = ["contig", "gene_id", "position", "replicate", "group"] + [
        f"{b}_frequency_diff_mean" for b in BASES
    ]
    df = pd.DataFrame(rows, columns=cols)
    df["subjectID_count"] = 1
    # the pipeline writes these two as pandas categoricals; the function must
    # hand back plain text whatever the category order was
    df["replicate"] = df["replicate"].astype("category")
    df["group"] = df["group"].astype("category")
    return df


class TestCageRises:
    def test_only_positive_mean_changes_become_rises(self):
        mc = _mean_changes(
            [
                ("c1", "g1", 10, "cageA", "fat", -0.3, 0.3, 0.0, 0.0),
                ("c1", "g1", 20, "cageA", "fat", 0.0, 0.0, 0.0, 0.0),
                ("c1", None, 30, "cageB", "ctl", 0.1, -0.1, 0.0, 0.0),
            ]
        )
        out = cage_rises(mc, ("fat", "ctl"))
        assert list(zip(out.position, out.replicate, out.allele)) == [
            (10, "cageA", "T"),
            (30, "cageB", "A"),
        ]
        assert out.loc[out.position == 30, "gene_id"].item() == ""
        assert out.loc[out.position == 10, "diff_mean"].item() == pytest.approx(0.3)
        assert is_plain_text(out["replicate"]) and is_plain_text(out["group"])

    def test_two_letters_rising_at_one_position_give_two_rows(self):
        # a three-letter site: A fell, both G and T rose
        mc = _mean_changes([("c1", "g1", 10, "cageA", "fat", -0.5, 0.2, 0.3, 0.0)])
        out = cage_rises(mc, ("fat", "ctl"))
        assert sorted(out.allele) == ["G", "T"]

    def test_rows_of_other_groups_are_dropped(self):
        mc = _mean_changes(
            [
                ("c1", "g1", 10, "cageA", "fat", -0.3, 0.3, 0.0, 0.0),
                ("c1", "g1", 10, "cageZ", "other", -0.3, 0.3, 0.0, 0.0),
            ]
        )
        out = cage_rises(mc, ("fat", "ctl"))
        assert list(out.replicate) == ["cageA"]

    def test_group_names_compare_as_text(self):
        mc = _mean_changes([("c1", "g1", 10, "cageA", 40, -0.3, 0.3, 0.0, 0.0)])
        out = cage_rises(mc, ("40", "AL"))
        assert len(out) == 1 and out.group.item() == "40"

    def test_missing_diff_column_raises(self):
        mc = _mean_changes([("c1", "g1", 10, "cageA", "fat", -0.3, 0.3, 0.0, 0.0)])
        with pytest.raises(ValueError, match="G_frequency_diff_mean"):
            cage_rises(mc.drop(columns=["G_frequency_diff_mean"]), ("fat", "ctl"))


def _write_mean_change_file(path, n_rows, *, rise_share, row_group_rows, seed):
    """A mean-change file with the column types the pipeline writes.

    ``contig`` and ``gene_id`` are plain (large) strings, ``gene_id`` empty
    between genes; ``replicate`` and ``group`` are dictionary columns; the four
    changes are 32-bit floats; ``subjectID_count`` is a 64-bit integer.  Rows
    come in two halves written one after the other, and each half knows other
    cages, so the dictionaries differ between the pieces of the file.  A share
    ``rise_share`` of the rows has one letter up by 0.25 and another down by
    0.25; a few changes are missing (NaN); the rest is zero, as in a real
    table, where most (position, cage) rows did not move.  Returns the number
    of rows with a rise in group ``fat`` or ``ctl`` (group ``oth`` is in the
    file too and must be dropped by the reader).
    """
    rng = np.random.default_rng(seed)
    cages = {  # cage -> group; the first half of the file never sees the last three
        "cage1": "fat",
        "cage2": "fat",
        "cage3": "ctl",
        "cage4": "ctl",
        "cage5": "fat",
        "cage6": "ctl",
        "cage7": "oth",
    }
    names = list(cages)
    writer, n_rises = None, 0
    for known in (names[:4], names[2:]):
        n = n_rows // 2
        cage = rng.choice(known, size=n)
        group = np.array([cages[c] for c in cage])
        change = np.zeros((n, 4), dtype=np.float32)
        rose = rng.random(n) < rise_share
        up = rng.integers(0, 4, size=n)
        down = (up + rng.integers(1, 4, size=n)) % 4  # never the same letter
        rows = np.flatnonzero(rose)
        change[rows, up[rows]] = 0.25
        change[rows, down[rows]] = -0.25
        change[rng.random((n, 4)) < 0.001] = np.nan  # a change that is missing
        n_rises += int(((change > 0).any(axis=1) & (group != "oth")).sum())
        gene = np.array([f"g{k}" for k in rng.integers(0, 50, size=n)], dtype=object)
        gene[rng.random(n) < 0.2] = None  # between genes
        table = pa.table(
            {
                "contig": pa.array(rng.choice(["c1", "c2", "c3"], size=n)).cast(
                    pa.large_string()
                ),
                "gene_id": pa.array(gene, type=pa.large_string()),
                "position": pa.array(rng.integers(0, 50_000, size=n).astype(np.int32)),
                "replicate": pa.array(cage).dictionary_encode(),
                "group": pa.array(group).dictionary_encode(),
                "A_frequency_diff_mean": pa.array(change[:, 0]),
                "T_frequency_diff_mean": pa.array(change[:, 1]),
                "G_frequency_diff_mean": pa.array(change[:, 2]),
                "C_frequency_diff_mean": pa.array(change[:, 3]),
                "subjectID_count": pa.array(rng.integers(1, 4, size=n)),
            }
        )
        if writer is None:
            writer = pq.ParquetWriter(path, table.schema)
        writer.write_table(table, row_group_size=row_group_rows)
    writer.close()
    return n_rises


# Run in a fresh process: prints the highest memory the process ever held.
# With "-" as the path nothing is read, which gives the cost of the imports.
_PEAK_MEMORY_OF_READING = """
import resource, sys
from alleleflux.scripts.analysis.gene_de_novo import read_cage_rises
if sys.argv[1] != "-":
    print("rises", len(read_cage_rises(sys.argv[1], ("fat", "ctl"))))
print("peak_kb", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
"""


def _reading_in_a_fresh_process(path):
    """-> (number of rises or None, the process's highest memory in bytes)."""
    done = subprocess.run(
        [sys.executable, "-c", _PEAK_MEMORY_OF_READING, str(path)],
        capture_output=True,
        text=True,
        check=True,
    )
    said = dict(line.split() for line in done.stdout.splitlines())
    rises = int(said["rises"]) if "rises" in said else None
    return rises, int(said["peak_kb"]) * 1024


class TestReadCageRises:
    """The rises straight from a mean-change FILE, without ever holding the
    whole table: a heavy genome's file has tens of millions of rows and only a
    few percent of them carry a rise."""

    def test_the_file_gives_the_rises_of_the_whole_table(self, tmp_path):
        """Every column, value, type and the row order as ``cage_rises`` gives
        them for the table read in one go; with pieces far smaller than the
        file's row groups and with pieces larger than the file."""
        path = tmp_path / "M_allele_frequency_changes_mean.parquet"
        n_rises = _write_mean_change_file(
            path, 6_000, rise_share=0.1, row_group_rows=700, seed=3
        )
        expected = cage_rises(pd.read_parquet(path), ("fat", "ctl"))
        assert len(expected) >= n_rises > 100  # a row can hold two rises (NaN aside)
        assert set(expected["replicate"]) == {f"cage{k}" for k in range(1, 7)}
        for batch_rows in (97, 700, 100_000):
            pd.testing.assert_frame_equal(
                read_cage_rises(path, ("fat", "ctl"), batch_rows=batch_rows), expected
            )

    def test_group_names_compare_as_text(self, tmp_path):
        mc = _mean_changes([("c1", "g1", 10, "cageA", 40, -0.3, 0.3, 0.0, 0.0)])
        path = tmp_path / "M_allele_frequency_changes_mean.parquet"
        mc.to_parquet(path, index=False)
        out = read_cage_rises(path, ("40", "AL"))
        assert len(out) == 1 and out.group.item() == "40"

    def test_a_file_without_any_rise_gives_an_empty_table(self, tmp_path):
        mc = _mean_changes([("c1", "g1", 10, "cageA", "fat", 0.0, 0.0, 0.0, 0.0)])
        path = tmp_path / "M_allele_frequency_changes_mean.parquet"
        mc.to_parquet(path, index=False)
        out = read_cage_rises(path, ("fat", "ctl"))
        assert out.empty
        pd.testing.assert_frame_equal(
            out, cage_rises(pd.read_parquet(path), ("fat", "ctl"))
        )

    def test_missing_diff_column_raises(self, tmp_path):
        mc = _mean_changes([("c1", "g1", 10, "cageA", "fat", -0.3, 0.3, 0.0, 0.0)])
        path = tmp_path / "M_allele_frequency_changes_mean.parquet"
        mc.drop(columns=["G_frequency_diff_mean"]).to_parquet(path, index=False)
        with pytest.raises(ValueError, match="G_frequency_diff_mean"):
            read_cage_rises(path, ("fat", "ctl"))

    def test_reading_takes_less_memory_than_the_table_held_once(self, tmp_path):
        """2 million rows, 2 % of them with a rise, in row groups of 100,000.

        The ceiling comes from what the job needs, not from what any version
        happens to use: the rises are a few percent of the rows, so reading
        them must cost less than holding the table ONCE as a plain table
        (the least a whole-table read can cost; with the labels turned into
        text and the copies made on the way it was about 400 bytes a row on a
        9.6 million-row table).  Measured as the highest memory of a fresh
        process that reads the file, minus that of one that only imports.
        """
        path = tmp_path / "M_allele_frequency_changes_mean.parquet"
        n_rises = _write_mean_change_file(
            path, 2_000_000, rise_share=0.02, row_group_rows=100_000, seed=9
        )
        table_held_once = int(pd.read_parquet(path).memory_usage(index=False).sum())
        _, imports_only = _reading_in_a_fresh_process("-")
        rises, reading = _reading_in_a_fresh_process(path)
        assert rises >= n_rises > 30_000  # the work was done
        added = reading - imports_only
        assert added < table_held_once, (
            f"reading the rises added {added / 1e6:.0f} MB; the whole table held "
            f"once is {table_held_once / 1e6:.0f} MB"
        )


def _sheet(rows):
    """rows: (sample_id, subjectID, replicate, group, time)."""
    return pd.DataFrame(
        rows, columns=["sample_id", "subjectID", "replicate", "group", "time"]
    )


class TestPairedSamples:
    def test_only_mice_with_both_timepoints_are_kept(self):
        sheet = _sheet(
            [
                ("m1_pre", "m1", "cageA", "fat", "pre"),
                ("m1_post", "m1", "cageA", "fat", "post"),
                ("m2_pre", "m2", "cageA", "fat", "pre"),  # no post sample
                ("m3_post", "m3", "cageB", "fat", "post"),  # no pre sample
                ("m4_pre", "m4", "cageB", "ctl", "pre"),
                ("m4_mid", "m4", "cageB", "ctl", "mid"),  # other timepoint, ignored
                ("m4_post", "m4", "cageB", "ctl", "post"),
            ]
        )
        out = paired_samples(sheet, "pre", "post")
        assert sorted(out.sample_id) == ["m1_post", "m1_pre", "m4_post", "m4_pre"]
        assert list(out.columns) == [
            "sample_id",
            "subjectID",
            "replicate",
            "group",
            "time",
        ]

    def test_a_mouse_sampled_twice_at_one_timepoint_raises(self):
        sheet = _sheet(
            [
                ("m1_pre", "m1", "cageA", "fat", "pre"),
                ("m1_pre_b", "m1", "cageA", "fat", "pre"),
                ("m1_post", "m1", "cageA", "fat", "post"),
            ]
        )
        with pytest.raises(ValueError, match="m1"):
            paired_samples(sheet, "pre", "post")


def _cache(rows, group="fat"):
    """rows: (sample_id, replicate, timepoint, contig, position, total_coverage)."""
    df = pd.DataFrame(
        rows,
        columns=[
            "sample_id",
            "replicate",
            "timepoint",
            "contig",
            "position",
            "total_coverage",
        ],
    )
    df["group"] = group
    return df


class TestCoverageMask:
    def test_readable_needs_a_deep_sample_at_both_timepoints(self):
        mask = CoverageMask({"c1": 12}, min_cov=5)
        mask.add(
            _cache(
                [
                    ("m1_pre", "cageA", "pre", "c1", 10, 5),
                    ("m1_post", "cageA", "post", "c1", 10, 4),
                    (
                        "m2_post",
                        "cageA",
                        "post",
                        "c1",
                        10,
                        7,
                    ),  # another mouse rescues post
                    ("m1_pre", "cageA", "pre", "c1", 11, 9),  # no post row at all
                    (
                        "m3_pre",
                        "cageB",
                        "pre",
                        "c1",
                        10,
                        50,
                    ),  # cage B has no post sample
                ]
            )
        )
        readable = mask.readable("pre", "post")
        assert set(readable) == {("fat", "cageA"), ("fat", "cageB")}
        assert np.flatnonzero(readable[("fat", "cageA")]["c1"]).tolist() == [10]
        assert not readable[("fat", "cageB")]["c1"].any()

    def test_the_same_replicate_letter_in_two_groups_is_two_cages(self):
        # the bundled data names the cages of both groups A..D
        mask = CoverageMask({"c1": 4}, min_cov=5)
        mask.add(_cache([("f1_pre", "A", "pre", "c1", 1, 6)], group="fat"))
        mask.add(_cache([("f1_post", "A", "post", "c1", 1, 6)], group="fat"))
        mask.add(_cache([("c1_pre", "A", "pre", "c1", 2, 6)], group="ctl"))
        mask.add(_cache([("c1_post", "A", "post", "c1", 2, 6)], group="ctl"))
        readable = mask.readable("pre", "post")
        assert np.flatnonzero(readable[("fat", "A")]["c1"]).tolist() == [1]
        assert np.flatnonzero(readable[("ctl", "A")]["c1"]).tolist() == [2]

    def test_rows_arrive_in_batches_and_accumulate(self):
        mask = CoverageMask({"c1": 4}, min_cov=5)
        mask.add(_cache([("m1_pre", "cageA", "pre", "c1", 2, 6)]))
        mask.add(_cache([("m1_post", "cageA", "post", "c1", 2, 6)]))
        mask.add(_cache([("m1_post", "cageA", "post", "c1", 3, 6)]))
        readable = mask.readable("pre", "post")
        assert np.flatnonzero(readable[("fat", "cageA")]["c1"]).tolist() == [2]

    def test_position_beyond_the_contig_raises(self):
        mask = CoverageMask({"c1": 4}, min_cov=5)
        with pytest.raises(ValueError, match="c1"):
            mask.add(_cache([("m1_pre", "cageA", "pre", "c1", 4, 6)]))

    def test_unknown_contig_raises(self):
        mask = CoverageMask({"c1": 4}, min_cov=5)
        with pytest.raises(ValueError, match="c9"):
            mask.add(_cache([("m1_pre", "cageA", "pre", "c9", 0, 6)]))


def _genes(rows):
    """rows: (gene_id, contig, start, end) with 0-based inclusive coordinates."""
    return pd.DataFrame(rows, columns=["gene_id", "contig", "start", "end"])


class TestCoveredBp:
    def test_covered_bp_counts_readable_positions_inside_the_gene(self):
        readable = {("fat", "cageA"): {"c1": np.zeros(300, dtype=bool)}}
        readable[("fat", "cageA")]["c1"][[99, 100, 150, 201]] = True
        genes = _genes([("g1", "c1", 100, 200)])
        out = covered_bp_by_gene(readable, genes)
        assert out.to_dict("records") == [
            {"group": "fat", "replicate": "cageA", "gene_id": "g1", "covered_bp": 2}
        ]
        assert covered_bp_total(readable).to_dict("records") == [
            {"group": "fat", "replicate": "cageA", "covered_bp_total": 4}
        ]

    def test_every_gene_and_cage_gets_a_row_even_at_zero(self):
        readable = {
            ("fat", "A"): {
                "c1": np.ones(10, dtype=bool),
                "c2": np.zeros(10, dtype=bool),
            },
            ("ctl", "A"): {
                "c1": np.zeros(10, dtype=bool),
                "c2": np.zeros(10, dtype=bool),
            },
        }
        genes = _genes([("g1", "c1", 0, 9), ("g2", "c2", 0, 4)])
        out = covered_bp_by_gene(readable, genes)
        key = ["group", "replicate", "gene_id"]
        assert out.set_index(key)["covered_bp"].to_dict() == {
            ("fat", "A", "g1"): 10,
            ("fat", "A", "g2"): 0,
            ("ctl", "A", "g1"): 0,
            ("ctl", "A", "g2"): 0,
        }
        totals = covered_bp_total(readable).set_index(["group", "replicate"])
        assert totals["covered_bp_total"].to_dict() == {
            ("fat", "A"): 10,
            ("ctl", "A"): 0,
        }

    def test_gene_on_a_contig_the_mask_does_not_know_raises(self):
        readable = {("fat", "cageA"): {"c1": np.ones(10, dtype=bool)}}
        with pytest.raises(ValueError, match="c7"):
            covered_bp_by_gene(readable, _genes([("g1", "c7", 0, 4)]))


# ---------------------------------------------------------------------------
# Task 2: per-cage classification through the Phase 2 rules
# ---------------------------------------------------------------------------

from alleleflux.scripts.analysis.ani.null_model import build_error_model
from alleleflux.scripts.analysis.baseline_presence import Timepoints
from alleleflux.scripts.analysis.gene_de_novo import (
    RISE_COLUMNS,
    SiteEvidenceGatherer,
    classify_cage_rises,
    is_event,
)

MODEL = build_error_model(min_base_quality=30, fdr=1e-6)
TPS = Timepoints("pre", "post")
PERIOD = "pre_post"
# Three cages: fat/cageA holds m1 + m2, fat/cageB holds m3, ctl/cageC holds m9.
MICE = {
    "m1": ("cageA", "fat"),
    "m2": ("cageA", "fat"),
    "m3": ("cageB", "fat"),
    "m9": ("cageC", "ctl"),
}
DATES = {"pre": "2024-01-15", "post": "2024-04-15"}


def _sheet_rows():
    rows = []
    for mouse, (rep, group) in MICE.items():
        for tp in ("pre", "post"):
            rows.append((f"{mouse}_{tp}", mouse, rep, group, tp, DATES[tp]))
    return pd.DataFrame(
        rows,
        columns=[
            "sample_id",
            "subjectID",
            "replicate",
            "group",
            "time",
            "collection_date",
        ],
    )


def _rows(counts):
    """counts: {(mouse, tp, position): (A, C, G, T)} -> cache rows for contig c1."""
    recs = []
    for (mouse, tp, pos), (a, c, g, t) in counts.items():
        rep, group = MICE[mouse]
        recs.append(
            {
                "contig": "c1",
                "position": pos,
                "sample_id": f"{mouse}_{tp}",
                "subjectID": mouse,
                "replicate": rep,
                "group": group,
                "timepoint": tp,
                "A": a,
                "C": c,
                "G": g,
                "T": t,
                "total_coverage": a + c + g + t,
            }
        )
    return pd.DataFrame(recs)


def _background(positions, mice=MICE, tps=("pre", "post"), depth=40):
    """Every mouse at every timepoint: ``depth`` reads of A, nothing else."""
    return {(m, tp, p): (depth, 0, 0, 0) for m in mice for tp in tps for p in positions}


def _rise(rep, group, pos, allele="T"):
    return {
        "contig": "c1",
        "position": pos,
        "gene_id": "g1",
        "replicate": rep,
        "group": group,
        "allele": allele,
        "diff_mean": 0.5,
        "subjectID_count": 1,
    }


def _turnover(verdicts):
    """verdicts: {mouse: True/False/None} -> the per-mouse turnover table."""
    return pd.DataFrame(
        {
            "subjectID": list(verdicts),
            "transition": PERIOD,
            "sample_t2": [f"{m}_post" for m in verdicts],
            "dominant_strain_change": [
                pd.NA if v is None else v for v in verdicts.values()
            ],
        }
    )


def gather_site_evidence(batches, rises, *, model, min_freq, min_cov):
    """Every frame of ``batches`` through one ``SiteEvidenceGatherer``: what the
    worker does when it keeps every candidate row (no site dropped)."""
    gatherer = SiteEvidenceGatherer(
        rises, model=model, min_freq=min_freq, min_cov=min_cov
    )
    for batch in batches:
        gatherer.add(batch)
    return gatherer.finish()


def _classify_rows(
    rises, rows, sheet, *, model, min_freq, min_cov, pieces=None, **kwargs
):
    """The worker's two steps on test rows: cache rows -> compact evidence -> verdicts.

    ``rows`` is one frame of cache rows; ``pieces`` (a list of frames) replaces
    it when a test wants the rows to arrive in several batches.  The presence
    rule's three settings go to the gathering step, everything else to the
    classifier.
    """
    evidence = gather_site_evidence(
        [rows] if pieces is None else pieces,
        rises,
        model=model,
        min_freq=min_freq,
        min_cov=min_cov,
    )
    return classify_cage_rises(rises, evidence, sheet, **kwargs)


def _classify(rises, counts, **over):
    kwargs = dict(
        mag_id="M",
        tps=TPS,
        scope="cohort",
        model=MODEL,
        min_freq=0.05,
        min_cov=5,
        window_bp=1000,
        max_neighbours=0,
        strain_gate="none",
        min_determined_carriers=1,
        turnover=None,
    )
    kwargs.update(over)
    return _classify_rows(pd.DataFrame(rises), _rows(counts), _sheet_rows(), **kwargs)


class TestClassifyCageRises:
    def test_standing_allele_is_not_an_event(self):
        counts = _background([2000])
        counts[("m9", "pre", 2000)] = (
            34,
            0,
            0,
            6,
        )  # another group's mouse had T before
        counts[("m1", "post", 2000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 2000)], counts)
        assert out["origin"].tolist() == ["standing_variation"]
        assert out["carriers"].item() == "m1"
        assert out["n_baseline_samples_present"].item() == 1
        assert not is_event(out["origin"], "exclude").any()

    def test_lone_de_novo_in_one_cage_is_an_event(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 3000)], counts)
        assert out["origin"].tolist() == ["de_novo"]
        assert out["block_id"].item() == ""
        assert out["n_baseline_samples_covered"].item() == 4  # every pre row (cohort)
        assert is_event(out["origin"], "exclude").tolist() == [True]

    def test_a_whisper_at_baseline_is_de_novo_below_detection(self):
        counts = _background([3000])
        counts[("m2", "pre", 3000)] = (39, 0, 0, 1)  # 1 read of 40: under the bar
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 3000)], counts)
        assert out["origin"].item() == "de_novo_below_detection"
        assert is_event(out["origin"], "exclude").item()

    def test_two_rises_within_the_window_in_one_cage_are_a_block(self):
        counts = _background([1172, 1472])
        counts[("m1", "post", 1172)] = (20, 0, 0, 20)
        counts[("m1", "post", 1472)] = (20, 0, 0, 20)
        out = _classify(
            [_rise("cageA", "fat", 1172), _rise("cageA", "fat", 1472)], counts
        )
        assert out["origin"].tolist() == ["block_event", "block_event"]
        assert out["block_id"].nunique() == 1 and out["block_id"].iloc[0] != ""
        assert out["n_de_novo_neighbours"].tolist() == [1, 1]
        assert is_event(out["origin"], "exclude").tolist() == [False, False]
        assert is_event(out["origin"], "once").tolist() == [True, True]

    def test_the_same_positions_in_different_cages_are_not_neighbours(self):
        counts = _background([1172, 1472])
        counts[("m1", "post", 1172)] = (20, 0, 0, 20)
        counts[("m3", "post", 1472)] = (20, 0, 0, 20)
        out = _classify(
            [_rise("cageA", "fat", 1172), _rise("cageB", "fat", 1472)], counts
        )
        assert out["origin"].tolist() == ["de_novo", "de_novo"]
        assert out["block_id"].tolist() == ["", ""]

    def test_rise_without_a_present_carrier_is_not_present_later(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (39, 0, 0, 1)  # one read: below the bar
        out = _classify([_rise("cageA", "fat", 3000)], counts)
        assert out["origin"].item() == "not_present_later"
        assert out["carriers"].item() == ""
        assert not is_event(out["origin"], "once").item()

    def test_baseline_nobody_covered_is_not_an_event(self):
        counts = _background([3000], tps=("post",))
        counts.update(
            {(m, "pre", 3000): (2, 0, 0, 0) for m in MICE}
        )  # all under min_cov
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 3000)], counts)
        assert out["origin"].item() == "baseline_not_covered"
        assert out["n_baseline_samples_covered"].item() == 0

    def test_carrier_gate_one_clean_carrier_keeps_the_event(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        counts[("m2", "post", 3000)] = (20, 0, 0, 20)
        out = _classify(
            [_rise("cageA", "fat", 3000)],
            counts,
            strain_gate="carrier",
            turnover=_turnover({"m1": True, "m2": False}),
        )
        assert out["origin"].item() == "de_novo"
        assert out["carriers"].item() == "m1,m2"
        assert (
            out["n_carriers_determined"].item(),
            out["n_carriers_strain_changed"].item(),
        ) == (2, 1)

    def test_carrier_gate_every_carrier_changed_strain_is_new_strain(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify(
            [_rise("cageA", "fat", 3000)],
            counts,
            strain_gate="carrier",
            turnover=_turnover({"m1": True, "m2": False}),
        )
        assert out["origin"].item() == "new_strain"
        assert not is_event(out["origin"], "once").item()

    def test_carrier_gate_without_a_verdict_is_undetermined_not_counted(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        for turnover in (None, _turnover({"m1": None}), _turnover({"m2": False})):
            out = _classify(
                [_rise("cageA", "fat", 3000)],
                counts,
                strain_gate="carrier",
                turnover=turnover,
            )
            assert out["origin"].item() == "strain_undetermined"
            assert not is_event(out["origin"], "once").item()

    def test_gate_none_leaves_a_de_novo_event_alone(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 3000)], counts, strain_gate="none")
        assert out["origin"].item() == "de_novo"
        assert out["carrier_strain_status"].item() == ""

    @pytest.mark.parametrize("gate", ["group", "both"])
    def test_group_gates_are_refused(self, gate):
        counts = _background([3000])
        with pytest.raises(ValueError, match="strain_gate"):
            _classify([_rise("cageA", "fat", 3000)], counts, strain_gate=gate)

    def test_scope_decides_which_earlier_samples_count(self):
        # m3 (same group, other cage) had T before; m9 (other group) did not.
        counts = _background([3000])
        counts[("m3", "pre", 3000)] = (34, 0, 0, 6)
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        rise = [_rise("cageA", "fat", 3000)]
        assert (
            _classify(rise, counts, scope="cohort")["origin"].item()
            == "standing_variation"
        )
        assert (
            _classify(rise, counts, scope="comparison")["origin"].item()
            == "standing_variation"
        )
        assert (
            _classify(rise, counts, scope="own_group")["origin"].item()
            == "standing_variation"
        )
        assert _classify(rise, counts, scope="individual")["origin"].item() == "de_novo"
        # the carrier's own earlier sample had a whisper: individual says below detection
        counts[("m1", "pre", 3000)] = (39, 0, 0, 1)
        assert (
            _classify(rise, counts, scope="individual")["origin"].item()
            == "de_novo_below_detection"
        )

    def test_output_keeps_the_rise_columns_and_adds_the_verdict_columns(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        out = _classify([_rise("cageA", "fat", 3000)], counts)
        assert list(out.columns) == [
            "contig",
            "position",
            "gene_id",
            "replicate",
            "group",
            "allele",
            "diff_mean",
            "subjectID_count",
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

    def test_no_rises_gives_an_empty_frame_with_the_columns(self):
        out = _classify([], _background([3000]))
        assert out.empty and "origin" in out.columns


class TestIsEvent:
    def test_only_de_novo_flavours_count_and_blocks_follow_the_knob(self):
        origins = pd.Series(
            [
                "de_novo",
                "de_novo_below_detection",
                "block_event",
                "standing_variation",
                "new_strain",
                "strain_undetermined",
                "not_present_later",
                "baseline_not_covered",
            ]
        )
        assert is_event(origins, "exclude").tolist() == [
            True,
            True,
            False,
            False,
            False,
            False,
            False,
            False,
        ]
        assert is_event(origins, "once").tolist() == [
            True,
            True,
            True,
            False,
            False,
            False,
            False,
            False,
        ]

    def test_unknown_block_rule_raises(self):
        with pytest.raises(ValueError, match="block_rule"):
            is_event(pd.Series(["de_novo"]), "twice")


FIRST_SEEN = "first_seen_after_treatment_began"
MID_DATE = "2024-03-01"  # between pre (2024-01-15) and post (2024-04-15)


def _sheet_with_mid():
    """``_sheet_rows`` plus a sample of every mouse at a third timepoint
    ``mid``, dated between pre and post."""
    mid = pd.DataFrame(
        [
            (f"{m}_mid", m, rep, group, "mid", MID_DATE)
            for m, (rep, group) in MICE.items()
        ],
        columns=[
            "sample_id",
            "subjectID",
            "replicate",
            "group",
            "time",
            "collection_date",
        ],
    )
    return pd.concat([_sheet_rows(), mid], ignore_index=True)


def _classify_three_timepoints(rises, counts, pre_treatment):
    """``_classify`` on the three-timepoint sheet, cohort scope, blocks and gate off."""
    return _classify_rows(
        pd.DataFrame(rises),
        _rows(counts),
        _sheet_with_mid(),
        mag_id="M",
        tps=TPS,
        scope="cohort",
        model=MODEL,
        min_freq=0.05,
        min_cov=5,
        window_bp=1000,
        max_neighbours=10**6,
        strain_gate="none",
        min_determined_carriers=1,
        turnover=None,
        pre_treatment=pre_treatment,
    )


class TestFirstSeenAfterTreatment:
    """Pre-treatment timepoint: ``pre``.  ``mid`` (dated between pre and
    post) was sampled after treatment began.  T rises in cage A at 3000; m1
    carries it at post."""

    def _counts(self, mid_carrier=None, pre_carrier=None):
        counts = _background([3000], tps=("pre", "mid", "post"))
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        if mid_carrier:
            counts[(mid_carrier, "mid", 3000)] = (30, 0, 0, 10)
        if pre_carrier:
            counts[(pre_carrier, "pre", 3000)] = (30, 0, 0, 10)
        return counts

    def test_only_an_on_treatment_witness_carries_it(self):
        """m9 (another group) has T at mid and nobody has it at pre."""
        out = _classify_three_timepoints(
            [_rise("cageA", "fat", 3000)], self._counts(mid_carrier="m9"), ["pre"]
        )
        assert out["origin"].tolist() == [FIRST_SEEN]
        assert out["n_baseline_samples_present"].item() == 1
        assert out["n_baseline_samples_covered"].item() == 8  # 4 pre + 4 mid

    def test_a_pre_treatment_witness_carries_it_too(self):
        out = _classify_three_timepoints(
            [_rise("cageA", "fat", 3000)],
            self._counts(mid_carrier="m9", pre_carrier="m3"),
            ["pre"],
        )
        assert out["origin"].tolist() == ["standing_variation"]

    def test_no_witness_carries_it_is_still_de_novo(self):
        out = _classify_three_timepoints(
            [_rise("cageA", "fat", 3000)], self._counts(), ["pre"]
        )
        assert out["origin"].tolist() == ["de_novo"]

    def test_without_the_list_it_is_standing_variation(self):
        out = _classify_three_timepoints(
            [_rise("cageA", "fat", 3000)], self._counts(mid_carrier="m9"), None
        )
        assert out["origin"].tolist() == ["standing_variation"]

    def test_both_timepoints_pre_treatment_is_standing_variation(self):
        out = _classify_three_timepoints(
            [_rise("cageA", "fat", 3000)],
            self._counts(mid_carrier="m9"),
            ["pre", "mid"],
        )
        assert out["origin"].tolist() == ["standing_variation"]

    @pytest.mark.parametrize("block_rule", ["exclude", "once"])
    def test_it_is_never_an_event(self, block_rule):
        """Design D12: counting it would count one mutation again at every
        later timepoint and cage it spreads to."""
        assert not is_event(pd.Series([FIRST_SEEN]), block_rule).any()

    def test_it_never_joins_a_block_or_passes_the_strain_gate(self):
        """A de novo rise 100 bp away in the same cage: with the cluster rule
        ON (no neighbour tolerated) the de novo one stays a lone de novo and
        the first-seen one keeps its label, also under the carrier gate with
        a carrier that changed strain."""
        counts = _background([3000, 3100], tps=("pre", "mid", "post"))
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        counts[("m9", "mid", 3000)] = (30, 0, 0, 10)  # witness for 3000 only
        counts[("m1", "post", 3100)] = (20, 0, 0, 20)
        out = _classify_rows(
            pd.DataFrame([_rise("cageA", "fat", 3000), _rise("cageA", "fat", 3100)]),
            _rows(counts),
            _sheet_with_mid(),
            mag_id="M",
            tps=TPS,
            scope="cohort",
            model=MODEL,
            min_freq=0.05,
            min_cov=5,
            window_bp=1000,
            max_neighbours=0,
            strain_gate="carrier",
            min_determined_carriers=1,
            turnover=_turnover({"m1": True}),
            pre_treatment=["pre"],
        )
        assert out["origin"].tolist() == [FIRST_SEEN, "new_strain"]
        assert out["block_id"].tolist() == ["", ""]


class TestCohortWithoutDates:
    """A sheet with no collection_date cannot order a third timepoint against
    the comparison, and the sheet's row order says nothing (user 2026-11-02).
    Under ``cohort`` the baseline then narrows to the comparison's EARLIER
    timepoint, exactly like ``comparison``; a 'mid' sample listed first in the
    sheet must not become baseline just because it is listed first."""

    def _undated_sheet_mid_first(self):
        sheet = _sheet_rows().drop(columns=["collection_date"])
        mid = pd.DataFrame(
            [("m7_mid", "m7", "cageZ", "other", "mid")],
            columns=["sample_id", "subjectID", "replicate", "group", "time"],
        )
        return pd.concat([mid, sheet], ignore_index=True)  # mid listed FIRST

    def test_undated_cohort_uses_only_the_earlier_timepoint(self):
        counts = _background([3000])
        counts[("m1", "post", 3000)] = (20, 0, 0, 20)
        rows = _rows(counts)
        # a 'mid' sample of another group carries T; without dates nobody can
        # say whether mid is before post, so it must not be baseline
        mid_row = rows.iloc[[0]].copy()
        mid_row.loc[
            :, ["sample_id", "subjectID", "replicate", "group", "timepoint"]
        ] = ["m7_mid", "m7", "cageZ", "other", "mid"]
        mid_row.loc[:, ["A", "C", "G", "T", "total_coverage"]] = [30, 0, 0, 10, 40]
        rows = pd.concat([rows, mid_row], ignore_index=True)
        out = _classify_rows(
            pd.DataFrame([_rise("cageA", "fat", 3000)]),
            rows,
            self._undated_sheet_mid_first(),
            mag_id="M",
            tps=TPS,
            scope="cohort",
            model=MODEL,
            min_freq=0.05,
            min_cov=5,
            window_bp=1000,
            max_neighbours=0,
            strain_gate="none",
            min_determined_carriers=1,
            turnover=None,
        )
        assert out["origin"].item() == "de_novo"
        assert out["n_baseline_samples_covered"].item() == 4  # the four pre rows only


# ---------------------------------------------------------------------------
# Task 3: gene tables
# ---------------------------------------------------------------------------

from alleleflux.scripts.analysis.gene_de_novo import gene_tables, load_genes

# A 9-base gene: ATG GGA TGG = M G W; repeated to build the three test genes.
CODING = "ATGGGATGG"


class TestLoadGenes:
    def test_prodigal_headers_become_zero_based_rows_with_sequences(self, tmp_path):
        fasta = tmp_path / "genes.fna"
        fasta.write_text(
            ">c1_1 # 101 # 109 # 1 # ID=1_1;partial=00\n"
            + CODING
            + "\n>c1_2 # 201 # 209 # -1 # ID=1_2;partial=00\n"
            + CODING
            + "\n"
        )
        genes = load_genes(str(fasta))
        assert genes[["gene_id", "contig", "start", "end", "strand", "length"]].to_dict(
            "records"
        ) == [
            {
                "gene_id": "c1_1",
                "contig": "c1",
                "start": 100,
                "end": 108,
                "strand": 1,
                "length": 9,
            },
            {
                "gene_id": "c1_2",
                "contig": "c1",
                "start": 200,
                "end": 208,
                "strand": -1,
                "length": 9,
            },
        ]
        assert genes["sequence"].tolist() == [CODING, CODING]

    def test_a_sequence_whose_length_disagrees_with_the_header_raises(self, tmp_path):
        fasta = tmp_path / "genes.fna"
        fasta.write_text(">c1_1 # 101 # 112 # 1 # ID=1_1\n" + CODING + "\n")
        with pytest.raises(ValueError, match="c1_1"):
            load_genes(str(fasta))


def _genes_frame():
    # three genes on a 1,200 bp contig: g1 100..399 (+), g2 400..699 (-), g3 700..999 (+)
    seq = (CODING * 34)[:300]  # 300 bases = 100 codons; codon k starts at 3k
    return pd.DataFrame(
        [
            ("g1", "c1", 100, 399, 1, seq),
            ("g2", "c1", 400, 699, -1, seq),
            ("g3", "c1", 700, 999, 1, seq),
        ],
        columns=["gene_id", "contig", "start", "end", "strand", "sequence"],
    ).assign(length=300)


def _event(group, rep, pos, gene, alt, origin="de_novo"):
    return {
        "contig": "c1",
        "position": pos,
        "gene_id": gene,
        "replicate": rep,
        "group": group,
        "allele": alt,
        "origin": origin,
    }


def _readable(spec):
    """spec: {(group, rep): slice-or-None} -> readable dict over the 1,200 bp contig."""
    out = {}
    for cage, readable in spec.items():
        arr = np.zeros(1200, dtype=bool)
        if readable is not None:
            arr[readable] = True
        out[cage] = {"c1": arr}
    return out


CAGES = pd.DataFrame(
    [("fat", "A"), ("fat", "B"), ("ctl", "C")], columns=["group", "replicate"]
)


def _overlapping_genes_frame():
    # g1 100..399 and g2 380..699 share the 20 bases 380..399; g3 700..999 stands alone.
    # The profiles name a shared position with both ids joined by a comma.
    genes = _genes_frame()
    genes.loc[genes["gene_id"] == "g2", "start"] = 380
    return genes


class TestGeneTables:
    def _run(self, events, readable, genes=None, **over):
        kwargs = dict(mag_id="M", block_rule="exclude", min_gene_covered_fraction=0.0)
        kwargs.update(over)
        return gene_tables(
            pd.DataFrame(events),
            readable,
            _genes_frame() if genes is None else genes,
            CAGES,
            **kwargs,
        )

    def test_counts_rates_and_totals_pin_the_arithmetic(self):
        # two events in g1 (150, 160), one between genes (1100), one in g2 (450)
        events = [
            _event("fat", "A", 150, "g1", "G"),
            _event("fat", "A", 160, "g1", "C"),
            _event("fat", "A", 1100, "", "T"),
            _event("fat", "B", 450, "g2", "G"),
        ]
        readable = _readable(
            {
                ("fat", "A"): slice(0, 1200),
                ("fat", "B"): slice(0, 600),
                ("ctl", "C"): slice(0, 1200),
            }
        )
        gene_cage, totals = self._run(events, readable)
        gc = gene_cage.set_index(["group", "replicate", "gene_id"])
        row = gc.loc[("fat", "A", "g1")]
        assert row.n_de_novo == 2
        assert (row.covered_bp, row.gene_length, row.covered_fraction) == (
            300,
            300,
            1.0,
        )
        assert row.rate == pytest.approx(2 / 300) and row.entered
        row = gc.loc[("fat", "B", "g2")]
        assert (row.n_de_novo, row.covered_bp) == (1, 200)  # 400..599 readable
        assert row.covered_fraction == pytest.approx(200 / 300)
        row = gc.loc[("fat", "B", "g3")]
        assert row.covered_bp == 0 and np.isnan(row.rate) and not row.entered
        assert len(gene_cage) == 9  # 3 genes x 3 cages, zeros kept
        assert gene_cage["n_de_novo"].sum() == 3  # the intergenic one is in no gene
        tot = totals.set_index(["group", "replicate"])
        assert tot.loc[("fat", "A")].to_dict() == {
            "mag_id": "M",
            "n_de_novo_total": 3,
            "covered_bp_total": 1200,
        }
        assert tot.loc[("fat", "B")].to_dict() == {
            "mag_id": "M",
            "n_de_novo_total": 1,
            "covered_bp_total": 600,
        }
        assert tot.loc[("ctl", "C")].to_dict() == {
            "mag_id": "M",
            "n_de_novo_total": 0,
            "covered_bp_total": 1200,
        }

    def test_block_rule_decides_whether_blocks_count(self):
        events = [
            _event("fat", "A", 150, "g1", "G", origin="block_event"),
            _event("fat", "A", 160, "g1", "C", origin="block_event"),
            _event("fat", "A", 180, "g1", "G", origin="standing_variation"),
        ]
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gc, tot = self._run(events, readable)
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "A", "g1")]
        assert (row.n_de_novo, row.n_block_excluded) == (0, 2)
        assert (
            tot.set_index(["group", "replicate"]).loc[("fat", "A"), "n_de_novo_total"]
            == 0
        )
        gc, tot = self._run(events, readable, block_rule="once")
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "A", "g1")]
        assert (row.n_de_novo, row.n_block_excluded) == (2, 0)
        assert (
            tot.set_index(["group", "replicate"]).loc[("fat", "A"), "n_de_novo_total"]
            == 2
        )

    def test_covered_fraction_knob_drops_a_sliver(self):
        events = [_event("fat", "B", 450, "g2", "G")]
        readable = _readable(
            {("fat", "A"): None, ("fat", "B"): slice(0, 600), ("ctl", "C"): None}
        )
        gc, _ = self._run(events, readable, min_gene_covered_fraction=0.8)
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "B", "g2")]
        # 200 of 300 bases searched is under the 0.8 bar: the cage does not
        # enter for this gene, and its event is not counted
        assert not row.entered and row.covered_bp == 0 and row.n_de_novo == 0
        assert row.covered_fraction == pytest.approx(200 / 300)  # still reported
        assert np.isnan(row.rate)

    def test_cage_with_nothing_readable_appears_with_zeros(self):
        readable = _readable(
            {("fat", "A"): slice(0, 1200)}
        )  # B and C not in the mask at all
        gc, tot = self._run([], readable)
        assert len(gc) == 9
        sub = gc[(gc.group == "ctl") & (gc.replicate == "C")]
        assert (
            (sub.covered_bp == 0).all()
            and (~sub.entered).all()
            and sub.rate.isna().all()
        )
        assert tot.set_index(["group", "replicate"]).loc[("ctl", "C")].to_dict() == {
            "mag_id": "M",
            "n_de_novo_total": 0,
            "covered_bp_total": 0,
        }

    def test_an_event_in_an_unknown_gene_raises(self):
        with pytest.raises(ValueError, match="g9"):
            self._run(
                [_event("fat", "A", 150, "g9", "G")],
                _readable({("fat", "A"): slice(0, 1200)}),
            )

    def test_an_event_inside_two_overlapping_genes_counts_for_each_of_them(self):
        # 150 is in g1 only, 390 in the shared stretch (named "g2,g1"), 500 in g2 only
        events = [
            _event("fat", "A", 150, "g1", "G"),
            _event("fat", "A", 390, "g2,g1", "C"),
            _event("fat", "A", 500, "g2", "T"),
        ]
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gene_cage, totals = self._run(
            events, readable, genes=_overlapping_genes_frame()
        )
        gc = gene_cage.set_index(["group", "replicate", "gene_id"])
        # each gene's bases include the shared 20, so each gene's count includes
        # the event that sits in them
        g1, g2 = gc.loc[("fat", "A", "g1")], gc.loc[("fat", "A", "g2")]
        assert (g1.n_de_novo, g1.covered_bp) == (2, 300)
        assert (g2.n_de_novo, g2.covered_bp) == (2, 320)
        assert g1.rate == pytest.approx(2 / 300) and g2.rate == pytest.approx(2 / 320)
        assert gc.loc[("fat", "A", "g3")].n_de_novo == 0
        # the cage's own total counts every event once: 3, not the 4 the genes sum to
        tot = totals.set_index(["group", "replicate"]).loc[("fat", "A")]
        assert (tot.n_de_novo_total, tot.covered_bp_total) == (3, 1200)
        assert gene_cage["n_de_novo"].sum() == 4

    def test_the_order_of_the_two_names_does_not_matter(self):
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        tables = [
            self._run(
                [_event("fat", "A", 390, name, "C")],
                readable,
                genes=_overlapping_genes_frame(),
            )
            for name in ("g1,g2", "g2,g1")
        ]
        pd.testing.assert_frame_equal(tables[0][0], tables[1][0])
        pd.testing.assert_frame_equal(tables[0][1], tables[1][1])

    def test_a_shared_event_counts_only_for_the_gene_the_cage_entered(self):
        # readable 0..449: all 300 bases of g1, but only 70 of g2's 320 (380..449)
        events = [_event("fat", "A", 390, "g2,g1", "C")]
        readable = _readable(
            {("fat", "A"): slice(0, 450), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gc, tot = self._run(
            events,
            readable,
            genes=_overlapping_genes_frame(),
            min_gene_covered_fraction=0.8,
        )
        gc = gc.set_index(["group", "replicate", "gene_id"])
        assert gc.loc[("fat", "A", "g1")].n_de_novo == 1
        g2 = gc.loc[("fat", "A", "g2")]
        assert not g2.entered and g2.n_de_novo == 0  # 70 / 320 is under the bar
        assert (
            tot.set_index(["group", "replicate"]).loc[("fat", "A"), "n_de_novo_total"]
            == 1
        )

    def test_a_block_inside_two_overlapping_genes_follows_the_knob_in_each(self):
        events = [
            _event("fat", "A", 385, "g2,g1", "G", origin="block_event"),
            _event("fat", "A", 390, "g2,g1", "C", origin="block_event"),
        ]
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gc, tot = self._run(events, readable, genes=_overlapping_genes_frame())
        gc = gc.set_index(["group", "replicate", "gene_id"])
        for gene in ("g1", "g2"):
            row = gc.loc[("fat", "A", gene)]
            assert (row.n_de_novo, row.n_block_excluded) == (0, 2)
        gc, tot = self._run(
            events, readable, genes=_overlapping_genes_frame(), block_rule="once"
        )
        gc = gc.set_index(["group", "replicate", "gene_id"])
        for gene in ("g1", "g2"):
            row = gc.loc[("fat", "A", gene)]
            assert (row.n_de_novo, row.n_block_excluded) == (2, 0)
        assert (
            tot.set_index(["group", "replicate"]).loc[("fat", "A"), "n_de_novo_total"]
            == 2
        )

    def test_one_unknown_name_inside_a_two_gene_id_still_raises(self):
        # "g1" is in the gene file, "g9" is not: the pair must not slip through
        with pytest.raises(ValueError, match="'g9'"):
            self._run(
                [_event("fat", "A", 390, "g1,g9", "G")],
                _readable({("fat", "A"): slice(0, 1200)}),
                genes=_overlapping_genes_frame(),
            )

    def test_counting_does_not_change_the_events_it_was_given(self):
        events = pd.DataFrame([_event("fat", "A", 390, "g2,g1", "C")])
        before = events.copy()
        gene_tables(
            events,
            _readable({("fat", "A"): slice(0, 1200)}),
            _overlapping_genes_frame(),
            CAGES,
            mag_id="M",
            block_rule="exclude",
            min_gene_covered_fraction=0.0,
        )
        # the events file keeps the id exactly as the profile wrote it
        pd.testing.assert_frame_equal(events, before)

    # ---- the strict count: of the counted events, those worded exactly
    # "de_novo" (no covered earlier sample holds a single read of the allele).
    # It sits beside n_de_novo and is reported only; no test reads it.
    def test_strict_count_is_the_de_novo_word_alone(self):
        # g1 in cage A: a clean de novo (150), one with a stray earlier read
        # under the bar (160) and one standing variant (170, never counted).
        # g2 in cage B: only a below-the-bar one (450).
        events = [
            _event("fat", "A", 150, "g1", "G"),
            _event("fat", "A", 160, "g1", "C", origin="de_novo_below_detection"),
            _event("fat", "A", 170, "g1", "T", origin="standing_variation"),
            _event("fat", "B", 450, "g2", "G", origin="de_novo_below_detection"),
        ]
        readable = _readable(
            {
                ("fat", "A"): slice(0, 1200),
                ("fat", "B"): slice(0, 1200),
                ("ctl", "C"): slice(0, 1200),
            }
        )
        gene_cage, totals = self._run(events, readable)
        # the new column sits right after the count it is a part of
        assert (
            GENE_CAGE_COLUMNS.index("n_de_novo_strict")
            == GENE_CAGE_COLUMNS.index("n_de_novo") + 1
        )
        assert list(gene_cage.columns) == GENE_CAGE_COLUMNS
        gc = gene_cage.set_index(["group", "replicate", "gene_id"])
        in_a = gc.loc[("fat", "A", "g1")]
        assert (in_a.n_de_novo, in_a.n_de_novo_strict) == (2, 1)
        in_b = gc.loc[("fat", "B", "g2")]
        assert (in_b.n_de_novo, in_b.n_de_novo_strict) == (1, 0)
        # the other seven rows hold no event of either word
        assert gene_cage["n_de_novo"].sum() == 3
        assert gene_cage["n_de_novo_strict"].sum() == 1
        assert (gene_cage["n_de_novo_strict"] <= gene_cage["n_de_novo"]).all()
        # a sub-count only: the rate and the cage total still use both words
        # (cage A: 2 events over g1's 300 bases, 2 in the genome)
        assert in_a.rate == pytest.approx(2 / 300)
        assert in_b.rate == pytest.approx(1 / 300)
        tot = totals.set_index(["group", "replicate"])
        assert tot.loc[("fat", "A"), "n_de_novo_total"] == 2
        assert tot.loc[("fat", "B"), "n_de_novo_total"] == 1

    def test_a_block_row_counted_once_is_never_strict(self):
        # under block_rule "once" a block row is a counted event, but its word
        # is "block_event", so it is not a strict de novo
        events = [
            _event("fat", "A", 150, "g1", "G", origin="block_event"),
            _event("fat", "A", 160, "g1", "C", origin="block_event"),
        ]
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gc, _ = self._run(events, readable, block_rule="once")
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "A", "g1")]
        assert (row.n_de_novo, row.n_de_novo_strict) == (2, 0)
        gc, _ = self._run(events, readable)  # the default rule drops the block
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "A", "g1")]
        assert (row.n_de_novo, row.n_de_novo_strict, row.n_block_excluded) == (0, 0, 2)

    def test_a_strict_event_inside_two_overlapping_genes_is_strict_for_each(self):
        # 150 (g1) and 500 (g2) carry the weaker word; 390 sits in the stretch
        # both genes share and is a clean de novo: strict for g1 AND for g2
        events = [
            _event("fat", "A", 150, "g1", "G", origin="de_novo_below_detection"),
            _event("fat", "A", 390, "g2,g1", "C"),
            _event("fat", "A", 500, "g2", "T", origin="de_novo_below_detection"),
        ]
        readable = _readable(
            {("fat", "A"): slice(0, 1200), ("fat", "B"): None, ("ctl", "C"): None}
        )
        gene_cage, _ = self._run(events, readable, genes=_overlapping_genes_frame())
        gc = gene_cage.set_index(["group", "replicate", "gene_id"])
        for gene in ("g1", "g2"):
            row = gc.loc[("fat", "A", gene)]
            assert (row.n_de_novo, row.n_de_novo_strict) == (2, 1)
        # one strict event, named by two genes
        assert gene_cage["n_de_novo_strict"].sum() == 2

    def test_a_cage_that_did_not_enter_reports_strict_zero(self):
        # cage B reads 200 of g2's 300 bases; with the bar at 0.8 it does not
        # enter for g2, so its clean de novo there is in neither count
        events = [_event("fat", "B", 450, "g2", "G")]
        readable = _readable(
            {("fat", "A"): None, ("fat", "B"): slice(0, 600), ("ctl", "C"): None}
        )
        gc, _ = self._run(events, readable, min_gene_covered_fraction=0.8)
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "B", "g2")]
        assert not row.entered
        assert (row.n_de_novo, row.n_de_novo_strict) == (0, 0)
        gc, _ = self._run(events, readable)  # bar at 0: the cage enters
        row = gc.set_index(["group", "replicate", "gene_id"]).loc[("fat", "B", "g2")]
        assert (row.n_de_novo, row.n_de_novo_strict) == (1, 1)


# ---------------------------------------------------------------------------
# Task 6: the classifier in bulk, and the CLI end to end
# ---------------------------------------------------------------------------

import os
import subprocess
import sys

from alleleflux.scripts.analysis.baseline_presence import (
    assess_rows,
    baseline_cutoff,
    baseline_rows,
)
from alleleflux.scripts.analysis.gene_de_novo import (
    CAGE_TOTAL_COLUMNS,
    EVENT_COLUMNS,
    GENE_CAGE_COLUMNS,
)
from alleleflux.scripts.statistics.poisson_rate_tests import result_columns


def _reference_origin(rises, rows, sheet, scope, pre_treatment=None):
    """Stages 1-3 the slow way: Phase 2's functions called once per candidate.

    With ``pre_treatment`` (timepoints sampled before treatment began) an
    allele some baseline row carries is standing only when one of those rows
    is at a pre-treatment timepoint; otherwise it is first seen after
    treatment began.

    The oracle for the bulk implementation; written out in full here so a
    change to ``baseline_rows`` / ``baseline_cutoff`` / ``assess_rows`` that
    the bulk path does not mirror shows up as a red test, not a silent drift.
    """
    rows = rows.copy()
    rows["time"] = rows["timepoint"]
    dates = sheet.set_index("sample_id")["collection_date"]
    rows["collection_date"] = dates.reindex(rows["sample_id"]).to_numpy()
    out = []
    for r in rises.itertuples(index=False):
        site = rows[(rows["contig"] == r.contig) & (rows["position"] == r.position)]
        site = pd.concat([site, assess_rows(site, r.allele, MODEL, 0.05, 5)], axis=1)
        later = site[
            (site["time"] == "post")
            & (site["group"] == r.group)
            & (site["replicate"] == r.replicate)
        ]
        carriers = set(later.loc[later["allele_present"], "subjectID"])
        if not carriers:
            out.append("not_present_later")
            continue
        pool = site[site["group"] == r.group] if scope == "own_group" else site
        t0 = baseline_rows(pool, scope, TPS, carriers, baseline_cutoff(later))
        t0 = t0[t0["allele_status"] != "not_covered"]
        if t0.empty:
            out.append("baseline_not_covered")
        elif t0["allele_present"].any():
            carrying = t0[t0["allele_present"]]
            if pre_treatment is None or carrying["time"].isin(pre_treatment).any():
                out.append("standing_variation")
            else:
                out.append("first_seen_after_treatment_began")
        elif (t0["allele_status"] == "below_detection").any():
            out.append("de_novo_below_detection")
        else:
            out.append("de_novo")
    return out


class TestClassifyInBulk:
    """The bulk classifier gives the per-candidate answer at every site."""

    @pytest.mark.parametrize(
        "scope", ["cohort", "comparison", "own_group", "individual"]
    )
    def test_bulk_verdicts_match_the_per_candidate_oracle(self, scope):
        rng = np.random.default_rng(7)
        positions = list(range(100, 160))
        counts = {}
        for m in MICE:
            for tp in ("pre", "post"):
                for p in positions:
                    # mostly A with a sprinkle of every other letter, so every
                    # verdict word (present / below / absent / not_covered)
                    # occurs somewhere in the grid
                    depth = int(rng.choice([2, 8, 20, 40, 60]))
                    other = rng.integers(0, 4, size=3)
                    a = max(depth - int(other.sum()), 0)
                    counts[(m, tp, p)] = (
                        a,
                        int(other[0]),
                        int(other[1]),
                        int(other[2]),
                    )
        rises = [
            _rise(rep, group, p, allele)
            for p in positions
            for (rep, group) in {("cageA", "fat"), ("cageB", "fat"), ("cageC", "ctl")}
            for allele in ("C", "G", "T")
        ]
        # blocks off (no cap on neighbours), gate off: stages 1-3 alone
        out = _classify(
            rises, counts, scope=scope, max_neighbours=10**6, strain_gate="none"
        )
        expected = _reference_origin(
            pd.DataFrame(rises), _rows(counts), _sheet_rows(), scope
        )
        assert out["origin"].tolist() == expected
        # the grid exercises more than one verdict word (not a trivially uniform case)
        assert len(set(out["origin"])) >= 3

    @pytest.mark.parametrize("pre_treatment", [["pre"], ["mid"], ["pre", "mid"]])
    def test_three_labels_match_the_oracle_on_a_three_timepoint_grid(
        self, pre_treatment
    ):
        """Random reads for every mouse at pre, mid and post (mid dated
        between the two), cohort scope.  The bulk classifier and the
        per-candidate oracle must give the same label at every candidate,
        whichever timepoints are called pre-treatment."""
        rng = np.random.default_rng(11)
        positions = list(range(100, 160))
        counts = {}
        for m in MICE:
            for tp in ("pre", "mid", "post"):
                for p in positions:
                    depth = int(rng.choice([2, 8, 20, 40, 60]))
                    # mostly clean piles, so that "nobody carried it" and
                    # "one class carried it" both occur often
                    other = rng.integers(0, 4, size=3) * (rng.random(3) < 0.2)
                    a = max(depth - int(other.sum()), 0)
                    counts[(m, tp, p)] = (
                        a,
                        int(other[0]),
                        int(other[1]),
                        int(other[2]),
                    )
        rises = [
            _rise(rep, group, p, allele)
            for p in positions
            for (rep, group) in {("cageA", "fat"), ("cageB", "fat"), ("cageC", "ctl")}
            for allele in ("C", "G", "T")
        ]
        out = _classify_three_timepoints(rises, counts, pre_treatment)
        expected = _reference_origin(
            pd.DataFrame(rises),
            _rows(counts),
            _sheet_with_mid(),
            "cohort",
            pre_treatment,
        )
        assert out["origin"].tolist() == expected
        labels = set(expected)
        assert "standing_variation" in labels
        if pre_treatment != ["pre", "mid"]:
            assert "first_seen_after_treatment_began" in labels
        else:  # every witness is pre-treatment: the third label cannot occur
            assert "first_seen_after_treatment_began" not in labels


class TestGatherSiteEvidence:
    """The cache rows are read in batches and each row is kept as a few small
    numbers.  A large MAG has more than a hundred million (site, sample) rows
    at its candidate sites; kept as table rows with text labels they ran the
    cohort jobs out of memory."""

    def _grid(self, seed=3):
        """Random reads for every mouse at pre and post, positions 100..139."""
        rng = np.random.default_rng(seed)
        counts = {}
        for m in MICE:
            for tp in ("pre", "post"):
                for p in range(100, 140):
                    depth = int(rng.choice([2, 8, 20, 40, 60]))
                    other = rng.integers(0, 4, size=3) * (rng.random(3) < 0.3)
                    counts[(m, tp, p)] = (
                        max(depth - int(other.sum()), 0),
                        int(other[0]),
                        int(other[1]),
                        int(other[2]),
                    )
        rises = [
            _rise(rep, group, p, allele)
            for p in range(100, 140)
            for (rep, group) in [("cageA", "fat"), ("cageB", "fat"), ("cageC", "ctl")]
            for allele in ("C", "G", "T")
        ]
        return pd.DataFrame(rises), _rows(counts)

    _KNOBS = dict(
        mag_id="M",
        tps=TPS,
        scope="cohort",
        model=MODEL,
        min_freq=0.05,
        min_cov=5,
        window_bp=1000,
        max_neighbours=0,  # the cluster rule ON: blocks are part of the comparison
        strain_gate="none",
        min_determined_carriers=1,
        turnover=None,
    )

    def test_rows_arriving_in_small_shuffled_pieces_give_the_same_table(self):
        """The same 320 rows as ONE frame, and as shuffled frames of 3 rows:
        every column of the verdict table must be identical."""
        rises, rows = self._grid()
        whole = _classify_rows(rises, rows, _sheet_rows(), **self._KNOBS)
        shuffled = rows.sample(frac=1, random_state=5).reset_index(drop=True)
        pieces = [shuffled.iloc[i : i + 3] for i in range(0, len(shuffled), 3)]
        assert len(pieces) > 100
        in_pieces = _classify_rows(
            rises, None, _sheet_rows(), pieces=pieces, **self._KNOBS
        )
        pd.testing.assert_frame_equal(whole, in_pieces)
        # not a trivially uniform table
        assert len(set(whole["origin"])) >= 3

    def test_a_row_is_kept_as_small_numbers_not_text(self):
        """Per (site, sample) row: one 4-byte sample number and one 1-byte
        verdict per letter that rose.  No Python object per row."""
        rises, rows = self._grid()
        evidence = gather_site_evidence(
            [rows], rises, model=MODEL, min_freq=0.05, min_cov=5
        )
        assert evidence.n_rows == len(rows)  # every row sits at a candidate site
        assert evidence.sample.dtype == np.int32
        assert sorted(evidence.status) == ["C", "G", "T"]  # the letters that rose
        assert all(codes.dtype == np.uint8 for codes in evidence.status.values())
        per_row = evidence.sample.nbytes + sum(
            codes.nbytes for codes in evidence.status.values()
        )
        assert per_row / evidence.n_rows == 4 + 3  # bytes
        # the labels are stored once per sample (4 mice x 2 timepoints), not per row
        assert len(evidence.sample_ids) == 8
        assert len(evidence.subject) == len(evidence.group) == 8

    def test_rows_away_from_the_candidate_sites_are_not_kept(self):
        counts = _background([2000, 2500])  # 8 samples at each of two positions
        rises = pd.DataFrame([_rise("cageA", "fat", 2000)])
        evidence = gather_site_evidence(
            [_rows(counts)], rises, model=MODEL, min_freq=0.05, min_cov=5
        )
        assert evidence.n_rows == 8  # position 2500 is not a candidate site

    def test_a_sample_whose_labels_change_between_rows_raises(self):
        """One sample id named with two different groups: the cache contradicts
        itself, and a silent pick would move the sample between cages."""
        counts = _background([2000, 2100])
        rows = _rows(counts)
        clash = (rows["sample_id"] == "m1_pre") & (rows["position"] == 2100)
        rows.loc[clash, "group"] = "ctl"
        rises = pd.DataFrame([_rise("cageA", "fat", 2000), _rise("cageA", "fat", 2100)])
        with pytest.raises(ValueError, match="m1_pre"):
            gather_site_evidence([rows], rises, model=MODEL, min_freq=0.05, min_cov=5)

    def test_a_candidate_with_no_cache_row_raises(self):
        """The candidates were derived from this very cache, so a candidate
        site without a single row is a broken input, not a quiet zero."""
        counts = _background([2000])
        rises = pd.DataFrame([_rise("cageA", "fat", 2000), _rise("cageA", "fat", 7777)])
        with pytest.raises(ValueError, match="7777"):
            _classify_rows(rises, _rows(counts), _sheet_rows(), **self._KNOBS)

    def test_no_rises_needs_no_rows(self):
        evidence = gather_site_evidence(
            [],
            pd.DataFrame(columns=RISE_COLUMNS),
            model=MODEL,
            min_freq=0.05,
            min_cov=5,
        )
        assert evidence.n_rows == 0


# --- the CLI on a tiny run directory ---------------------------------------
GENOME = 1000  # one contig of this many bases
GENE_START1, GENE_END1 = 101, 400  # Prodigal's 1-based inclusive span
CLI_MICE = {  # mouse -> (cage, group); one mouse per cage, two cages per group
    "t1": ("A", "trt"),
    "t2": ("B", "trt"),
    "c1": ("C", "ctl"),
    "c2": ("D", "ctl"),
}
CLI_DATES = {"pre": "2024-01-15", "post": "2024-04-15"}


def _write_run(tmp, plant_control_standing=True):
    """A run directory with one MAG, one gene, and one planted event per treatment cage.

    Every sample reads 40 A at every base (readable everywhere); at 150 mouse
    t1's post sample and at 250 mouse t2's post sample carry 20 T (the
    plants); at 600 (between genes) cage C's post sample carries G which c1's
    pre sample already had (standing variation, not an event).
    """
    tmp = str(tmp)
    rng = np.random.default_rng(3)
    ref = "".join(rng.choice(list("ACGT"), size=GENOME))
    os.makedirs(os.path.join(tmp, "ref"))
    with open(os.path.join(tmp, "ref", "mags.fasta"), "w") as fh:
        fh.write(">M1_c1\n" + ref + "\n")
    with open(os.path.join(tmp, "ref", "genes.fna"), "w") as fh:
        fh.write(
            f">M1_c1_1 # {GENE_START1} # {GENE_END1} # 1 # ID=1_1;partial=00\n"
            + ref[GENE_START1 - 1 : GENE_END1]
            + "\n"
        )
    pd.DataFrame({"mag_id": ["M1"], "contig_id": ["M1_c1"]}).to_csv(
        os.path.join(tmp, "ref", "mag_mapping.tsv"), sep="\t", index=False
    )
    meta = pd.DataFrame(
        [
            (f"{m}_{tp}", m, group, cage, tp, CLI_DATES[tp])
            for m, (cage, group) in CLI_MICE.items()
            for tp in ("pre", "post")
        ],
        columns=[
            "sample_id",
            "subjectID",
            "group",
            "replicate",
            "time",
            "collection_date",
        ],
    )
    meta.to_csv(os.path.join(tmp, "metadata.tsv"), sep="\t", index=False)
    # the cache: one parquet per timepoint, every sample at every base
    plants = {("t1", "post", 150): "T", ("t2", "post", 250): "T"}
    if plant_control_standing:
        plants[("c1", "post", 600)] = "G"
        plants[("c1", "pre", 600)] = "G"
    for tp in ("pre", "post"):
        recs = []
        for m, (cage, group) in CLI_MICE.items():
            for p in range(GENOME):
                a, c, g, t = 40, 0, 0, 0
                letter = plants.get((m, tp, p))
                if letter == "T":
                    a, t = 20, 20
                elif letter == "G":
                    a, g = 20, 20
                recs.append(
                    dict(
                        contig="M1_c1",
                        position=p,
                        ref_base=ref[p],
                        gene_id=(
                            "M1_c1_1" if GENE_START1 - 1 <= p <= GENE_END1 - 1 else ""
                        ),
                        total_coverage=40,
                        A=a,
                        C=c,
                        G=g,
                        T=t,
                        sample_id=f"{m}_{tp}",
                        group=group,
                        subjectID=m,
                        replicate=cage,
                        A_frequency=a / 40,
                        T_frequency=t / 40,
                        G_frequency=g / 40,
                        C_frequency=c / 40,
                        time=tp,
                    )
                )
        df = pd.DataFrame(recs)
        for col in ("sample_id", "group", "subjectID", "replicate", "time"):
            df[col] = df[col].astype("category")
        d = os.path.join(tmp, "allele_freq_cache", tp)
        os.makedirs(d)
        df.to_parquet(os.path.join(d, f"M1_{tp}_allele_frequency.parquet"), index=False)
    # the mean-change table: the letters that rose per cage
    rows = [
        ("M1_c1", "M1_c1_1", 150, "A", "trt", -0.5, 0.5, 0.0, 0.0, 1),
        ("M1_c1", "M1_c1_1", 250, "B", "trt", -0.5, 0.5, 0.0, 0.0, 1),
        ("M1_c1", "", 600, "C", "ctl", -0.5, 0.0, 0.5, 0.0, 1),
        ("M1_c1", "M1_c1_1", 150, "C", "ctl", 0.0, 0.0, 0.0, 0.0, 1),  # flat: no rise
    ]
    mc = pd.DataFrame(
        rows,
        columns=["contig", "gene_id", "position", "replicate", "group"]
        + [f"{b}_frequency_diff_mean" for b in ("A", "T", "G", "C")]
        + ["subjectID_count"],
    )
    aa = os.path.join(tmp, "allele_analysis")
    os.makedirs(aa)
    mc.to_parquet(
        os.path.join(aa, "M1_allele_frequency_changes_mean.parquet"), index=False
    )
    # a turnover table: t1 changed strain, t2 kept it, controls kept it
    os.makedirs(os.path.join(tmp, "strain_turnover"))
    pd.DataFrame(
        {
            "MAG_ID": "M1",
            "subjectID": list(CLI_MICE),
            "transition": "pre_post",
            "sample_t2": [f"{m}_post" for m in CLI_MICE],
            "dominant_strain_change": [True, False, False, False],
        }
    ).to_csv(
        os.path.join(tmp, "strain_turnover", "M1_strain_turnover.tsv"),
        sep="\t",
        index=False,
    )
    return tmp


def _add_witness_sample(run, with_cache=True, empty_cache=False):
    """Add one sample OUTSIDE the comparison to a ``_write_run`` directory.

    Mouse w1 of a third group ``oth`` at a third timepoint ``mid``, collected
    before every other sample.  With ``with_cache`` its cache file is written:
    40 A at every base and 20 T at 150, the letter that later rises in cage A,
    so under the cohort scope it testifies that T was already there (or, with
    ``empty_cache``, the zero-row file the workflow writes for a genome that
    has no QC-passing sample at that timepoint).
    """
    from alleleflux.scripts.analysis.allele_frequency._allele_freq_common import (
        empty_cache_table,
    )

    sheet = os.path.join(run, "metadata.tsv")
    meta = pd.read_csv(sheet, sep="\t", dtype=str)
    witness = {
        "sample_id": "w1_mid",
        "subjectID": "w1",
        "group": "oth",
        "replicate": "W",
        "time": "mid",
        "collection_date": "2023-06-01",
    }
    pd.concat([meta, pd.DataFrame([witness])], ignore_index=True).to_csv(
        sheet, sep="\t", index=False
    )
    if not with_cache:
        return
    folder = os.path.join(run, "allele_freq_cache", "mid")
    os.makedirs(folder)
    path = os.path.join(folder, "M1_mid_allele_frequency.parquet")
    if empty_cache:
        pq.write_table(empty_cache_table("longitudinal"), path)
        return
    template = pd.read_parquet(
        os.path.join(run, "allele_freq_cache", "pre", "M1_pre_allele_frequency.parquet")
    )
    rows = template[template["sample_id"].astype(str) == "t1_pre"].copy()
    for col, value in (
        ("sample_id", "w1_mid"),
        ("group", "oth"),
        ("subjectID", "w1"),
        ("replicate", "W"),
        ("time", "mid"),
    ):
        rows[col] = pd.Categorical([value] * len(rows))
    at_150 = rows["position"] == 150
    rows.loc[at_150, ["A", "T"]] = [20, 20]
    rows.loc[at_150, ["A_frequency", "T_frequency"]] = [0.5, 0.5]
    rows.to_parquet(path, index=False)


def _origin_at(out, position):
    """The verdict of the candidate at ``position`` in the per-MAG events table."""
    events = pd.read_csv(os.path.join(out, "M1_gene_de_novo_events.tsv"), sep="\t")
    return events.loc[events["position"] == position, "origin"].item()


def _tables(out):
    """Every table the command wrote, as text keyed by file name."""
    return {
        name: pd.read_csv(os.path.join(out, name), sep="\t", dtype=str).to_csv(
            index=False
        )
        for name in sorted(os.listdir(out))
        if name.endswith(".tsv")
    }


def _run_cli(run, out, *extra):
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "alleleflux.scripts.analysis.gene_de_novo",
            "--comparison",
            "pre_post-trt_ctl",
            "--cache_dir",
            os.path.join(run, "allele_freq_cache"),
            "--allele_analysis_dir",
            os.path.join(run, "allele_analysis"),
            "--metadata",
            os.path.join(run, "metadata.tsv"),
            "--prodigal_fasta",
            os.path.join(run, "ref", "genes.fna"),
            "--fasta",
            os.path.join(run, "ref", "mags.fasta"),
            "--mag_mapping",
            os.path.join(run, "ref", "mag_mapping.tsv"),
            "--output_dir",
            out,
            "--min_cages",
            "2",
            "--significance_level",
            "0.05",
            "--cpus",
            "1",
            *extra,
        ],
        capture_output=True,
        text=True,
    )


class TestGeneDeNovoCLI:
    def test_planted_events_reach_the_tests_table(self, tmp_path):
        run = _write_run(tmp_path / "run")
        out = str(tmp_path / "out")
        done = _run_cli(run, out, "--strain_gate", "none")
        assert done.returncode == 0, done.stderr
        tests = pd.read_csv(
            os.path.join(out, "gene_de_novo_tests_pre_post-trt_ctl.tsv"), sep="\t"
        )
        assert list(tests.columns) == result_columns(("trt", "ctl"))
        assert len(tests) == 1
        row = tests.iloc[0]
        assert (row.mag_id, row.gene_id, row.gene_length) == ("M1", "M1_c1_1", 300)
        # two treatment cages, one event each in 300 readable bases; the whole
        # genome read: 1,000 bases per cage, one event per treatment cage
        assert (
            row.n_cages_trt,
            row.n_de_novo_trt,
            row.n_cages_ctl,
            row.n_de_novo_ctl,
        ) == (
            2,
            2,
            2,
            0,
        )
        # both planted events are worded "de_novo" (checked on the events file
        # below), so the strict count equals the counted events here
        assert (row.n_de_novo_strict_trt, row.n_de_novo_strict_ctl) == (2, 0)
        assert row.expected_trt == pytest.approx(2 * 300 / 1000)
        # the control cages caught nothing anywhere in the genome, so the
        # gene's fair share there is 0: no expectation to test against
        assert row.expected_ctl == 0 and row.note_ctl == "no_exposure"
        # 2 events against 0 with equal readable bases, the three p-values:
        # exact 2 * 0.5 ** 2 = 0.5 (the result); the statistic 2 * 2 ln 2 =
        # 2.77 read off chi-square(1) and F(1, 2), the two second opinions
        assert row.p_value_exact_between == pytest.approx(0.5)
        assert row.p_value_chi2_between == pytest.approx(0.0959, rel=1e-2)
        assert row.p_value_f_between == pytest.approx(0.2378, rel=1e-2)
        # within treatment: 2 events where 0.6 were expected, 1 - exp(-0.6) * 1.6
        assert row.p_value_exact_vs_genome_trt == pytest.approx(1 - np.exp(-0.6) * 1.6)
        # one event per cage: two cages hit, no pile, a blank flag (read back
        # from the file as missing)
        assert (row.n_cages_hit_trt, row.max_events_one_cage_trt) == (2, 1)
        assert pd.isna(row.clump_flag_trt) and pd.isna(row.clump_flag_between)
        # the piles with their cage names, as they come back from the file:
        # treatment cages A and B hold one event each; control holds none
        # (an empty list is written blank and read back as missing)
        assert row.events_per_cage_trt == "A:1, B:1"
        assert pd.isna(row.events_per_cage_ctl)
        assert row.df_resid_between == 2 and np.isinf(row.rate_ratio_trt_vs_ctl)
        # the three per-MAG files, with the pinned columns
        events = pd.read_csv(os.path.join(out, "M1_gene_de_novo_events.tsv"), sep="\t")
        assert list(events.columns) == EVENT_COLUMNS
        assert sorted(events["origin"]) == ["de_novo", "de_novo", "standing_variation"]
        genes = pd.read_csv(os.path.join(out, "M1_gene_de_novo_genes.tsv"), sep="\t")
        assert list(genes.columns) == GENE_CAGE_COLUMNS and len(genes) == 4
        assert (genes["covered_bp"] == 300).all()
        # one clean de novo in each treatment cage, none in control
        assert genes.set_index("replicate")["n_de_novo_strict"].to_dict() == {
            "A": 1,
            "B": 1,
            "C": 0,
            "D": 0,
        }
        cages = pd.read_csv(os.path.join(out, "M1_gene_de_novo_cages.tsv"), sep="\t")
        assert list(cages.columns) == CAGE_TOTAL_COLUMNS
        assert cages.set_index("replicate")["n_de_novo_total"].to_dict() == {
            "A": 1,
            "B": 1,
            "C": 0,
            "D": 0,
        }
        assert (cages["covered_bp_total"] == GENOME).all()

    # ---- Phase 3b: witnesses outside the comparison, and the two lists that
    # say which of them the workflow built caches for.
    def test_cohort_witness_at_a_third_timepoint_makes_the_allele_standing(
        self, tmp_path
    ):
        """The reference case for the tests below: w1_mid (another group,
        another timepoint, collected first) already carries the T that rises
        in cage A, so that rise is standing variation, not an event."""
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        out = str(tmp_path / "out")
        done = _run_cli(run, out, "--strain_gate", "none")
        assert done.returncode == 0, done.stderr
        assert _origin_at(out, 150) == "standing_variation"
        assert _origin_at(out, 250) == "de_novo"  # cage B's T at 250: no witness

    # ---- three labels: --pre_treatment_timepoints
    def test_the_label_is_reported_and_no_count_or_test_moves(self, tmp_path):
        """w1_mid carries the T that rises in cage A at 150.  With 'pre' as
        the pre-treatment timepoint that witness was sampled after treatment
        began, so the rise reads first_seen_after_treatment_began in the
        events table.  It was not an event before (standing) and is not one
        now: the gene, cage and test tables are identical text."""
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        plain_out, split_out = str(tmp_path / "plain"), str(tmp_path / "split")
        assert _run_cli(run, plain_out, "--strain_gate", "none").returncode == 0
        done = _run_cli(
            run, split_out, "--strain_gate", "none", "--pre_treatment_timepoints", "pre"
        )
        assert done.returncode == 0, done.stderr
        assert _origin_at(plain_out, 150) == "standing_variation"
        assert _origin_at(split_out, 150) == "first_seen_after_treatment_began"
        assert _origin_at(split_out, 250) == "de_novo"
        assert _origin_at(split_out, 600) == "standing_variation"  # c1's own pre sample
        plain, split = _tables(plain_out), _tables(split_out)
        assert sorted(plain) == sorted(split)
        events_file = "M1_gene_de_novo_events.tsv"
        for name in plain:
            if name != events_file:
                assert plain[name] == split[name], name
        # the events table differs in that one cell only
        a = pd.read_csv(os.path.join(plain_out, events_file), sep="\t", dtype=str)
        b = pd.read_csv(os.path.join(split_out, events_file), sep="\t", dtype=str)
        assert list(a.columns) == list(b.columns) == EVENT_COLUMNS
        differs = (a.fillna("") != b.fillna("")).any(axis=1)
        assert a.loc[differs, "position"].tolist() == ["150"]
        pd.testing.assert_frame_equal(
            a.drop(columns="origin"), b.drop(columns="origin")
        )

    def test_a_witness_at_a_pre_treatment_timepoint_keeps_it_standing(self, tmp_path):
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        plain_out, split_out = str(tmp_path / "plain"), str(tmp_path / "split")
        assert _run_cli(run, plain_out, "--strain_gate", "none").returncode == 0
        done = _run_cli(
            run,
            split_out,
            "--strain_gate",
            "none",
            "--pre_treatment_timepoints",
            "pre",
            "mid",
        )
        assert done.returncode == 0, done.stderr
        assert _tables(split_out) == _tables(plain_out)

    def test_pre_treatment_flag_under_another_scope_is_refused(self, tmp_path):
        run = _write_run(tmp_path / "run")
        done = _run_cli(
            run,
            str(tmp_path / "out"),
            "--strain_gate",
            "none",
            "--baseline_scope",
            "comparison",
            "--pre_treatment_timepoints",
            "pre",
        )
        assert done.returncode != 0
        assert "pre_treatment_timepoints" in done.stderr

    def test_cohort_missing_cache_is_an_error_naming_the_file(self, tmp_path):
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run, with_cache=False)
        done = _run_cli(run, str(tmp_path / "out"), "--strain_gate", "none")
        assert done.returncode != 0
        assert "FileNotFoundError" in done.stderr
        assert "M1_mid_allele_frequency.parquet" in done.stderr

    def test_cohort_zero_row_cache_at_a_third_timepoint_changes_nothing(self, tmp_path):
        """The genome has no QC-passing sample at ``mid``: the workflow wrote a
        zero-row cache there.  Every table equals the run on the sheet without
        that sample."""
        plain_run = _write_run(tmp_path / "plain")
        plain_out = str(tmp_path / "plain_out")
        assert _run_cli(plain_run, plain_out, "--strain_gate", "none").returncode == 0
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run, empty_cache=True)
        out = str(tmp_path / "out")
        done = _run_cli(run, out, "--strain_gate", "none")
        assert done.returncode == 0, done.stderr
        assert _tables(out) == _tables(plain_out)

    def test_witness_lists_covering_the_sheet_change_nothing(self, tmp_path):
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        plain_out, listed_out = str(tmp_path / "plain"), str(tmp_path / "listed")
        assert _run_cli(run, plain_out, "--strain_gate", "none").returncode == 0
        done = _run_cli(
            run,
            listed_out,
            "--strain_gate",
            "none",
            "--witness_timepoints",
            "pre",
            "post",
            "mid",
            "--witness_groups",
            "trt",
            "ctl",
            "oth",
        )
        assert done.returncode == 0, done.stderr
        assert _tables(listed_out) == _tables(plain_out)
        assert "not read as baseline witnesses" not in done.stderr

    def test_a_sample_outside_the_witness_timepoints_does_not_testify(self, tmp_path):
        """``mid`` is left out of the witness timepoints: w1_mid is not read (its
        cache is not even there), so cage A's T at 150 is an event again and
        the run says one sample was left out."""
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run, with_cache=False)
        out = str(tmp_path / "out")
        done = _run_cli(
            run, out, "--strain_gate", "none", "--witness_timepoints", "pre", "post"
        )
        assert done.returncode == 0, done.stderr
        assert _origin_at(out, 150) == "de_novo"
        assert "1 sample(s) of the sheet not read as baseline witnesses" in done.stderr

    def test_a_sample_outside_the_witness_groups_does_not_testify(self, tmp_path):
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        out = str(tmp_path / "out")
        done = _run_cli(
            run,
            out,
            "--strain_gate",
            "none",
            "--witness_timepoints",
            "pre",
            "post",
            "mid",
            "--witness_groups",
            "trt",
            "ctl",
        )
        assert done.returncode == 0, done.stderr
        assert _origin_at(out, 150) == "de_novo"
        assert "1 sample(s) of the sheet not read as baseline witnesses" in done.stderr

    def test_the_comparisons_own_samples_are_never_filtered_out(self, tmp_path):
        """Lists naming only the witness's timepoint and group: the comparison's
        own samples are read all the same, so the tables equal the plain run."""
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        plain_out, listed_out = str(tmp_path / "plain"), str(tmp_path / "listed")
        assert _run_cli(run, plain_out, "--strain_gate", "none").returncode == 0
        done = _run_cli(
            run,
            listed_out,
            "--strain_gate",
            "none",
            "--witness_timepoints",
            "mid",
            "--witness_groups",
            "oth",
        )
        assert done.returncode == 0, done.stderr
        assert _tables(listed_out) == _tables(plain_out)

    def test_carrier_gate_reads_the_turnover_table(self, tmp_path):
        run = _write_run(tmp_path / "run")
        out = str(tmp_path / "out")
        done = _run_cli(
            run,
            out,
            "--strain_gate",
            "carrier",
            "--turnover_dir",
            os.path.join(run, "strain_turnover"),
            "--min_determined_carriers",
            "1",
        )
        assert done.returncode == 0, done.stderr
        events = pd.read_csv(os.path.join(out, "M1_gene_de_novo_events.tsv"), sep="\t")
        by_cage = events.set_index("replicate")["origin"].to_dict()
        # t1 (cage A) changed strain -> its event is a new strain, not a mutation
        assert (by_cage["A"], by_cage["B"]) == ("new_strain", "de_novo")
        tests = pd.read_csv(
            os.path.join(out, "gene_de_novo_tests_pre_post-trt_ctl.tsv"), sep="\t"
        )
        assert tests.iloc[0].n_de_novo_trt == 1

    def test_the_significance_level_reaches_the_between_group_family(self, tmp_path):
        # two treatment cages with one event each against two control cages
        # with none: the best two events can do is 2 * 0.5 ** 2 = 0.5.  At the
        # usual 0.05 the gene cannot reach the bar; at 0.6 it can, and is
        # corrected (a family of one, so q is p in each of the three columns).
        run = _write_run(tmp_path / "run")
        name = "gene_de_novo_tests_pre_post-trt_ctl.tsv"
        usual, loose = str(tmp_path / "usual"), str(tmp_path / "loose")
        assert _run_cli(run, usual, "--strain_gate", "none").returncode == 0
        # argparse keeps the LAST value of a repeated flag, so this overrides
        # the 0.05 that _run_cli always passes
        done = _run_cli(
            run, loose, "--strain_gate", "none", "--significance_level", "0.6"
        )
        assert done.returncode == 0, done.stderr
        at_005 = pd.read_csv(os.path.join(usual, name), sep="\t").iloc[0]
        at_06 = pd.read_csv(os.path.join(loose, name), sep="\t").iloc[0]
        assert at_005.p_value_best_between == pytest.approx(0.5)
        assert at_005.p_value_best_between == pytest.approx(
            at_005.p_value_exact_between
        )
        assert at_005.note_between == "out_of_reach"
        assert pd.isna(at_06.note_between)  # a blank note reads back as missing
        for kind in ("exact", "chi2", "f"):
            assert np.isnan(at_005[f"q_value_{kind}_between"]), kind
            assert at_06[f"q_value_{kind}_between"] == pytest.approx(
                at_06[f"p_value_{kind}_between"]
            ), kind

    def test_the_command_refuses_to_run_without_a_significance_level(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.setattr(
            sys,
            "argv",
            [
                "alleleflux-gene-de-novo",
                "--comparison",
                "pre_post-trt_ctl",
                "--cache_dir",
                "x",
                "--allele_analysis_dir",
                "x",
                "--metadata",
                "x",
                "--prodigal_fasta",
                "x",
                "--fasta",
                "x",
                "--mag_mapping",
                "x",
                "--output_dir",
                str(tmp_path),
                "--min_cages",
                "2",
            ],
        )
        with pytest.raises(SystemExit) as stopped:
            gene_de_novo_module.main()
        assert stopped.value.code == 2  # argparse: a required argument is missing

    @pytest.mark.parametrize("level", ["0", "1", "5", "nan"])
    def test_a_significance_level_outside_0_to_1_stops_before_any_counting(
        self, tmp_path, level
    ):
        # The level must lie strictly between 0 and 1.  A bad one has to stop
        # the command at the door and name the flag: the per-genome counting
        # is the long part of a real job, and it must not run in full first.
        run = _write_run(tmp_path / "run")
        out = tmp_path / "out"
        done = _run_cli(
            run, str(out), "--strain_gate", "none", "--significance_level", level
        )
        assert done.returncode == 2, done.stderr  # argparse's usage error
        assert "--significance_level" in done.stderr
        # nothing was counted, nothing was written
        assert not out.exists() or not any(out.iterdir())

    def test_group_gate_is_refused_at_the_command_line(self, tmp_path):
        run = _write_run(tmp_path / "run")
        done = _run_cli(run, str(tmp_path / "out"), "--strain_gate", "group")
        assert done.returncode != 0
        assert "invalid choice" in done.stderr

    def test_carrier_gate_needs_the_turnover_dir(self, tmp_path):
        run = _write_run(tmp_path / "run")
        done = _run_cli(run, str(tmp_path / "out"), "--strain_gate", "carrier")
        assert done.returncode != 0
        assert "--turnover_dir" in done.stderr


# ---------------------------------------------------------------------------
# Reading less: the later timepoint first, and one pass per file
# ---------------------------------------------------------------------------

import tracemalloc
from collections import Counter

from alleleflux.scripts.analysis import gene_de_novo as gene_de_novo_module
from alleleflux.scripts.utilities import cache_io as cache_io_module


class TestLaterTimepointFirst:
    """Most candidate rises end as "not present later": no mouse of the cage
    carries the letter at the later timepoint.  That is decided from the later
    timepoint's rows alone, so they are read first and the other timepoints
    are then read only at the sites where some rise still needs a baseline."""

    def _gatherer(self, rises):
        return SiteEvidenceGatherer(
            pd.DataFrame(rises), model=MODEL, min_freq=0.05, min_cov=5
        )

    @staticmethod
    def _positions(sites):
        assert list(sites.columns) == ["contig", "position"]
        return sorted(sites["position"].tolist())

    def test_a_site_nobody_carries_later_needs_no_baseline(self):
        counts = _background([2000, 2100], tps=("post",))
        counts[("m1", "post", 2000)] = (20, 0, 0, 20)  # m1 carries T at 2000
        gatherer = self._gatherer(
            [_rise("cageA", "fat", 2000), _rise("cageA", "fat", 2100)]
        )
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == [2000]

    def test_a_carrier_in_another_cage_does_not_count(self):
        counts = _background([2000], tps=("post",))
        counts[("m3", "post", 2000)] = (20, 0, 0, 20)  # m3 lives in cageB
        gatherer = self._gatherer([_rise("cageA", "fat", 2000)])  # the rise: cageA
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == []

    def test_a_carrier_of_another_letter_does_not_count(self):
        counts = _background([2000], tps=("post",))
        counts[("m1", "post", 2000)] = (20, 0, 20, 0)  # m1 carries G, the rise is T
        gatherer = self._gatherer([_rise("cageA", "fat", 2000, "T")])
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == []

    def test_a_carrier_at_the_earlier_timepoint_does_not_count(self):
        counts = _background([2000])  # pre and post
        counts[("m1", "pre", 2000)] = (20, 0, 0, 20)  # carried BEFORE, not later
        gatherer = self._gatherer([_rise("cageA", "fat", 2000)])
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == []

    def test_an_earlier_carrier_in_the_same_batch_adds_no_site(self):
        """One batch holding earlier AND later rows, a single cage with later
        samples.  m1 carries T at 2100 at the EARLIER timepoint only; later,
        everyone reads A at both sites.  No site needs a baseline: the earlier
        row must not be taken for a later carrier of the cage, at its own site
        or at the neighbouring one."""
        mice = ("m1", "m2")  # cage A only
        counts = _background([2000, 2100], mice=mice)  # pre and post
        counts[("m1", "pre", 2100)] = (20, 0, 0, 20)
        gatherer = self._gatherer(
            [_rise("cageA", "fat", 2000), _rise("cageA", "fat", 2100)]
        )
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == []

    def test_rows_added_sample_by_sample_count_like_one_batch(self):
        """The cache is read one sample after the other, so the rows arrive in
        many batches, and a carrier can sit in any of them.

        ========  ==========  ==========  ==========
        batch     site 2000   site 2100   site 2200
        ========  ==========  ==========  ==========
        1st, m1   reads A     carries T   no row
        2nd, m2   carries T   reads A     reads A
        ========  ==========  ==========  ==========

        T rose in their cage at all three sites.  2000 needs a baseline for
        the second batch's carrier, 2100 for the first batch's; 2200 does not:
        its only later row comes with the second batch and nobody carries it
        (a site without any later row would stay wanted)."""
        first = _rows(
            {("m1", "post", 2000): (40, 0, 0, 0), ("m1", "post", 2100): (20, 0, 0, 20)}
        )
        second = _rows(
            {
                ("m2", "post", 2000): (20, 0, 0, 20),
                ("m2", "post", 2100): (40, 0, 0, 0),
                ("m2", "post", 2200): (40, 0, 0, 0),
            }
        )
        rises = [_rise("cageA", "fat", p) for p in (2000, 2100, 2200)]
        one_by_one = self._gatherer(rises)
        one_by_one.add(first)
        one_by_one.add(second)
        at_once = self._gatherer(rises)
        at_once.add(pd.concat([first, second], ignore_index=True))
        wanted = [2000, 2100]
        assert self._positions(one_by_one.sites_needing_a_baseline("post")) == wanted
        assert self._positions(at_once.sites_needing_a_baseline("post")) == wanted

    def test_a_site_without_any_later_row_is_still_read_elsewhere(self):
        """No later-timepoint row at 2100: whether the site has a row at all
        (then "not present later") or none (then a broken input that must stop
        the run) can only be told from the other files, so it stays wanted."""
        counts = _background([2000], tps=("post",))
        gatherer = self._gatherer(
            [_rise("cageA", "fat", 2000), _rise("cageA", "fat", 2100)]
        )
        gatherer.add(_rows(counts))
        assert self._positions(gatherer.sites_needing_a_baseline("post")) == [2100]

    def test_reading_less_gives_the_same_verdict_table(self):
        """Random reads at pre, mid and post.  Once every row is gathered; once
        the post rows first and then, of pre and mid, only the rows at the
        sites that still need a baseline.  Every column of the verdict table
        must be identical, blocks and the third label included."""
        rng = np.random.default_rng(5)
        positions = list(range(100, 160))
        counts = {}
        for m in MICE:
            for tp in ("pre", "mid", "post"):
                for p in positions:
                    depth = int(rng.choice([2, 8, 20, 40, 60]))
                    other = rng.integers(0, 4, size=3) * (rng.random(3) < 0.08)
                    counts[(m, tp, p)] = (
                        max(depth - int(other.sum()), 0),
                        int(other[0]),
                        int(other[1]),
                        int(other[2]),
                    )
        rises = pd.DataFrame(
            [
                _rise(rep, group, p, allele)
                for p in positions
                for (rep, group) in [
                    ("cageA", "fat"),
                    ("cageB", "fat"),
                    ("cageC", "ctl"),
                ]
                for allele in ("C", "G", "T")
            ]
        )
        rows, sheet = _rows(counts), _sheet_with_mid()
        knobs = dict(
            mag_id="M",
            tps=TPS,
            scope="cohort",
            window_bp=1000,
            max_neighbours=0,  # the cluster rule ON
            strain_gate="none",
            min_determined_carriers=1,
            turnover=None,
            pre_treatment=["pre"],
        )
        everything = gather_site_evidence(
            [rows], rises, model=MODEL, min_freq=0.05, min_cov=5
        )
        whole = classify_cage_rises(rises, everything, sheet, **knobs)

        gatherer = self._gatherer(rises)
        gatherer.add(rows[rows["timepoint"] == "post"])
        needed = gatherer.sites_needing_a_baseline("post")
        wanted = set(zip(needed["contig"], needed["position"]))
        others = rows[rows["timepoint"] != "post"]
        at_wanted = [
            (c, p) in wanted for c, p in zip(others["contig"], others["position"])
        ]
        gatherer.add(others[at_wanted])
        less = gatherer.finish()
        pd.testing.assert_frame_equal(
            whole, classify_cage_rises(rises, less, sheet, **knobs)
        )
        # the case is not trivial: some sites dropped, some kept, fewer rows
        # held, and several different labels in the table
        assert 0 < len(needed) < len(positions)
        assert less.n_rows < everything.n_rows
        assert len(set(whole["origin"])) >= 4

    def test_naming_the_sites_takes_little_memory_beside_the_stored_rows(self):
        """A heavy genome holds hundreds of millions of later-timepoint rows
        when the sites are named (12 bytes a row with four letters).  The step
        must not build anything as large as those rows a second time: in a
        cohort run it took one worker from about 30 GB to 62 GB.

        The ceiling comes from what the step has to hold, not from what any
        version happens to use.  Two parts:

        * per stored row: the working arrays for ONE stored piece, the (site,
          cage) pairs that carry the letter, and one flag per site.  Here a
          piece is one sample, 1/40 of the rows, so a quarter of the stored
          bytes is generous; joining every piece into 64-bit arrays takes more
          than twice the stored bytes.
        * per rise: matching the rises against the carried pairs takes a few
          8-byte numbers for each rise (its cage, its pair, the copies the
          lookup sorts): 64 bytes a rise.  This part does not grow with the
          stored rows; a heavy MAG has hundreds of stored rows per rise.

        Numbers: 20,000 sites x 40 later samples = 800,000 rows, 9 bytes each
        (site number 4, sample number 4, one letter's verdict 1) = 7.2 MB
        stored -> 1.8 MB; 40,000 rises x 64 bytes = 2.56 MB; ceiling 4.36 MB.
        """
        n_sites, mice_per_cage = 20_000, 5
        positions = np.arange(1000, 1000 + n_sites)
        cages = [(f"cage{k}", "fat" if k < 4 else "ctl") for k in range(8)]
        # T rose in one fat cage and one control cage at every site.
        rises = pd.DataFrame(
            {
                "contig": "c1",
                "position": np.repeat(positions, 2),
                "gene_id": "g1",
                "replicate": np.tile(["cage0", "cage5"], n_sites),
                "group": np.tile(["fat", "ctl"], n_sites),
                "allele": "T",
                "diff_mean": 0.5,
                "subjectID_count": mice_per_cage,
            }
        )
        # Every tenth site: the LAST mouse of cage5 reads 20 A / 20 T later (its
        # rows are the 30th of 40 batches).  Everyone else reads 40 A everywhere.
        carried = positions % 10 == 0
        gatherer = self._gatherer(rises)
        n_rows = 0
        for k, (cage, group) in enumerate(cages):
            for m in range(mice_per_cage):
                t_reads = np.where(carried & (k == 5) & (m == mice_per_cage - 1), 20, 0)
                gatherer.add(  # one batch = one sample, as the cache is read
                    pd.DataFrame(
                        {
                            "contig": "c1",
                            "position": positions,
                            "sample_id": f"{cage}_m{m}_post",
                            "subjectID": f"{cage}_m{m}",
                            "replicate": cage,
                            "group": group,
                            "timepoint": "post",
                            "A": 40 - t_reads,
                            "C": 0,
                            "G": 0,
                            "T": t_reads,
                            "total_coverage": 40,
                        }
                    )
                )
                n_rows += n_sites
        stored_bytes = n_rows * (4 + 4 + 1)
        ceiling = stored_bytes / 4 + len(rises) * 64

        # Only what the step itself allocates is counted: tracing starts after
        # the rows are stored (numpy reports its arrays to tracemalloc).
        tracemalloc.start()
        try:
            before, _ = tracemalloc.get_traced_memory()
            tracemalloc.reset_peak()
            needed = gatherer.sites_needing_a_baseline("post")
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        added = peak - before

        # the answer itself, on a large input: the carried sites and only those
        assert self._positions(needed) == positions[carried].tolist()
        assert added < ceiling, (
            f"naming the sites added {added / 1e6:.1f} MB beside "
            f"{stored_bytes / 1e6:.1f} MB of stored rows and {len(rises):,} rises "
            f"(ceiling {ceiling / 1e6:.2f} MB)"
        )

    def test_each_cache_file_is_read_once_and_the_others_only_where_needed(
        self, tmp_path, monkeypatch
    ):
        """The whole command on a run with three timepoints (pre, post and a
        witness at mid) and one extra rise nobody carries later (T at 700 in
        cage A).  The later timepoint's file is read first, for all 4
        candidate sites; pre and mid are then asked for the 3 sites that
        still need a baseline; and no file is opened twice (the readable-bases
        count and the candidates share one pass)."""
        run = _write_run(tmp_path / "run")
        _add_witness_sample(run)
        mean_change = os.path.join(
            run, "allele_analysis", "M1_allele_frequency_changes_mean.parquet"
        )
        table = pd.read_parquet(mean_change)
        noise = pd.DataFrame(
            [("M1_c1", "", 700, "A", "trt", -0.5, 0.5, 0.0, 0.0, 1)],
            columns=table.columns,
        )
        pd.concat([table, noise], ignore_index=True).to_parquet(
            mean_change, index=False
        )

        opened, asked = [], []
        real_open, real_views = cache_io_module._open, cache_io_module.iter_cache_views

        def counting_open(cache_dir, mag_id, timepoint):
            opened.append(timepoint)
            return real_open(cache_dir, mag_id, timepoint)

        def recording_views(cache_dir, mag_id, timepoint, views):
            for view in views.values():
                if view.get("sites") is not None:
                    asked.append((timepoint, len(view["sites"])))
            return real_views(cache_dir, mag_id, timepoint, views)

        monkeypatch.setattr(cache_io_module, "_open", counting_open)
        monkeypatch.setattr(cache_io_module, "iter_cache_views", recording_views)
        monkeypatch.setattr(gene_de_novo_module, "iter_cache_views", recording_views)
        # the workers run in this process, so the recorders above see them
        monkeypatch.setattr(
            gene_de_novo_module,
            "run_in_worker_pool",
            lambda func, jobs, cpus: (func(job) for job in jobs),
        )
        monkeypatch.setattr(gene_de_novo_module, "setup_logging", lambda: None)
        out = str(tmp_path / "out")
        monkeypatch.setattr(
            sys,
            "argv",
            [
                "alleleflux-gene-de-novo",
                "--comparison",
                "pre_post-trt_ctl",
                "--cache_dir",
                os.path.join(run, "allele_freq_cache"),
                "--allele_analysis_dir",
                os.path.join(run, "allele_analysis"),
                "--metadata",
                os.path.join(run, "metadata.tsv"),
                "--prodigal_fasta",
                os.path.join(run, "ref", "genes.fna"),
                "--fasta",
                os.path.join(run, "ref", "mags.fasta"),
                "--mag_mapping",
                os.path.join(run, "ref", "mag_mapping.tsv"),
                "--output_dir",
                out,
                "--min_cages",
                "2",
                "--significance_level",
                "0.05",
                "--cpus",
                "1",
                "--strain_gate",
                "none",
            ],
        )
        assert gene_de_novo_module.main() == 0

        assert Counter(opened) == {"pre": 1, "post": 1, "mid": 1}
        assert asked[0] == ("post", 4)  # the later timepoint first, every candidate
        assert sorted(asked[1:]) == [("mid", 3), ("pre", 3)]
        assert _origin_at(out, 700) == "not_present_later"
        assert _origin_at(out, 150) == "standing_variation"  # the witness at mid
        assert _origin_at(out, 250) == "de_novo"


# --------------------------------------------------------------------------
# Labels in compact form.  The cache reader can hand out the label columns as
# categories (a short list of names plus one small number per row) instead of
# text per row; the two consumers of a gene-level job must give the same
# answer for both forms.
# --------------------------------------------------------------------------

_LABEL_COLUMNS = ("contig", "sample_id", "subjectID", "replicate", "group", "timepoint")


def _as_categories(frame):
    """``frame`` with its label columns as categories, the way a reading with
    ``labels="category"`` hands them out.  The list of names is sorted (so not
    in order of appearance) and holds one name no row uses."""
    out = frame.copy()
    for col in _LABEL_COLUMNS:
        if col in out.columns:
            text = out[col].astype(str)
            out[col] = pd.Categorical(text, categories=sorted(set(text)) + ["~unused"])
    return out


def _same_evidence(a, b):
    assert a.sites.equals(b.sites)
    np.testing.assert_array_equal(a.site_start, b.site_start)
    np.testing.assert_array_equal(a.sample, b.sample)
    assert sorted(a.status) == sorted(b.status)
    for letter in a.status:
        np.testing.assert_array_equal(a.status[letter], b.status[letter])
    for per_sample in ("sample_ids", "subject", "replicate", "group", "timepoint"):
        assert getattr(a, per_sample).tolist() == getattr(b, per_sample).tolist()


class TestCompactLabels:
    def _pieces(self, size=37):
        """Random reads at 40 candidate sites, shuffled and cut into pieces of
        ``size`` rows, so one piece holds several samples and both timepoints."""
        rises, rows = TestGatherSiteEvidence()._grid()
        shuffled = rows.sample(frac=1, random_state=11).reset_index(drop=True)
        return rises, [
            shuffled.iloc[i : i + size] for i in range(0, len(shuffled), size)
        ]

    def test_category_labels_store_the_same_evidence_as_text(self):
        rises, pieces = self._pieces()
        knobs = dict(model=MODEL, min_freq=0.05, min_cov=5)
        text = gather_site_evidence(pieces, rises, **knobs)
        compact = gather_site_evidence(
            [_as_categories(p) for p in pieces], rises, **knobs
        )
        _same_evidence(text, compact)
        assert text.n_rows == sum(len(p) for p in pieces) > 300
        assert {int(c) for codes in text.status.values() for c in codes} == {0, 1, 2, 3}

    @pytest.mark.parametrize("compact", [False, True])
    def test_samples_are_numbered_in_order_of_first_appearance(self, compact):
        rises, pieces = self._pieces()
        seen = list(dict.fromkeys(pd.concat(pieces)["sample_id"]))
        if compact:
            pieces = [_as_categories(p) for p in pieces]
        got = gather_site_evidence(pieces, rises, model=MODEL, min_freq=0.05, min_cov=5)
        assert got.sample_ids.tolist() == seen
        assert len(seen) == 2 * len(MICE)  # every mouse at pre and at post

    @pytest.mark.parametrize("compact", [False, True])
    def test_one_sample_with_two_sets_of_labels_stops_the_run(self, compact):
        """m1_post arrives as a cage A sample and, in a later batch, as a cage
        B sample: the cache contradicts itself."""
        first = _rows({("m1", "post", 2000): (40, 0, 0, 0)})
        second = first.assign(replicate="cageB")
        if compact:
            first, second = _as_categories(first), _as_categories(second)
        gatherer = SiteEvidenceGatherer(
            pd.DataFrame([_rise("cageA", "fat", 2000)]),
            model=MODEL,
            min_freq=0.05,
            min_cov=5,
        )
        gatherer.add(first)
        with pytest.raises(ValueError, match="two different sets of labels"):
            gatherer.add(second)

    def test_category_labels_set_the_same_readable_bits_as_text(self):
        rng = np.random.default_rng(4)
        lengths = {"c1": 50, "c2": 30}
        text, compact = (CoverageMask(lengths, min_cov=5) for _ in range(2))
        cages = [("fat", "cageA"), ("fat", "cageB"), ("ctl", "cageA")]
        for _ in range(4):  # four batches, each with several cages and contigs
            n = 300
            cage = rng.integers(0, len(cages), size=n)
            contig = rng.choice(list(lengths), size=n)
            batch = pd.DataFrame(
                {
                    "sample_id": "s",  # not consulted
                    "group": [cages[k][0] for k in cage],
                    "replicate": [cages[k][1] for k in cage],
                    "timepoint": rng.choice(["pre", "post"], size=n),
                    "contig": contig,
                    "position": [int(rng.integers(0, lengths[c])) for c in contig],
                    "total_coverage": rng.integers(0, 11, size=n),
                }
            )
            text.add(batch)
            compact.add(_as_categories(batch))
        assert text.cages() == compact.cages() == sorted(cages)
        readable_text, readable_compact = (
            m.readable("pre", "post") for m in (text, compact)
        )
        n_readable = 0
        for cage in cages:
            for contig in lengths:
                np.testing.assert_array_equal(
                    readable_text[cage][contig], readable_compact[cage][contig]
                )
                n_readable += int(readable_text[cage][contig].sum())
        assert n_readable > 20  # not an all-False comparison

    def test_the_coverage_errors_do_not_depend_on_the_label_form(self):
        mask = CoverageMask({"c1": 4}, min_cov=5)
        with pytest.raises(ValueError, match="c1"):
            mask.add(_as_categories(_cache([("m1_pre", "cageA", "pre", "c1", 4, 6)])))
        with pytest.raises(ValueError, match="c9"):
            mask.add(_as_categories(_cache([("m1_pre", "cageA", "pre", "c9", 0, 6)])))
        # a contig name that is only in the list of names, on no row, is fine
        mask.add(_as_categories(_cache([("m1_pre", "cageA", "pre", "c1", 0, 6)])))


# --------------------------------------------------------------------------
# finish(): every stored row is filed under its site.  The rows of a heavy
# genome (more than a billion) were joined and sorted in one go, with an
# 8-byte order number per row beside them: the highest point of the whole
# job (one worker went from 23 GB to 54 GB there).  They are now placed
# piece by piece.  What must not change: rows grouped by site, and within a
# site in the order they arrived.
# --------------------------------------------------------------------------


def _sample_rows(sample, positions, a, t, g):
    """One sample's cache rows at ``positions``: reads of A, T and G per row."""
    cage = f"cage{sample % 3}"
    return pd.DataFrame(
        {
            "contig": "c1",
            "position": positions,
            "sample_id": f"s{sample}",
            "subjectID": f"mouse{sample}",
            "replicate": cage,
            "group": "fat",
            "timepoint": "post",
            "A": a,
            "C": 0,
            "G": g,
            "T": t,
            "total_coverage": np.asarray(a) + np.asarray(t) + np.asarray(g),
        }
    )


class TestFinishPlacesRows:
    # reads (A, T, G) of the four plain cases -> the verdict codes of T and G
    # (0 not covered, 1 absent, 3 present; min_cov is 5)
    _CASES = [
        ((2, 0, 0), {"T": 0, "G": 0}),  # 2 reads: below the coverage knob
        ((40, 0, 0), {"T": 1, "G": 1}),  # 40 A: covered, neither letter
        ((20, 20, 0), {"T": 3, "G": 1}),  # half T
        ((20, 0, 20), {"T": 1, "G": 3}),  # half G
    ]

    def _gatherer(self, positions):
        """T and G rose at every position (one cage; only the sites and the
        letters matter to ``add`` and ``finish``)."""
        rises = pd.DataFrame(
            [
                _rise("cage0", "fat", int(p), letter)
                for p in positions
                for letter in "TG"
            ]
        )
        return SiteEvidenceGatherer(rises, model=MODEL, min_freq=0.05, min_cov=5)

    def test_rows_are_grouped_by_site_in_the_order_they_arrived(self):
        """12 samples x 30 sites, one of the four plain cases per row, cut into
        shuffled pieces of 17 rows (so one piece holds several samples, the
        same site more than once, and its sites in no order).  Site 1005 is a
        candidate with no row at all.  Expected, built from the pieces alone:
        per site, its (sample, T verdict, G verdict) rows in arrival order."""
        rng = np.random.default_rng(7)
        positions = np.arange(1000, 1030)
        frames = []
        for sample in range(12):
            case = rng.integers(0, len(self._CASES), size=len(positions))
            reads = np.array([self._CASES[k][0] for k in case])
            rows = _sample_rows(
                sample, positions, reads[:, 0], reads[:, 1], reads[:, 2]
            )
            rows["case"] = case
            frames.append(rows[rows["position"] != 1005])
        rows = pd.concat(frames).sample(frac=1, random_state=3).reset_index(drop=True)
        pieces = [rows.iloc[i : i + 17] for i in range(0, len(rows), 17)]
        assert max(p["position"].duplicated().sum() for p in pieces) > 0

        expected = {int(p): [] for p in positions}
        for piece in pieces:
            for position, sample_id, case in zip(
                piece["position"], piece["sample_id"], piece["case"]
            ):
                codes = self._CASES[case][1]
                expected[int(position)].append((sample_id, codes["T"], codes["G"]))

        gatherer = self._gatherer(positions)
        for piece in pieces:
            gatherer.add(piece.drop(columns="case"))
        evidence = gatherer.finish()

        assert evidence.n_rows == len(rows) == 12 * 29
        assert evidence.site_start[0] == 0 and evidence.site_start[-1] == len(rows)
        assert evidence.site_start.dtype == np.int64
        assert evidence.sample.dtype == np.int32
        got = {}
        for k, (_, position) in enumerate(evidence.sites):
            here = slice(evidence.site_start[k], evidence.site_start[k + 1])
            got[int(position)] = list(
                zip(
                    evidence.sample_ids[evidence.sample[here]].tolist(),
                    evidence.status["T"][here].tolist(),
                    evidence.status["G"][here].tolist(),
                )
            )
        assert got == expected
        assert got[1005] == []  # the candidate nobody has a row at
        # all four cases really occur, so the verdict columns were not mixed up
        seen = {(t, g) for site in got.values() for _, t, g in site}
        assert seen == {(0, 0), (1, 1), (3, 1), (1, 3)}

    def test_candidates_without_a_single_row_give_empty_arrays(self):
        evidence = self._gatherer([2000, 2100]).finish()
        assert evidence.n_rows == 0
        assert evidence.site_start.tolist() == [0, 0, 0]
        assert evidence.sample.dtype == np.int32
        assert sorted(evidence.status) == ["G", "T"]
        assert all(codes.dtype == np.uint8 for codes in evidence.status.values())

    def test_placing_the_rows_takes_no_second_copy_of_them(self):
        """A heavy genome stores more than a billion rows (12 bytes each with
        four letters).  Filing them under their sites must not build a list
        as long as all the rows beside the result: the sort order alone was 8
        bytes a row, and the step took one worker from 23 GB to 54 GB.

        The ceiling is what the step has to hold, not what any version uses:

        * the result itself: per row a 4-byte sample number and one byte per
          letter;
        * per site: how many rows it has and its next free slot (8 bytes
          each; three such numbers allowed);
        * working arrays for ONE stored piece: 128 bytes per row of a piece
          is generous (sixteen 8-byte numbers a row).

        Numbers: 8,000 sites x 100 samples (one piece per sample) = 800,000
        rows, T only -> result 5 bytes a row = 4.0 MB; sites 0.19 MB; one
        piece 8,000 x 128 = 1.02 MB; ceiling 5.2 MB.  Joining and sorting all
        rows needs the site numbers joined (3.2 MB), the order (6.4 MB) and
        the sorted copy (3.2 MB) at once.
        """
        n_sites, n_samples = 8_000, 100
        positions = np.arange(1000, 1000 + n_sites)
        rises = pd.DataFrame(
            {
                "contig": "c1",
                "position": positions,
                "gene_id": "g1",
                "replicate": "cage0",
                "group": "fat",
                "allele": "T",
                "diff_mean": 0.5,
                "subjectID_count": 1,
            }
        )
        gatherer = SiteEvidenceGatherer(rises, model=MODEL, min_freq=0.05, min_cov=5)
        rng = np.random.default_rng(11)
        # sample s carries T (20 A / 20 T) at the sites where site + s is a
        # multiple of 10; its rows arrive in a shuffled order of the sites
        site_index = np.arange(n_sites)
        for sample in range(n_samples):
            t_reads = np.where((site_index + sample) % 10 == 0, 20, 0)
            shuffled = rng.permutation(n_sites)
            gatherer.add(
                _sample_rows(
                    sample,
                    positions[shuffled],
                    (40 - t_reads)[shuffled],
                    t_reads[shuffled],
                    0,
                )
            )
        n_rows, piece_rows = n_sites * n_samples, n_sites
        ceiling = n_rows * (4 + 1) + n_sites * 8 * 3 + piece_rows * 128

        # Only what the step itself allocates is counted: tracing starts after
        # the rows are stored (numpy reports its arrays to tracemalloc).
        tracemalloc.start()
        try:
            before, _ = tracemalloc.get_traced_memory()
            tracemalloc.reset_peak()
            evidence = gatherer.finish()
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        added = peak - before

        # the answer itself, on the large input: every site holds the 100
        # samples in arrival order, with T present exactly where it was put
        assert evidence.site_start.tolist() == list(range(0, n_rows + 1, n_samples))
        by_site = evidence.sample.reshape(n_sites, n_samples)
        assert (by_site == np.arange(n_samples)).all()
        carried = (site_index[:, None] + np.arange(n_samples)[None, :]) % 10 == 0
        assert (
            evidence.status["T"].reshape(n_sites, n_samples) == np.where(carried, 3, 1)
        ).all()
        assert added < ceiling, (
            f"placing the rows added {added / 1e6:.1f} MB for a result of "
            f"{n_rows * 5 / 1e6:.1f} MB (ceiling {ceiling / 1e6:.2f} MB)"
        )
