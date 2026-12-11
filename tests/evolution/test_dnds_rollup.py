"""The dN/dS roll-up: one cell's per-mouse results gathered into three tables.

A cell is a scope (a timepoint pair, or a comparison) plus one group.  Each
of its mice has a folder written by ``alleleflux-dnds-from-timepoints``: a
status table (one row per genome with significant sites) and, per genome
where the mouse's majority base changed, a genome summary, a gene summary
and a global dN/dS table.  The roll-up reads them and writes:

* ``mouse_genome``: one row per mouse and genome (status + that mouse's dN/dS);
* ``mouse_genome_global``: the same rows with that mouse's GLOBAL dN/dS, in a
  table of its own;
* ``mouse_gene``: one row per mouse and gene with a change;
* ``genome``: one row per genome, counting mice and cages and giving the
  SPREAD of the per-mouse ratios.  No ratio is built by adding mice up.

Two yardsticks for the same observed changes (NS = protein-changing, S =
silent):

* genome ratio: possible sites of EVERY base of the genes that changed;
* global ratio: possible sites of ONLY the codons that changed.

Hand-made cell used below (genome M1; numbers small enough to check by hand):

=====  ====  ===================  ==  ==  =========  ===============  ==========
mouse  cage  status               NS  S   possible   dN/dS            possible
                                          NS/S                        NS/S of
                                          (genes)                     changed
                                                                      codons ->
                                                                      global
=====  ====  ===================  ==  ==  =========  ===============  ==========
m1     c1    analysed             2   1   300/100    (2/300)/(1/100)  8/1 ->
                                                     = 0.6667         (2/8)/(1/1)
                                                                      = 0.25
m2     c1    analysed             1   0   300/100    none (no silent) 2/1 ->
                                                                      none
m3     c2    analysed, no change
m4     c2    sample_not_in_cache
=====  ====  ===================  ==  ==  =========  ===============  ==========

Genome M2: m1 analysed with ratio (3/300)/(1/200) = 2.0 and global ratio
(3/10)/(1/2) = 0.6; m2, m3 and m4 are not in M2's cache.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from alleleflux.scripts.evolution.dnds_rollup import (
    GENOME_COLUMNS,
    MOUSE_GENE_COLUMNS,
    MOUSE_GENOME_COLUMNS,
    MOUSE_GENOME_GLOBAL_COLUMNS,
    add_strain_word,
    gather_mouse_tables,
    mouse_replicates,
    summarise_genomes,
)

TEST_WORD = "single_sample_tTest_q_value"  # the command's file-name infix
TIMEPOINTS = "a_b"


def _write_mouse(cell_dir, subject, statuses, summaries=None):
    """One mouse folder as the dN/dS command writes it.

    ``statuses``: ``[(mag, n_sites, status, n_events), ...]``.
    ``summaries``: ``{mag: (ns, s, potential_ns, potential_s, global_ns,
    global_s)}`` for genomes where the mouse changed; one gene ``<mag>_g1``
    carries all of it.  ``potential_*`` are the whole gene's possible sites,
    ``global_*`` those of the changed codons only (the global table's
    yardstick).
    """
    folder = Path(cell_dir) / subject
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        statuses, columns=["mag_id", "n_significant_sites", "status", "n_codon_events"]
    ).to_csv(folder / f"{subject}_genome_status.tsv", sep="\t", index=False)
    for mag, (ns, s, pot_ns, pot_s, g_ns, g_s) in (summaries or {}).items():
        d_n, d_s = ns / pot_ns, s / pot_s
        ratio = d_n / d_s if d_s > 0 else np.nan
        (folder / mag).mkdir(exist_ok=True)
        prefix = folder / mag / f"{subject}_{mag}_{TEST_WORD}"
        pd.DataFrame(
            [
                dict(
                    mag_id=mag,
                    total_frac_ns=ns,
                    total_frac_s=s,
                    num_genes=1,
                    potential_NS_sites=pot_ns,
                    potential_S_sites=pot_s,
                    dN=d_n,
                    dS=d_s,
                    dN_dS_ratio=ratio,
                )
            ]
        ).to_csv(f"{prefix}_mag_summary_ng86.tsv", sep="\t", index=False)
        pd.DataFrame(
            [
                dict(
                    mag_id=mag,
                    gene_id=f"{mag}_g1",
                    total_frac_ns=ns,
                    total_frac_s=s,
                    num_codon_events=ns + s,
                    potential_S_sites_gene=pot_s,
                    potential_NS_sites_gene=pot_ns,
                    dN=d_n,
                    dS=d_s,
                    dN_dS_ratio=ratio,
                )
            ]
        ).to_csv(f"{prefix}_gene_summary_ng86.tsv", sep="\t", index=False)
        _write_global(f"{prefix}_global_dnds_ng86_summary.tsv", ns, s, g_ns, g_s)


def _write_global(path, ns, s, g_ns, g_s):
    """The global dN/dS table in the command's long layout (Metric, Value).

    Only the labels the roll-up reads plus the observed counts; the command
    also writes codon counts (k = 1/2/3, invalid), which the roll-up skips.
    """
    p_ns, p_s = ns / g_ns, s / g_s
    pd.DataFrame(
        {
            "Metric": [
                "Total Potential Non-Synonymous Sites (ns)",
                "Total Potential Synonymous Sites (s)",
                "Observed Non-Synonymous Substitutions (NS)",
                "Observed Synonymous Substitutions (S)",
                "pNS (NS / ns)",
                "pS (S / s)",
                "Global dN/dS (pNS/pS)",
            ],
            "Value": [g_ns, g_s, ns, s, p_ns, p_s, p_ns / p_s if p_s > 0 else np.nan],
        }
    ).to_csv(path, sep="\t", index=False)


def _write_sheet(path, rows):
    """A sample sheet: ``rows`` = ``[(subject, cage, group), ...]``, two timepoints each."""
    pd.DataFrame(
        [
            dict(sample_id=f"{s}_{t}", subjectID=s, replicate=c, group=g, time=t)
            for s, c, g in rows
            for t in TIMEPOINTS.split("_")
        ]
    ).to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture
def cell(tmp_path):
    """The hand-made cell of the module docstring, gathered."""
    cell_dir = tmp_path / "cell"
    _write_mouse(
        cell_dir,
        "m1",
        [("M1", 5, "analysed", 3), ("M2", 4, "analysed", 4)],
        # 3 changed codons -> 9 possible sites (8 + 1); 4 codons -> 12 (10 + 2)
        {"M1": (2, 1, 300, 100, 8, 1), "M2": (3, 1, 300, 200, 10, 2)},
    )
    _write_mouse(
        cell_dir,
        "m2",
        [("M1", 5, "analysed", 1), ("M2", 4, "sample_not_in_cache", 0)],
        {"M1": (1, 0, 300, 100, 2, 1)},
    )
    _write_mouse(
        cell_dir,
        "m3",
        [("M1", 5, "analysed", 0), ("M2", 4, "sample_not_in_cache", 0)],
    )
    _write_mouse(
        cell_dir,
        "m4",
        [("M1", 5, "sample_not_in_cache", 0), ("M2", 4, "sample_not_in_cache", 0)],
    )
    sheet = _write_sheet(
        tmp_path / "sheet.tsv",
        [("m1", "c1", "g"), ("m2", "c1", "g"), ("m3", "c2", "g"), ("m4", "c2", "g")],
    )
    replicates = mouse_replicates(sheet, ["m1", "m2", "m3", "m4"], "g", TIMEPOINTS)
    # (mouse_genome, mouse_gene, mouse_genome_global)
    return gather_mouse_tables(cell_dir, ["m1", "m2", "m3", "m4"], replicates)


class TestGather:
    def test_one_row_per_mouse_and_genome_with_its_cage(self, cell):
        mouse_genome, _, _ = cell
        assert list(mouse_genome.columns) == MOUSE_GENOME_COLUMNS
        assert len(mouse_genome) == 8
        row = mouse_genome.set_index(["subjectID", "mag_id"]).loc[("m1", "M1")]
        assert (row.replicate, row.status, row.n_codon_events) == ("c1", "analysed", 3)
        assert row.dN_dS_ratio == pytest.approx(0.6667, abs=1e-4)

    def test_no_change_and_not_in_cache_rows_have_no_numbers(self, cell):
        mouse_genome, _, _ = cell
        rows = mouse_genome.set_index(["subjectID", "mag_id"])
        for key in (("m3", "M1"), ("m4", "M1")):
            assert rows.loc[key, ["dN", "dS", "dN_dS_ratio"]].isna().all()
        assert rows.loc[("m3", "M1"), "status"] == "analysed"
        assert rows.loc[("m4", "M1"), "status"] == "sample_not_in_cache"

    def test_gene_rows_of_mice_with_changes(self, cell):
        _, mouse_gene, _ = cell
        assert list(mouse_gene.columns) == MOUSE_GENE_COLUMNS
        assert mouse_gene[["subjectID", "gene_id"]].values.tolist() == [
            ["m1", "M1_g1"],
            ["m1", "M2_g1"],
            ["m2", "M1_g1"],
        ]

    def test_global_table_has_the_main_tables_rows_and_no_main_table_has_global_columns(
        self, cell
    ):
        mouse_genome, _, mouse_global = cell
        assert list(mouse_global.columns) == MOUSE_GENOME_GLOBAL_COLUMNS
        keys = ["subjectID", "replicate", "mag_id", "status", "n_codon_events"]
        assert mouse_global[keys].equals(mouse_genome[keys])
        for columns in (MOUSE_GENOME_COLUMNS, GENOME_COLUMNS, MOUSE_GENE_COLUMNS):
            assert not [c for c in columns if "global" in c]

    def test_global_columns_use_the_changed_codons_as_yardstick(self, cell):
        _, _, mouse_global = cell
        rows = mouse_global.set_index(["subjectID", "mag_id"])
        m1 = rows.loc[("m1", "M1")]
        # same observed changes (2 NS, 1 S) as the genome ratio 0.6667 ...
        assert (m1.total_frac_ns, m1.total_frac_s) == (2, 1)
        assert (m1.global_potential_NS_sites, m1.global_potential_S_sites) == (8, 1)
        # ... measured against the 3 changed codons only: (2/8) / (1/1)
        assert (m1.global_dN, m1.global_dS) == (0.25, 1.0)
        assert m1.global_dN_dS_ratio == pytest.approx(0.25)
        assert rows.loc[("m1", "M2"), "global_dN_dS_ratio"] == pytest.approx(0.6)

    def test_global_ratio_blank_without_a_silent_change_or_without_a_change(self, cell):
        _, _, mouse_global = cell
        rows = mouse_global.set_index(["subjectID", "mag_id"])
        # m2 changed (yardstick 2/1 is there) but had no silent change
        assert rows.loc[("m2", "M1"), "global_potential_NS_sites"] == 2
        assert np.isnan(rows.loc[("m2", "M1"), "global_dN_dS_ratio"])
        # no change, or not in the cache: no global numbers at all
        global_columns = [
            c
            for c in MOUSE_GENOME_GLOBAL_COLUMNS
            if c.startswith(("global_", "total_"))
        ]
        assert len(global_columns) == 7
        for key in (("m3", "M1"), ("m4", "M1")):
            assert rows.loc[key, global_columns].isna().all()

    def test_a_genome_summary_without_its_global_table_stops(self, tmp_path):
        """The command writes both or neither; one alone means a broken folder."""
        _write_mouse(
            tmp_path / "cell",
            "m1",
            [("M1", 5, "analysed", 3)],
            {"M1": (2, 1, 300, 100, 8, 1)},
        )
        for path in (tmp_path / "cell" / "m1" / "M1").glob("*_global_dnds_*"):
            path.unlink()
        with pytest.raises(FileNotFoundError, match="m1.*M1.*global"):
            gather_mouse_tables(tmp_path / "cell", ["m1"], {"m1": "c1"})

    def test_reads_the_tables_the_real_command_writes(self, tmp_path):
        """End to end with the dN/dS command's own made-up genome.

        Guards the global table's labels: if the command renames one, this
        test fails instead of the roll-up writing blanks.  Expected numbers
        (checked by hand): the mouse changed 4 codons, 2 silent and 2
        protein-changing; whole genes give possible sites 20 / 4 -> ratio
        (2/20)/(2/4) = 0.2; the 4 changed codons give 9 / 3 -> global
        (2/9)/(2/3) = 0.3333.
        """
        from tests.evolution.test_dnds_cli import _run_dnds

        done, outdir = _run_dnds(tmp_path / "run")
        assert done.returncode == 0, done.stderr
        # the command ran with --prefix dnds: make it mouse "dnds" of a cell
        shutil.copytree(outdir, tmp_path / "cell" / "dnds")
        mouse_genome, mouse_gene, mouse_global = gather_mouse_tables(
            tmp_path / "cell", ["dnds"], {"dnds": "c1"}
        )
        row = mouse_genome.iloc[0]
        assert (row.status, row.n_codon_events) == ("analysed", 4)
        assert (row.total_frac_ns, row.total_frac_s) == (2, 2)
        assert (row.potential_NS_sites, row.potential_S_sites) == (20, 4)
        assert row.dN_dS_ratio == pytest.approx(0.2)
        row = mouse_global.iloc[0]
        assert (row.total_frac_ns, row.total_frac_s) == (2, 2)
        assert row.global_potential_NS_sites == pytest.approx(9)
        assert row.global_potential_S_sites == pytest.approx(3)
        assert row.global_dN_dS_ratio == pytest.approx(1 / 3)
        assert len(mouse_gene) == 2

    def test_a_listed_mouse_without_a_status_table_stops(self, tmp_path):
        _write_mouse(tmp_path / "cell", "m1", [("M1", 1, "analysed", 0)])
        with pytest.raises(FileNotFoundError, match="m2"):
            gather_mouse_tables(
                tmp_path / "cell", ["m1", "m2"], {"m1": "c1", "m2": "c1"}
            )


class TestSummariseGenomes:
    def test_genome_row_counts_mice_and_keeps_ratios_per_mouse(self, cell):
        mouse_genome, _, _ = cell
        genome = summarise_genomes(mouse_genome)
        assert list(genome.columns) == GENOME_COLUMNS
        m1 = genome.set_index("mag_id").loc["M1"]
        assert (m1.n_mice_examined, m1.n_mice_not_in_cache) == (3, 1)
        assert (m1.n_mice_with_changes, m1.n_cages_with_changes) == (2, 1)
        assert m1.n_mice_ratio_defined == 1
        for column in ("median_dN_dS", "min_dN_dS", "max_dN_dS"):
            assert m1[column] == pytest.approx(0.6667, abs=1e-4)

    def test_genomes_are_kept_apart(self, cell):
        mouse_genome, _, _ = cell
        m2 = summarise_genomes(mouse_genome).set_index("mag_id").loc["M2"]
        assert (m2.n_mice_examined, m2.n_mice_not_in_cache) == (1, 3)
        assert m2.median_dN_dS == pytest.approx(2.0)

    def test_spread_of_three_mice(self):
        mouse_genome = pd.DataFrame(
            dict(
                subjectID=["a", "b", "c"],
                replicate=["c1", "c2", "c3"],
                mag_id="M",
                status="analysed",
                n_significant_sites=4,
                n_codon_events=2,
                dN_dS_ratio=[0.5, 0.7, 1.2],
            )
        ).reindex(columns=MOUSE_GENOME_COLUMNS)
        row = summarise_genomes(mouse_genome).iloc[0]
        assert (row.median_dN_dS, row.min_dN_dS, row.max_dN_dS) == (0.7, 0.5, 1.2)
        assert row.n_cages_with_changes == 3


class TestStrainWord:
    def _strain_table(self, strain_dir, mag, rows):
        strain_dir.mkdir(exist_ok=True)
        pd.DataFrame(
            [
                dict(MAG_ID=mag, subjectID=s, transition=t, background=w)
                for s, t, w in rows
            ]
        ).to_csv(strain_dir / f"{mag}_strain_turnover.tsv", sep="\t", index=False)

    def test_strain_word_is_copied_not_used_as_a_filter(self, cell, tmp_path):
        mouse_genome, _, _ = cell
        strain_dir = tmp_path / "strain"
        self._strain_table(
            strain_dir,
            "M1",
            [
                ("m1", TIMEPOINTS, "strain_replacement"),
                ("m2", TIMEPOINTS, "stable"),
                ("m3", TIMEPOINTS, "undetermined"),
                ("m4", "a_x", "stable"),  # another transition: not this cell's
            ],
        )
        self._strain_table(strain_dir, "M2", [("m1", TIMEPOINTS, "stable")])
        got = add_strain_word(mouse_genome, strain_dir, TIMEPOINTS)
        assert len(got) == len(mouse_genome)
        words = got[got["mag_id"] == "M1"].set_index("subjectID")["strain_background"]
        assert words.to_dict() == {
            "m1": "strain_replacement",
            "m2": "stable",
            "m3": "undetermined",
            "m4": "not_in_strain_table",
        }
        genome = summarise_genomes(got).set_index("mag_id")
        # the mice WITH changes of M1 (m1, m2), counted by their strain word
        assert (
            genome.loc["M1", "mice_with_changes_by_strain_background"]
            == "stable:1, strain_replacement:1"
        )

    def test_a_genome_without_a_strain_table_stops(self, cell, tmp_path):
        mouse_genome, _, _ = cell
        (tmp_path / "strain").mkdir()
        with pytest.raises(FileNotFoundError, match="M1_strain_turnover"):
            add_strain_word(mouse_genome, tmp_path / "strain", TIMEPOINTS)

    def test_a_cell_where_no_genome_had_a_site_gets_the_column_and_no_row(
        self, tmp_path
    ):
        # Every mouse's status table is header-only: no genome had a
        # significant site in this cell (for instance a short interval where
        # no site passed the threshold).  The tables come from the real gather
        # step on purpose: the bug was in the column types IT gives an empty
        # table (numbers), which the strain step then could not join on.
        for subject in ("m1", "m2"):
            _write_mouse(tmp_path / "cell", subject, [])
        mouse_genome, _, mouse_genome_global = gather_mouse_tables(
            tmp_path / "cell", ["m1", "m2"], {"m1": "c1", "m2": "c1"}
        )
        # No genome to look up, so no strain table is opened: an empty folder.
        (tmp_path / "strain").mkdir()
        for table in (mouse_genome, mouse_genome_global):
            got = add_strain_word(table, tmp_path / "strain", TIMEPOINTS)
            assert len(got) == 0
            assert got.columns.tolist() == table.columns.tolist() + [
                "strain_background"
            ]


class TestReplicates:
    def test_cage_of_each_mouse_from_the_sheet(self, tmp_path):
        sheet = _write_sheet(
            tmp_path / "s.tsv", [("101", "7", "20"), ("102", "8", "20")]
        )
        assert mouse_replicates(sheet, ["101", "102"], "20", TIMEPOINTS) == {
            "101": "7",
            "102": "8",
        }

    def test_without_a_replicate_column_the_mouse_is_its_own_replicate(self, tmp_path):
        sheet = _write_sheet(tmp_path / "s.tsv", [("m1", "c1", "g")])
        frame = pd.read_csv(sheet, sep="\t").drop(columns="replicate")
        frame.to_csv(sheet, sep="\t", index=False)
        assert mouse_replicates(sheet, ["m1"], "g", TIMEPOINTS) == {"m1": "m1"}

    def test_a_mouse_in_two_cages_stops(self, tmp_path):
        sheet = _write_sheet(tmp_path / "s.tsv", [("m1", "c1", "g")])
        frame = pd.read_csv(sheet, sep="\t")
        frame.loc[1, "replicate"] = "c2"
        frame.to_csv(sheet, sep="\t", index=False)
        with pytest.raises(ValueError, match="m1"):
            mouse_replicates(sheet, ["m1"], "g", TIMEPOINTS)


def _run_cli(tmp_path, subjects, group="g", strain_dir=None):
    """Run the roll-up as the workflow does; returns (CompletedProcess, out paths)."""
    out = {
        k: tmp_path / f"{k}.tsv"
        for k in ("mouse_genome", "mouse_gene", "genome", "mouse_genome_global")
    }
    cmd = [
        sys.executable, "-m", "alleleflux.scripts.evolution.dnds_rollup",
        "--cell_dir", str(tmp_path / "cell"),
        "--subjects", *subjects,
        "--metadata", str(tmp_path / "sheet.tsv"),
        "--group", group,
        "--timepoints", TIMEPOINTS,
        "--out_mouse_genome", str(out["mouse_genome"]),
        "--out_mouse_gene", str(out["mouse_gene"]),
        "--out_genome", str(out["genome"]),
        "--out_mouse_genome_global", str(out["mouse_genome_global"]),
    ]  # fmt: skip
    if strain_dir:
        cmd += ["--strain_turnover_dir", str(strain_dir)]
    return subprocess.run(cmd, capture_output=True, text=True), out


class TestCli:
    def test_no_change_anywhere_ends_cleanly_with_zero_counts(self, tmp_path):
        for subject in ("m1", "m2", "m3"):
            _write_mouse(tmp_path / "cell", subject, [("M1", 2, "analysed", 0)])
        _write_sheet(
            tmp_path / "sheet.tsv", [(s, "c1", "g") for s in ("m1", "m2", "m3")]
        )
        done, out = _run_cli(tmp_path, ["m1", "m2", "m3"])
        assert done.returncode == 0, done.stderr
        assert len(pd.read_csv(out["mouse_gene"], sep="\t")) == 0  # header only
        genome = pd.read_csv(out["genome"], sep="\t")
        assert genome[["n_mice_examined", "n_mice_with_changes"]].values.tolist() == [
            [3, 0]
        ]
        assert genome["median_dN_dS"].isna().all()
        mouse_global = pd.read_csv(out["mouse_genome_global"], sep="\t")
        assert len(mouse_global) == 3  # one row per mouse, no numbers
        assert mouse_global["global_dN_dS_ratio"].isna().all()

    def test_a_cell_where_no_genome_had_a_site_gives_header_only_tables(self, tmp_path):
        for subject in ("m1", "m2"):
            _write_mouse(tmp_path / "cell", subject, [])
        _write_sheet(tmp_path / "sheet.tsv", [(s, "c1", "g") for s in ("m1", "m2")])
        done, out = _run_cli(tmp_path, ["m1", "m2"])
        assert done.returncode == 0, done.stderr
        for path in out.values():
            assert len(pd.read_csv(path, sep="\t")) == 0

    def test_a_cell_where_no_genome_had_a_site_ends_cleanly_with_strain_words_on(
        self, tmp_path
    ):
        # Same empty cell as above, run as the workflow runs it when strain
        # words are switched on.  It must end cleanly and write the SAME
        # columns a cell with rows gets, so a reader of many cells can stack
        # them without a special case for the empty ones.
        for subject in ("m1", "m2"):
            _write_mouse(tmp_path / "cell", subject, [])
        _write_sheet(tmp_path / "sheet.tsv", [(s, "c1", "g") for s in ("m1", "m2")])
        strain_dir = tmp_path / "strain"
        strain_dir.mkdir()  # no genome is looked up, so no table is needed
        done, out = _run_cli(tmp_path, ["m1", "m2"], strain_dir=strain_dir)
        assert done.returncode == 0, done.stderr
        expected_columns = {
            "mouse_genome": MOUSE_GENOME_COLUMNS + ["strain_background"],
            "mouse_gene": MOUSE_GENE_COLUMNS,
            "genome": GENOME_COLUMNS + ["mice_with_changes_by_strain_background"],
            "mouse_genome_global": MOUSE_GENOME_GLOBAL_COLUMNS + ["strain_background"],
        }
        for key, columns in expected_columns.items():
            table = pd.read_csv(out[key], sep="\t")
            assert len(table) == 0  # header only
            assert table.columns.tolist() == columns

    def test_a_digit_only_subject_or_group_survives_the_roundtrip(self, tmp_path):
        for subject in ("101", "102"):
            _write_mouse(
                tmp_path / "cell",
                subject,
                [("M1", 2, "analysed", 1)],
                {"M1": (1, 1, 300, 100, 4.5, 1.5)},
            )
        _write_sheet(tmp_path / "sheet.tsv", [("101", "7", "20"), ("102", "8", "20")])
        done, out = _run_cli(tmp_path, ["101", "102"], group="20")
        assert done.returncode == 0, done.stderr
        mouse_genome = pd.read_csv(out["mouse_genome"], sep="\t", dtype=str)
        assert mouse_genome["subjectID"].tolist() == ["101", "102"]
        assert mouse_genome["replicate"].tolist() == ["7", "8"]
        genome = pd.read_csv(out["genome"], sep="\t")
        assert genome.loc[0, "n_cages_with_changes"] == 2
        mouse_global = pd.read_csv(out["mouse_genome_global"], sep="\t", dtype=str)
        assert mouse_global["subjectID"].tolist() == ["101", "102"]
        # (1/4.5) / (1/1.5) = 0.3333 for both mice
        assert pd.to_numeric(mouse_global["global_dN_dS_ratio"]).round(4).tolist() == [
            0.3333,
            0.3333,
        ]

    def test_strain_word_reaches_both_per_mouse_tables(self, tmp_path):
        _write_mouse(
            tmp_path / "cell",
            "m1",
            [("M1", 2, "analysed", 1)],
            {"M1": (1, 1, 300, 100, 4.5, 1.5)},
        )
        _write_sheet(tmp_path / "sheet.tsv", [("m1", "c1", "g")])
        strain_dir = tmp_path / "strain"
        strain_dir.mkdir()
        pd.DataFrame(
            [
                dict(
                    MAG_ID="M1",
                    subjectID="m1",
                    transition=TIMEPOINTS,
                    background="stable",
                )
            ]
        ).to_csv(strain_dir / "M1_strain_turnover.tsv", sep="\t", index=False)
        done, out = _run_cli(tmp_path, ["m1"], strain_dir=strain_dir)
        assert done.returncode == 0, done.stderr
        for key in ("mouse_genome", "mouse_genome_global"):
            table = pd.read_csv(out[key], sep="\t")
            assert table["strain_background"].tolist() == ["stable"]
