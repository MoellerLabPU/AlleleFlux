"""CMH pairs: a replicate counts only when BOTH groups have a row for it at the site.

The CMH test compares two groups replicate by replicate (the replicate is the
stratum).  ``prepare_cmh_input`` builds one site's table of pairs and returns
``None`` when fewer than ``min_sample_num`` replicates are present in both
groups.

The loader hands ``group`` and ``replicate`` over either as plain text or as
pandas categories, depending on whether the two timepoint files happen to
hold the same label sets.  A category remembers every label it has ever seen,
and a pandas groupby on categories fills in a zero row for every label
combination that has no data.  Left alone, that turned a replicate with NO
row in one group into a "pair" (reads on one side, zeros on the other), so
``min_sample_num`` was met by replicates that carry no comparison, and a
category label with no row at all reached R as an empty stratum, which
``mantelhaen.test`` refuses.

Contract pinned here: the table of pairs is the same whichever way the labels
are stored, and it is the one plain-text labels give.

Small example used throughout: one site, replicates 1-4; replicate 4 has
reads in ``fat`` and no row in ``control``.
"""

from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
import pytest

from alleleflux.scripts.statistics.CMH import (
    NUCLEOTIDES,
    prepare_cmh_input,
    run_cmh_test_in_r,
)

COLUMNS = ["contig", "position", "group", "replicate", *NUCLEOTIDES]


def _site(rows):
    """One site's rows as CMH receives them.

    ``rows``: (group, replicate, A reads, G reads); the other two bases are 0.
    """
    records = []
    for group, replicate, a, g in rows:
        counts = dict.fromkeys(NUCLEOTIDES, 0)
        counts["A"], counts["G"] = a, g
        records.append(
            {"contig": "c1", "position": 10, "group": group, "replicate": replicate}
            | counts
        )
    return pd.DataFrame(records, columns=COLUMNS)


def _as_categories(df, groups=None, replicates=None):
    """The same rows with ``group`` / ``replicate`` as categories.

    ``groups`` / ``replicates`` name the full label sets the category knows
    (more than the rows use, as after a filter); default: the labels present.
    """
    out = df.copy()
    out["group"] = pd.Categorical(out["group"], categories=groups)
    out["replicate"] = pd.Categorical(out["replicate"], categories=replicates)
    return out


def _plain(table):
    """A pairs table with the replicate label as text, for comparing two results."""
    if table is None:
        return None
    return table.astype({"replicate": str}).reset_index(drop=True)


# Replicate 4: reads in fat, no row in control.
ONE_SIDED = [
    ("fat", "1", 20, 10),
    ("fat", "2", 18, 12),
    ("fat", "3", 25, 5),
    ("fat", "4", 15, 15),
    ("control", "1", 30, 0),
    ("control", "2", 28, 2),
    ("control", "3", 29, 1),
]


class TestPairsAreReplicatesInBothGroups:
    @pytest.mark.parametrize("as_categories", [False, True])
    def test_replicate_missing_from_one_group_is_not_a_pair(self, as_categories):
        site = _site(ONE_SIDED)
        if as_categories:
            site = _as_categories(site)
        pairs = prepare_cmh_input(site, "fat", "control", min_sample_num=2)
        assert sorted(pairs["replicate"].astype(str)) == ["1", "2", "3"]
        assert len(pairs) == 3  # what the CMH table reports as num_pairs

    @pytest.mark.parametrize("as_categories", [False, True])
    def test_the_floor_is_met_by_real_pairs_only(self, as_categories):
        """Four replicates, floor 4, one of them present in one group only:
        three real pairs, so the site is not tested."""
        site = _site(ONE_SIDED)
        if as_categories:
            site = _as_categories(site)
        assert prepare_cmh_input(site, "fat", "control", min_sample_num=4) is None

    @pytest.mark.parametrize("as_categories", [False, True])
    def test_complete_site_keeps_every_replicate(self, as_categories):
        site = _site(ONE_SIDED + [("control", "4", 27, 3)])
        if as_categories:
            site = _as_categories(site)
        pairs = prepare_cmh_input(site, "fat", "control", min_sample_num=4)
        assert sorted(pairs["replicate"].astype(str)) == ["1", "2", "3", "4"]
        row = pairs[pairs["replicate"].astype(str) == "4"].iloc[0]
        assert (row["fat_A"], row["fat_G"], row["control_A"], row["control_G"]) == (
            15,
            15,
            27,
            3,
        )

    def test_labels_the_rows_do_not_use_change_nothing(self):
        """After the group filter a category still lists the labels that were
        filtered out (another group, its replicates).  They add no pair."""
        site = _site(ONE_SIDED)
        wide = _as_categories(
            site,
            groups=["control", "fat", "other"],
            replicates=["1", "2", "3", "4", "5", "9"],
        )
        got = prepare_cmh_input(wide, "fat", "control", min_sample_num=2)
        want = prepare_cmh_input(site, "fat", "control", min_sample_num=2)
        pd.testing.assert_frame_equal(_plain(got), _plain(want))

    def test_across_time_shape_group_as_text_replicate_as_category(self):
        """The across-time test relabels ``group`` with the timepoint (text)
        and leaves ``replicate`` as it was loaded (a category)."""
        site = _site(
            [
                ("pre", "A", 30, 0),
                ("pre", "B", 28, 2),
                ("pre", "C", 29, 1),
                ("end", "A", 20, 10),
                ("end", "B", 18, 12),
            ]
        )
        mixed = site.copy()
        mixed["replicate"] = pd.Categorical(
            mixed["replicate"], categories=["A", "B", "C", "D"]
        )
        got = prepare_cmh_input(mixed, "pre", "end", min_sample_num=2)
        assert sorted(got["replicate"].astype(str)) == ["A", "B"]
        pd.testing.assert_frame_equal(
            _plain(got), _plain(prepare_cmh_input(site, "pre", "end", 2))
        )


class TestSameTableHoweverTheLabelsAreStored:
    def test_every_pattern_of_missing_rows_gives_the_text_result(self):
        """Brute force: 3 replicates x 2 groups = 6 possible rows; every one
        of the 64 subsets of rows, at floors 1, 2 and 3.  The category input
        (with labels the rows do not use) must give exactly the text result,
        ``None`` included."""
        cells = [(g, r) for g in ("fat", "control") for r in ("1", "2", "3")]
        reads = {
            ("fat", "1"): (20, 10),
            ("fat", "2"): (18, 12),
            ("fat", "3"): (25, 5),
            ("control", "1"): (30, 0),
            ("control", "2"): (28, 2),
            ("control", "3"): (29, 1),
        }
        checked = 0
        for present in itertools.product([False, True], repeat=len(cells)):
            rows = [(g, r, *reads[(g, r)]) for (g, r), on in zip(cells, present) if on]
            if not rows:
                continue
            site = _site(rows)
            wide = _as_categories(
                site,
                groups=["control", "fat", "other"],
                replicates=["1", "2", "3", "7"],
            )
            for floor in (1, 2, 3):
                want = prepare_cmh_input(site, "fat", "control", floor)
                got = prepare_cmh_input(wide, "fat", "control", floor)
                assert (got is None) == (want is None), (rows, floor)
                if want is not None:
                    pd.testing.assert_frame_equal(_plain(got), _plain(want))
                checked += 1
        assert checked == 63 * 3

    def test_number_of_pairs_never_exceeds_replicates_in_both_groups(self):
        """Random sites with holes: the pairs returned are always a subset of
        the replicates that have a row in both groups."""
        rng = np.random.default_rng(7)
        replicates = [str(i) for i in range(1, 9)]
        for _ in range(200):
            rows = [
                (g, r, int(rng.integers(0, 40)), int(rng.integers(0, 40)))
                for g in ("fat", "control")
                for r in replicates
                if rng.random() > 0.25
            ]
            site = _as_categories(
                _site(rows), groups=["control", "fat"], replicates=replicates
            )
            in_both = {r for g, r, *_ in rows if g == "fat"} & {
                r for g, r, *_ in rows if g == "control"
            }
            pairs = prepare_cmh_input(site, "fat", "control", min_sample_num=1)
            if pairs is not None:
                assert set(pairs["replicate"].astype(str)) <= in_both


class TestWhatReachesR:
    def test_category_site_with_a_one_sided_replicate_gets_the_text_p_value(self):
        """End to end for one site: the table built from category labels goes
        through R's ``mantelhaen.test`` and returns the p-value of the three
        real pairs.  A leftover category label would reach R as an empty
        stratum, which it refuses ("sample size in each stratum must be > 1")."""
        site = _site(ONE_SIDED)
        text_p = run_cmh_test_in_r(prepare_cmh_input(site, "fat", "control", 2))
        wide = _as_categories(
            site,
            groups=["control", "fat", "other"],
            replicates=["1", "2", "3", "4", "9"],
        )
        category_p = run_cmh_test_in_r(prepare_cmh_input(wide, "fat", "control", 2))
        assert category_p == pytest.approx(text_p, rel=1e-12)
        assert 0 < text_p < 1


# =============================================================================
# Informative bases, the status label, and the stop
# -----------------------------------------------------------------------------
# CMH compares the two groups INSIDE each replicate.  A base tells it something
# only if some replicate has reads of that base AND of another base: only then
# can the two groups differ in their mix of bases within a replicate.  A base
# that never shares a replicate with another base (a "lonely" base) carries no
# comparison, and handing it to R makes ``mantelhaen.test`` fail (a singular
# matrix with three or more bases, 0/0 with two).
#
# Contract pinned here:
#   * a lonely base is not handed to R; the replicates that show only that base
#     then hold no reads of the remaining bases and fall to the existing
#     "more than one read" filter;
#   * a site R answers today keeps exactly its p-value (enumerated below);
#   * R still failing, or answering NaN, is labelled ``unexplained`` and stops
#     the step after all sites are done; a written table never holds an empty
#     p-value.
# =============================================================================
from rpy2.rinterface_lib.embedded import RRuntimeError

import alleleflux.scripts.statistics.CMH as cmh_module
from alleleflux.scripts.statistics.CMH import (
    get_informative_strata,
    process_group,
    run_cmh_tests,
)
from alleleflux.scripts.utilities.utilities import UnexplainedEmptyPValueError

FULL_COLUMNS = ["contig", "gene_id", "position", "group", "replicate", *NUCLEOTIDES]


def _site_from_counts(rows, position=10):
    """One site's rows from (group, replicate, {base: reads}); other bases are 0.

    Example: [("fat", "1", {"A": 3, "G": 1})] -> one row with A=3, G=1, T=0, C=0.
    """
    records = []
    for group, replicate, counts in rows:
        record = {
            "contig": "c1",
            "gene_id": "g1",
            "position": position,
            "group": group,
            "replicate": str(replicate),
        }
        record.update(dict.fromkeys(NUCLEOTIDES, 0))
        record.update(counts)
        records.append(record)
    return pd.DataFrame(records, columns=FULL_COLUMNS)


def _old_informative_rule(pivoted_df, group_1_name, group_2_name):
    """The rule before the fix: a base is kept if it has any read at the site."""
    informative = []
    for base in NUCLEOTIDES:
        col1 = f"{group_1_name}_{base}"
        col2 = f"{group_2_name}_{base}"
        if col1 in pivoted_df.columns and col2 in pivoted_df.columns:
            if pivoted_df[col1].sum() > 0 or pivoted_df[col2].sum() > 0:
                informative.append(base)
    return informative


def _r_p_value_or_nan(table):
    """R's p-value for a pairs table; NaN when R refuses the table."""
    try:
        return float(run_cmh_test_in_r(table))
    except RRuntimeError:
        return float("nan")


# Site A: every replicate shows a single base.  Replicates 1-3 show only T in
# both groups, replicate 4 shows only C.  Two bases have reads, but never in the
# same replicate, so no replicate holds a comparison.
SITE_A = [
    (group, replicate, counts)
    for replicate, counts in [
        ("1", {"T": 10}),
        ("2", {"T": 12}),
        ("3", {"T": 8}),
        ("4", {"C": 9}),
    ]
    for group in ("fat", "control")
]

# Site B (from a real site): three bases; T is seen only in replicate 2, which
# shows nothing else.  (replicate, control_A, fat_A, control_T, fat_T, control_G, fat_G)
SITE_B_ROWS = [
    (1, 8, 10, 0, 0, 0, 4),
    (2, 0, 0, 1, 3, 0, 0),
    (3, 36, 7, 0, 0, 0, 8),
    (4, 4, 22, 0, 0, 5, 0),
    (5, 3, 10, 0, 0, 0, 0),
    (6, 10, 5, 0, 0, 0, 3),
    (7, 3, 2, 0, 0, 1, 1),
    (8, 7, 9, 0, 0, 3, 0),
]
SITE_B = [
    row
    for rep, c_a, f_a, c_t, f_t, c_g, f_g in SITE_B_ROWS
    for row in (
        ("control", rep, {"A": c_a, "T": c_t, "G": c_g}),
        ("fat", rep, {"A": f_a, "T": f_t, "G": f_g}),
    )
]
# R's answer for site B once T (and with it replicate 2) is left out: 7 replicates.
SITE_B_P_VALUE = 0.073219212425803

# Site C: bases in two separate pairs.  A and G share replicates 1-2, T and C
# share replicates 3-4.  Every base shares a replicate with another base, so all
# four are informative, yet the A/G world and the T/C world never meet and R
# cannot solve the table.
SITE_C = [
    ("fat", "1", {"A": 10, "G": 4}),
    ("control", "1", {"A": 5, "G": 9}),
    ("fat", "2", {"A": 8, "G": 6}),
    ("control", "2", {"A": 3, "G": 11}),
    ("fat", "3", {"T": 10, "C": 4}),
    ("control", "3", {"T": 5, "C": 9}),
    ("fat", "4", {"T": 8, "C": 6}),
    ("control", "4", {"T": 3, "C": 11}),
]


class TestInformativeBases:
    def _pivoted(self, rows):
        """Rows: (replicate, {"fat_A": n, ...}); missing columns are 0."""
        columns = [f"{g}_{b}" for b in NUCLEOTIDES for g in ("fat", "control")]
        records = []
        for replicate, counts in rows:
            record = {"contig": "c1", "position": 10, "replicate": replicate}
            record.update(dict.fromkeys(columns, 0))
            record.update(counts)
            records.append(record)
        return pd.DataFrame(records)

    def test_two_bases_in_one_replicate_are_informative(self):
        pivoted = self._pivoted([("1", {"fat_A": 5, "fat_G": 2, "control_A": 7})])
        assert get_informative_strata(pivoted, "fat", "control") == ["A", "G"]

    def test_sharing_a_replicate_across_the_two_groups_counts(self):
        # Replicate 1: fat shows only A, control shows only G.  That is the
        # strongest comparison there is, so both bases are informative.
        pivoted = self._pivoted([("1", {"fat_A": 5, "control_G": 6})])
        assert get_informative_strata(pivoted, "fat", "control") == ["A", "G"]

    def test_base_alone_in_its_replicates_is_not_informative(self):
        pivoted = self._pivoted(
            [
                ("1", {"fat_A": 5, "control_G": 6}),
                ("2", {"fat_T": 3, "control_T": 1}),  # T never meets another base
            ]
        )
        assert get_informative_strata(pivoted, "fat", "control") == ["A", "G"]

    def test_no_replicate_with_two_bases_gives_no_informative_base(self):
        pivoted = self._pivoted(
            [("1", {"fat_T": 5, "control_T": 6}), ("2", {"fat_C": 3, "control_C": 1})]
        )
        assert get_informative_strata(pivoted, "fat", "control") == []

    def test_order_follows_the_nucleotide_list(self):
        pivoted = self._pivoted(
            [("1", {"fat_C": 1, "fat_G": 1, "fat_T": 1, "fat_A": 1})]
        )
        assert get_informative_strata(pivoted, "fat", "control") == NUCLEOTIDES

    def test_base_without_reads_is_not_returned(self):
        pivoted = self._pivoted([("1", {"fat_A": 5, "control_G": 6})])
        informative = get_informative_strata(pivoted, "fat", "control")
        assert "T" not in informative and "C" not in informative


class TestLonelyBaseSites:
    def test_single_base_replicates_only_is_not_tested(self):
        site = _site_from_counts(SITE_A)
        assert prepare_cmh_input(site, "fat", "control", min_sample_num=2) is None

    def test_lonely_base_is_dropped_and_r_answers(self):
        site = _site_from_counts(SITE_B)
        pairs = prepare_cmh_input(site, "fat", "control", min_sample_num=7)
        assert pairs is not None
        base_columns = [c for c in pairs.columns if c.split("_")[-1] in NUCLEOTIDES]
        assert sorted(base_columns) == ["control_A", "control_G", "fat_A", "fat_G"]
        # Replicate 2 showed only T: no reads of A or G, removed by the existing
        # "more than one read" filter.
        assert sorted(pairs["replicate"].astype(str)) == list("1345678")
        assert run_cmh_test_in_r(pairs) == pytest.approx(SITE_B_P_VALUE, abs=1e-12)

    def test_lonely_base_site_below_minimum_is_not_tested(self):
        # Only 7 replicates carry informative reads; a floor of 8 is not met.
        site = _site_from_counts(SITE_B)
        assert prepare_cmh_input(site, "fat", "control", min_sample_num=8) is None

    def test_r_refuses_site_b_under_the_old_rule(self, monkeypatch):
        # Documents the failure being fixed: with T handed over, R cannot answer.
        monkeypatch.setattr(cmh_module, "get_informative_strata", _old_informative_rule)
        site = _site_from_counts(SITE_B)
        pairs = prepare_cmh_input(site, "fat", "control", min_sample_num=7)
        with pytest.raises(RRuntimeError):
            run_cmh_test_in_r(pairs)


class TestStatusAndStop:
    def _key_and_site(self, rows):
        site = _site_from_counts(rows)
        return (("c1", "g1", 10), site)

    def test_r_number_is_labelled_ok(self):
        result = process_group(
            self._key_and_site(SITE_B), 7, "fat", "control", "MAG1", None
        )
        assert result["status_CMH"] == "ok"
        assert result["p_value_CMH"] == pytest.approx(SITE_B_P_VALUE, abs=1e-12)
        assert result["notes"] == ""

    def test_r_error_is_labelled_unexplained_and_keeps_the_message(self):
        result = process_group(
            self._key_and_site(SITE_C), 4, "fat", "control", "MAG1", None
        )
        assert result["status_CMH"] == "unexplained"
        assert np.isnan(result["p_value_CMH"])
        assert "RRuntimeError" in result["notes"]

    def test_r_nan_is_labelled_unexplained(self, monkeypatch):
        monkeypatch.setattr(cmh_module, "run_cmh_test_in_r", lambda table: float("nan"))
        result = process_group(
            self._key_and_site(SITE_B), 7, "fat", "control", "MAG1", None
        )
        assert result["status_CMH"] == "unexplained"
        assert np.isnan(result["p_value_CMH"])
        assert "R returned no p-value" in result["notes"]

    def _one_good_one_unsolvable(self, unsolvable_position):
        """Site B at position 10 (R answers) and site C (R cannot solve it)."""
        good = _site_from_counts(SITE_B, position=10)
        bad = _site_from_counts(SITE_C, position=unsolvable_position)
        return pd.concat([good, bad], ignore_index=True)

    def test_unanswered_site_is_kept_for_the_caller(self):
        # run_cmh_tests does not stop by itself: for longitudinal data it runs
        # once per timepoint, and the stop must come after ALL timepoints.  So it
        # hands back every tested site, the unanswered one with its marker.
        out = run_cmh_tests(
            self._one_good_one_unsolvable(20), "MAG1", cpus=1, min_sample_num=4
        )
        assert out.set_index("position")["status_CMH"].to_dict() == {
            10: "ok",
            20: "unexplained",
        }

    def test_stop_comes_once_and_names_the_sites_of_every_timepoint(self):
        # Two timepoints, each with one site R cannot solve (positions 20 and 30).
        # One error lists both, with the timepoint of each.
        per_timepoint = [
            run_cmh_tests(
                self._one_good_one_unsolvable(position),
                "MAG1",
                cpus=1,
                min_sample_num=4,
                timepoint=timepoint,
            )
            for timepoint, position in (("pre", 20), ("post", 30))
        ]
        with pytest.raises(UnexplainedEmptyPValueError, match="CMH: 2 tested") as error:
            cmh_module.combine_results_or_stop(per_timepoint)
        message = str(error.value)
        assert "pre" in message and "post" in message
        assert "20" in message and "30" in message

    def test_combined_table_holds_every_timepoint_when_all_sites_are_answered(self):
        per_timepoint = [
            run_cmh_tests(
                _site_from_counts(SITE_B),
                "MAG1",
                cpus=1,
                min_sample_num=7,
                timepoint=timepoint,
            )
            for timepoint in ("pre", "post")
        ]
        combined = cmh_module.combine_results_or_stop(per_timepoint)
        assert combined["timepoint_analyzed"].tolist() == ["pre", "post"]
        assert combined["status_CMH"].tolist() == ["ok", "ok"]
        assert combined["p_value_CMH"].notna().all()

    def test_step_returns_statuses_when_every_site_is_answered(self):
        df = _site_from_counts(SITE_B)
        out = run_cmh_tests(df, "MAG1", cpus=1, min_sample_num=7)
        assert list(out["status_CMH"]) == ["ok"]
        assert out["p_value_CMH"].notna().all()


def _enumerated_sites(bases, replicates, counts=(0, 2)):
    """Every table of 2 groups x ``bases`` x ``replicates`` with one of ``counts`` reads per cell."""
    cells = [
        (group, replicate, base)
        for group in ("fat", "control")
        for replicate in replicates
        for base in bases
    ]
    for cell_counts in itertools.product(counts, repeat=len(cells)):
        per_row = {}
        for (group, replicate, base), count in zip(cells, cell_counts):
            per_row.setdefault((group, replicate), {})[base] = count
        yield _site_from_counts(
            [(group, replicate, c) for (group, replicate), c in per_row.items()]
        )


@pytest.mark.parametrize(
    "bases, replicates, min_sample_num, counts, n_tables",
    [
        (("A", "T", "G"), ("1", "2"), 2, (0, 2), 4096),
        (("A", "G"), ("1", "2", "3"), 3, (0, 2), 4096),
        # Cells with exactly ONE read: a replicate can then end with a total of
        # one read, which is what the "more than one read" filter acts on.
        (("A", "G"), ("1", "2"), 2, (0, 1, 2), 6561),
    ],
    ids=[
        "3_bases_x_2_replicates",
        "2_bases_x_3_replicates",
        "2_bases_x_2_replicates_with_single_reads",
    ],
)
def test_new_rule_never_changes_a_p_value_r_already_gave(
    bases, replicates, min_sample_num, counts, n_tables, monkeypatch
):
    """Brute force over every table of a small layout.

    Two layouts have 12 cells with 0 or 2 reads each (4,096 tables); the third
    has 8 cells with 0, 1 or 2 reads each (6,561 tables).

    For every table, build the pairs table with the OLD base rule and with the
    new one.

      * same pairs table  -> same input to R -> same p-value, nothing to check;
      * different table   -> the new rule changed what R sees, so R must NOT
        have had a number for the old table (it raised, or returned NaN).

    Together: whenever the old route gave a finite p-value, the new route gives
    the identical one.  Also: the new rule never tests a site the old one skipped.
    """
    tables = same = changed = 0
    for site in _enumerated_sites(bases, replicates, counts):
        tables += 1
        new_pairs = prepare_cmh_input(site, "fat", "control", min_sample_num)
        with monkeypatch.context() as old_world:
            old_world.setattr(
                cmh_module, "get_informative_strata", _old_informative_rule
            )
            old_pairs = prepare_cmh_input(site, "fat", "control", min_sample_num)

        if old_pairs is None:
            assert new_pairs is None, site
            same += 1
            continue
        if new_pairs is not None and old_pairs.reset_index(drop=True).equals(
            new_pairs.reset_index(drop=True)
        ):
            same += 1
            continue

        # The new rule changed (or removed) this site's table.
        changed += 1
        old_p = _r_p_value_or_nan(old_pairs)
        assert not np.isfinite(old_p), (
            f"old rule gave p = {old_p} and the new rule changes the table:\n"
            f"{site}\nold:\n{old_pairs}\nnew:\n{new_pairs}"
        )

    assert tables == n_tables
    assert same + changed == tables
    # The check is not empty: the new rule does change some tables.
    assert changed > 0


# --- The two columns that say which group / timepoint a row is about ---------


def test_table_carries_group_and_timepoint_columns():
    # Every CMH table has `group_analyzed` and `timepoint_analyzed` right after
    # the site's identifiers, as text, in all three modes.  The old names
    # (`time`, `analyzed_group`) are gone.
    site = _site_from_counts(SITE_B)
    first_columns = [
        "mag_id",
        "contig",
        "gene_id",
        "position",
        "group_analyzed",
        "timepoint_analyzed",
    ]

    # 1. Between groups, longitudinal data: one call per timepoint.
    at_pre = run_cmh_tests(site, "MAG1", cpus=1, min_sample_num=7, timepoint="pre")
    assert list(at_pre.columns)[:6] == first_columns
    assert at_pre["group_analyzed"].tolist() == [""]
    assert at_pre["timepoint_analyzed"].tolist() == ["pre"]

    # 2. Between groups, one timepoint in the whole run: both empty.
    single = run_cmh_tests(site, "MAG1", cpus=1, min_sample_num=7)
    assert list(single.columns)[:6] == first_columns
    assert single["group_analyzed"].tolist() == [""]
    assert single["timepoint_analyzed"].tolist() == [""]

    # 3. Across time, inside one group: the two timepoints play the two groups.
    across_input = site.assign(
        time=site["group"].map({"control": "pre", "fat": "post"}), group="fat"
    )
    across = cmh_module.run_cmh_tests_across_time(
        across_input, "MAG1", cpus=1, min_sample_num=7, group_to_analyze="fat"
    )
    assert list(across.columns)[:6] == first_columns
    assert across["group_analyzed"].tolist() == ["fat"]
    assert across["timepoint_analyzed"].tolist() == [""]

    for table in (at_pre, single, across):
        assert "time" not in table.columns
        assert "analyzed_group" not in table.columns
