"""Which dN/dS jobs a run asks for, and where their outputs live.

dN/dS compares each mouse's earlier and later sample at a list of significant
sites.  The unit of work is a **cell**: a *scope* plus one *group*.

* Within-group test types (a test of one group's change over time): the scope
  is the timepoint pair.  A group that sits in several comparisons of that
  timepoint pair (a shared reference group) is ONE cell, fed by the results
  table of every one of those comparisons.
* Between-group test types: the scope is the comparison, because there the
  significant sites belong to the comparison.

Small example used below: one timepoint pair ``a_b`` and two comparisons,
``g1_c`` and ``g2_c``, that share the group ``c``.  Paired mice: ``m1`` (g1),
``m2`` (g2), ``m3`` and ``m4`` (c).

==============  =======================  ==============================
test type       cells                    tables read by the ``c`` cell
==============  =======================  ==============================
within-group    (a_b, g1) (a_b, c)       g1_c's table AND g2_c's table
                (a_b, g2)
between-group   (a_b-g1_c, g1 and c)     the comparison's own table
                (a_b-g2_c, g2 and c)
==============  =======================  ==============================

The helpers are sliced out of the ``.smk`` source and exec'd with stubs, as in
``test_cache_universe.py``.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest

PIPELINE = (
    Path(__file__).resolve().parents[1]
    / "alleleflux"
    / "smk_workflow"
    / "alleleflux_pipeline"
)
COMMON_SMK = PIPELINE / "shared" / "common.smk"
DYNAMIC_TARGETS_SMK = PIPELINE / "shared" / "dynamic_targets.smk"
SNAKEFILE = PIPELINE / "Snakefile"

# Helpers that live in common.smk (paths, scopes, mouse pairs) ...
COMMON_FUNCS = (
    "get_base_test_type",
    "comparison_timepoints",
    "dnds_uses_within_group_test",
    "dnds_scope",
    "build_dnds_scopes",
    "dnds_sentinel",
    "dnds_rollup_tables",
    "parse_metadata_for_timepoint_pairs",
)
# ... and the target generators that live in dynamic_targets.smk.
TARGET_FUNCS = ("dnds_site_tables", "dnds_cells", "generate_dnds_analysis_targets")

# The two comparisons of the small example, as the config lists them.
COMBOS = [{"treatment": "g1", "control": "c"}, {"treatment": "g2", "control": "c"}]
# Paired mice of each group (subject, earlier sample, later sample).
PAIRED = {
    "g1": [("m1", "x", "y")],
    "g2": [("m2", "x", "y")],
    "c": [("m3", "x", "y"), ("m4", "x", "y")],
}

# Digit-only group names on purpose: pandas reads such a column as numbers
# unless told otherwise, and a text filter then matches nothing.
SHEET = (
    "sample_id\tsubjectID\tgroup\ttime\n"
    "s1a\tm1\t20\ta\n"
    "s1b\tm1\t20\tb\n"  # m1: paired, group 20
    "s2a\tm2\t40\ta\n"
    "s2b\tm2\t40\tb\n"  # m2: paired, group 40
    "s3a\tm3\t40\ta\n"  # m3: only the earlier sample, so not a pair
)


def _slice_function(lines, name):
    """The source of one top-level ``def`` of a ``.smk`` file."""
    start = next(i for i, ln in enumerate(lines) if ln.startswith(f"def {name}("))
    end = start + 1
    while end < len(lines):
        ln = lines[end]
        if ln.strip() and not ln[0].isspace():
            break
        end += 1
    return "\n".join(lines[start:end])


def _load_common(within=True, sheet_path="", data_type="longitudinal"):
    """Exec the common.smk helpers with a stub run.

    ``within`` is ``DNDS_WITHIN_GROUP`` (does a within-group test feed dN/dS);
    ``sheet_path`` is the sample sheet the mouse pairs are read from.
    """
    lines = COMMON_SMK.read_text().splitlines()
    src = "\n\n".join(_slice_function(lines, f) for f in COMMON_FUNCS)
    namespace = {
        "os": os,
        "pd": pd,
        "config": {"input": {"metadata_path": str(sheet_path)}},
        "DATA_TYPE": data_type,
        "OUTDIR": "/out",
        "SENTINEL_DNDS": ".dnds_done",
        "DNDS_WITHIN_GROUP": within,
    }
    exec(compile(src, str(COMMON_SMK), "exec"), namespace)
    return namespace


def _load_targets(
    within, eligible, paired=PAIRED, use_dnds=True, data_type="longitudinal"
):
    """Exec the target generators on the small example.

    ``eligible`` maps a comparison's groups label to what ``get_eligible_mags``
    returns for it: ``(genome, group)`` tuples for a within-group test type,
    genome ids for a between-group one.  ``paired`` maps a group to its paired
    mice.  The scope table and the path helpers are the real ones.
    """
    namespace = _load_common(within=within, data_type=data_type)
    namespace["DNDS_SCOPES"] = namespace["build_dnds_scopes"](["a_b"], COMBOS, within)
    namespace["DN_DS_TEST_TYPE"] = (
        "single_sample_tTest" if within else "two_sample_paired_tTest"
    )
    namespace["config"] = {"analysis": {"use_dnds": use_dnds}}
    namespace["get_eligible_mags"] = lambda tp, gr, test_type: eligible[gr]
    namespace["parse_metadata_for_timepoint_pairs"] = lambda tp, group: paired[group]
    lines = DYNAMIC_TARGETS_SMK.read_text().splitlines()
    src = "\n\n".join(_slice_function(lines, f) for f in TARGET_FUNCS)
    exec(compile(src, str(DYNAMIC_TARGETS_SMK), "exec"), namespace)
    return namespace


def _table(test_type, comparison):
    """Path of one comparison's per-site results table."""
    return (
        f"/out/p_value_summary/a_b-{comparison}/"
        f"p_value_summary_{test_type}_a_b-{comparison}.tsv"
    )


class TestMousePairs:
    def test_pairs_of_one_group_survive_digit_only_names(self, tmp_path):
        sheet = tmp_path / "sheet.tsv"
        sheet.write_text(SHEET)
        pairs = _load_common(sheet_path=sheet)["parse_metadata_for_timepoint_pairs"]
        assert pairs("a_b", "20") == [("m1", "s1a", "s1b")]
        # m3 has one sample only, so group 40 has a single pair
        assert pairs("a_b", "40") == [("m2", "s2a", "s2b")]

    def test_a_group_absent_from_the_sheet_has_no_pair(self, tmp_path):
        sheet = tmp_path / "sheet.tsv"
        sheet.write_text(SHEET)
        pairs = _load_common(sheet_path=sheet)["parse_metadata_for_timepoint_pairs"]
        assert pairs("a_b", "60") == []

    def test_two_samples_of_one_mouse_at_one_timepoint_stop_the_run(self, tmp_path):
        sheet = tmp_path / "sheet.tsv"
        sheet.write_text(SHEET + "s1b_again\tm1\t20\tb\n")
        pairs = _load_common(sheet_path=sheet)["parse_metadata_for_timepoint_pairs"]
        with pytest.raises(ValueError, match="m1"):
            pairs("a_b", "20")

    def test_digit_only_subject_and_sample_names_stay_text(self, tmp_path):
        sheet = tmp_path / "sheet.tsv"
        sheet.write_text(
            "sample_id\tsubjectID\tgroup\ttime\n" "001\t7\t20\ta\n" "002\t7\t20\tb\n"
        )
        pairs = _load_common(sheet_path=sheet)["parse_metadata_for_timepoint_pairs"]
        assert pairs("a_b", "20") == [("7", "001", "002")]

    def test_single_timepoint_data_has_no_pairs_to_offer(self, tmp_path):
        sheet = tmp_path / "sheet.tsv"
        sheet.write_text(SHEET)
        pairs = _load_common(sheet_path=sheet, data_type="single")[
            "parse_metadata_for_timepoint_pairs"
        ]
        with pytest.raises(ValueError, match="longitudinal"):
            pairs("a", "20")


class TestWithinGroupFlag:
    """Is dN/dS fed by a within-group test?  Asked only when dN/dS is on."""

    def test_within_group_test_types_say_yes(self):
        flag = _load_common()["dnds_uses_within_group_test"]
        for test_type in (
            "single_sample_tTest",
            "single_sample_Wilcoxon",
            "lmm_across_time",
            "cmh_across_time",
        ):
            assert flag(True, test_type) is True

    def test_between_group_test_types_say_no(self):
        flag = _load_common()["dnds_uses_within_group_test"]
        for test_type in (
            "two_sample_paired_tTest",
            "two_sample_unpaired_tTest",
            "lmm",
        ):
            assert flag(True, test_type) is False

    def test_a_mistyped_test_name_stops_a_run_that_uses_dnds(self):
        flag = _load_common()["dnds_uses_within_group_test"]
        with pytest.raises(ValueError, match="single_sample_ttest"):
            flag(True, "single_sample_ttest")

    def test_a_mistyped_test_name_is_ignored_when_dnds_is_off(self):
        # a run that never does dN/dS must not stop over a setting it never reads
        flag = _load_common()["dnds_uses_within_group_test"]
        assert flag(False, "single_sample_ttest") is False


class TestScopesAndPaths:
    def test_scope_is_the_timepoint_pair_for_within_group_tests(self):
        assert _load_common(within=True)["dnds_scope"]("a_b", "g1_c") == "a_b"
        assert _load_common(within=False)["dnds_scope"]("a_b", "g1_c") == "a_b-g1_c"

    def test_within_group_scope_lists_every_comparison_of_the_timepoint_pair(self):
        build = _load_common()["build_dnds_scopes"]
        assert build(["a_b"], COMBOS, True) == {
            "a_b": [("a_b", "g1_c", "g1", "c"), ("a_b", "g2_c", "g2", "c")]
        }

    def test_between_group_scope_is_one_comparison(self):
        build = _load_common()["build_dnds_scopes"]
        assert build(["a_b"], COMBOS, False) == {
            "a_b-g1_c": [("a_b", "g1_c", "g1", "c")],
            "a_b-g2_c": [("a_b", "g2_c", "g2", "c")],
        }

    def test_group_names_written_as_numbers_in_the_config_become_text(self):
        # YAML reads ``treatment: 20`` as the number 20
        build = _load_common()["build_dnds_scopes"]
        scopes = build(["a_b"], [{"treatment": 20, "control": "c"}], True)
        assert scopes == {"a_b": [("a_b", "20_c", "20", "c")]}

    def test_sentinel_and_rollup_paths_name_scope_and_group(self):
        fns = _load_common()
        assert fns["dnds_sentinel"]("a_b", "40", "m2") == (
            "/out/dnds_analysis/a_b/40/m2/.dnds_done"
        )
        assert fns["dnds_rollup_tables"]("a_b", "40") == {
            "mouse_genome": "/out/dnds_analysis/a_b/40/dnds_mouse_genome_a_b_40.tsv",
            "mouse_gene": "/out/dnds_analysis/a_b/40/dnds_mouse_gene_a_b_40.tsv",
            "genome": "/out/dnds_analysis/a_b/40/dnds_genome_a_b_40.tsv",
            "mouse_genome_global": (
                "/out/dnds_analysis/a_b/40/dnds_mouse_genome_global_a_b_40.tsv"
            ),
        }


class TestCells:
    def test_a_shared_group_is_one_cell_fed_by_both_comparisons(self):
        fns = _load_targets(
            within=True,
            eligible={
                "g1_c": [("M1", "g1"), ("M1", "c")],
                "g2_c": [("M1", "g2"), ("M2", "c")],
            },
        )
        assert fns["dnds_cells"]() == [
            ("a_b", "g1", ["m1"]),
            ("a_b", "c", ["m3", "m4"]),
            ("a_b", "g2", ["m2"]),
        ]
        # the shared group reads one table per comparison it sits in ...
        assert fns["dnds_site_tables"]("a_b", "c") == [
            _table("single_sample", "g1_c"),
            _table("single_sample", "g2_c"),
        ]
        # ... a group of one comparison reads that comparison's table only
        assert fns["dnds_site_tables"]("a_b", "g1") == [_table("single_sample", "g1_c")]

    def test_a_comparison_where_the_shared_group_has_no_eligible_genome_gives_no_table(
        self,
    ):
        fns = _load_targets(
            within=True,
            eligible={"g1_c": [("M1", "g1")], "g2_c": [("M1", "g2"), ("M2", "c")]},
        )
        assert fns["dnds_site_tables"]("a_b", "c") == [_table("single_sample", "g2_c")]
        assert ("a_b", "c", ["m3", "m4"]) in fns["dnds_cells"]()

    def test_a_group_with_no_eligible_genome_anywhere_is_left_out(self):
        fns = _load_targets(within=True, eligible={"g1_c": [("M1", "g1")], "g2_c": []})
        assert fns["dnds_cells"]() == [("a_b", "g1", ["m1"])]

    def test_a_group_without_a_paired_mouse_gets_no_cell(self):
        fns = _load_targets(
            within=True,
            eligible={"g1_c": [("M1", "g1"), ("M1", "c")], "g2_c": []},
            paired={**PAIRED, "g1": []},
        )
        assert fns["dnds_cells"]() == [("a_b", "c", ["m3", "m4"])]

    def test_a_digit_only_group_from_the_eligibility_table_is_matched(self):
        # the eligibility reader may hand the group back as a number
        fns = _load_targets(
            within=True,
            eligible={"g1_c": [("M1", "g1")], "g2_c": []},
        )
        fns["DNDS_SCOPES"] = fns["build_dnds_scopes"](
            ["a_b"], [{"treatment": 20, "control": "c"}], True
        )
        fns["get_eligible_mags"] = lambda tp, gr, test_type: [("M1", 20)]
        fns["parse_metadata_for_timepoint_pairs"] = lambda tp, group: [("m9", "x", "y")]
        assert fns["dnds_cells"]() == [("a_b", "20", ["m9"])]

    def test_between_group_keeps_one_cell_per_comparison_and_group(self):
        fns = _load_targets(within=False, eligible={"g1_c": ["M1"], "g2_c": ["M1"]})
        assert fns["dnds_cells"]() == [
            ("a_b-g1_c", "g1", ["m1"]),
            ("a_b-g1_c", "c", ["m3", "m4"]),
            ("a_b-g2_c", "g2", ["m2"]),
            ("a_b-g2_c", "c", ["m3", "m4"]),
        ]
        assert fns["dnds_site_tables"]("a_b-g2_c", "c") == [
            _table("two_sample_paired", "g2_c")
        ]

    def test_between_group_comparison_without_an_eligible_genome_has_no_cell(self):
        fns = _load_targets(within=False, eligible={"g1_c": ["M1"], "g2_c": []})
        assert [scope for scope, _, _ in fns["dnds_cells"]()] == [
            "a_b-g1_c",
            "a_b-g1_c",
        ]


class TestTargets:
    def test_targets_are_the_four_rollup_tables_of_every_cell_each_once(self):
        fns = _load_targets(
            within=True,
            eligible={
                "g1_c": [("M1", "g1"), ("M1", "c")],
                "g2_c": [("M1", "g2"), ("M2", "c")],
            },
        )
        got = fns["generate_dnds_analysis_targets"]()
        expect = [
            path
            for group in ("g1", "c", "g2")
            for path in sorted(fns["dnds_rollup_tables"]("a_b", group).values())
        ]
        assert got == expect
        # the shared group sits in two comparisons but is asked for once
        assert len(got) == len(set(got)) == 12  # 3 cells x 4 tables

    def test_no_target_when_dnds_is_switched_off(self):
        fns = _load_targets(
            within=True, eligible={"g1_c": [("M1", "g1")], "g2_c": []}, use_dnds=False
        )
        assert fns["generate_dnds_analysis_targets"]() == []

    def test_no_target_for_single_timepoint_data(self):
        fns = _load_targets(
            within=True,
            eligible={"g1_c": [("M1", "g1")], "g2_c": []},
            data_type="single",
        )
        assert fns["generate_dnds_analysis_targets"]() == []

    def test_snakefile_asks_for_dnds_once_after_the_comparison_loop(self):
        # The cells of a timepoint pair read the eligibility tables of ALL its
        # comparisons, so the targets are gathered once, after the loop that
        # has made every comparison's eligibility table.
        text = SNAKEFILE.read_text()
        assert "generate_dnds_analysis_targets(tp, gr)" not in text
        loop_end = text.index("generate_significant_sites_summary_targets()")
        assert text.index("generate_dnds_analysis_targets()") > loop_end


DNDS_RULES = PIPELINE / "rules" / "dnds_analysis.smk"


def _rule_block(text, name):
    """The text of one ``rule <name>:`` block of a .smk file."""
    start = text.index(f"rule {name}:")
    nxt = text.find("\nrule ", start + 1)
    return text[start : nxt if nxt != -1 else len(text)]


class TestRuleFile:
    """The dN/dS rules call the commands and do no table work themselves."""

    def test_the_per_mouse_rule_writes_into_its_cell(self):
        block = _rule_block(DNDS_RULES.read_text(), "dnds_from_timepoints")
        assert 'dnds_sentinel("{scope}", "{group}", "{subject_id}")' in block
        assert "--group-analyzed" in block
        assert "witness_timepoints=False" in DNDS_RULES.read_text()
        # the done marker only after the command succeeded
        assert block.index("alleleflux-dnds-from-timepoints") < block.index(
            "touch {output.sentinel}"
        )

    def test_no_table_reading_or_old_setting_is_left_in_the_rules(self):
        text = DNDS_RULES.read_text()
        assert "pd.read_csv" not in text
        assert "group_analyzed" not in text
        assert "run:" not in text
        assert "--mag_ids" not in text

    @pytest.mark.parametrize("rule", ["dnds_from_timepoints", "dnds_rollup"])
    def test_every_param_is_used_in_the_shell_command(self, rule):
        block = _rule_block(DNDS_RULES.read_text(), rule)
        params = block[block.index("    params:") : block.index("    retries:")]
        names = [
            line.strip().split("=")[0]
            for line in params.splitlines()[1:]
            if line.startswith("        ")
            and not line.startswith("         ")
            and "=" in line
            and not line.strip().startswith("#")
        ]
        assert names, "no params found"
        shell = block[block.index("    shell:") :]
        assert [n for n in names if f"{{params.{n}}}" not in shell] == []

    def test_every_rollup_table_is_an_output_and_a_flag(self):
        """Each table named by dnds_rollup_tables is a rule output passed to
        the command as --out_<key>; a table added to one but not the other
        would never be written, or never be waited for."""
        block = _rule_block(DNDS_RULES.read_text(), "dnds_rollup")
        shell = block[block.index("    shell:") :]
        keys = _load_common()["dnds_rollup_tables"]("a_b", "g").keys()
        assert sorted(keys) == [
            "genome",
            "mouse_gene",
            "mouse_genome",
            "mouse_genome_global",
        ]
        for key in keys:
            assert (
                f'{key}=dnds_rollup_tables("{{scope}}", "{{group}}")["{key}"]' in block
            )
            assert f"--out_{key} {{output.{key}}}" in shell

    def test_the_rollup_waits_for_every_mouse_of_its_cell(self):
        block = _rule_block(DNDS_RULES.read_text(), "dnds_rollup")
        assert "dnds_cell_subjects(wildcards.scope, wildcards.group)" in block
        assert 'dnds_rollup_tables("{scope}", "{group}")' in block
