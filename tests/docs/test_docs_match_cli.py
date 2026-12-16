"""The documentation only names commands, flags and config forms that exist.

Why this exists.  Before release 0.2.0 the docs had drifted from the code
without anything noticing: the README told users to run ``alleleflux init``
(the command is ``alleleflux init-config``), the CLI reference listed flags of
13 tools that the tools no longer had, and every config example wrote a group
pair as a list where the workflow reads a ``treatment`` / ``control`` map.  A
user who copied any of them got an error.

These tests read ``README.md`` and every page under ``docs/source`` and check
what they show against the installed code:

    what the docs show                         checked against
    ``alleleflux <subcommand>``                the click group in alleleflux/cli.py
    ``alleleflux <subcommand> --flag``         that subcommand's options
    ``alleleflux-<tool>``                      [project.scripts] in pyproject.toml
    ``alleleflux-<tool> --flag`` (code block)  that tool's own ``--help``
    a YAML block with ``groups_combinations``  entries are {treatment, control} maps

Only what the docs SHOW is checked (a flag missing from the docs is not an
error here); the point is that nothing shown is wrong.
"""

from __future__ import annotations

import functools
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
DOCS_SOURCE = REPO / "docs" / "source"

# ``alleleflux-...`` words in the docs that are not command-line tools, each
# with the reason it is allowed.
NOT_A_TOOL = {
    "alleleflux-docs": "the name of the conda environment that builds the docs",
}


def _doc_files() -> list[Path]:
    """README.md and every documentation page.

    The bundled example datasets (``examples/example_data_*``) are data
    folders with generated READMEs; Sphinx does not build them (conf.py
    ``exclude_patterns``) and they are not read here either.
    """
    pages = [
        page
        for page in sorted(DOCS_SOURCE.rglob("*.md"))
        if not any(part.startswith("example_data_") for part in page.parts)
    ]
    return [REPO / "README.md", *pages]


def _label(path: Path) -> str:
    return str(path.relative_to(REPO))


def _code_blocks(text: str) -> list[tuple[str, str]]:
    """Every fenced code block of a Markdown text as (language, body).

    Example: a block opened with three backticks and ``bash`` gives
    ``("bash", "alleleflux run --config config.yml\\n")``.
    """
    blocks = []
    for match in re.finditer(
        r"^```+[ \t]*([\w{}-]*)[^\n]*\n(.*?)^```+[ \t]*$", text, re.S | re.M
    ):
        blocks.append((match.group(1).strip("{}").lower(), match.group(2)))
    return blocks


def _command_lines(text: str) -> list[str]:
    """The command lines written in a text's code blocks, one string each.

    A line ending in a backslash is joined with the next one, a leading
    ``$ `` prompt is dropped and ``# comments`` are left out.

    Example: ``"alleleflux-qc \\\\\\n    --cpus 4\\n# done"`` gives
    ``["alleleflux-qc      --cpus 4"]``.
    """
    lines = []
    for _language, body in _code_blocks(text):
        joined = re.sub(r"\\[ \t]*\n", " ", body)  # undo line continuations
        for line in joined.splitlines():
            line = line.strip()
            if line.startswith("$ "):
                line = line[2:].strip()
            if line and not line.startswith("#"):
                lines.append(line)
    return lines


def _flags(command_line: str) -> list[str]:
    """Every ``--flag`` written on one command line (``--a=1`` gives ``--a``).

    Text after a bare `` -- `` belongs to another program (Snakemake's own
    options after ``alleleflux run ... --``) and is not read.
    """
    own_part = re.split(r"\s--\s", command_line, maxsplit=1)[0]
    return re.findall(r"(?<![\w-])(--[A-Za-z][\w-]*)", own_part)


@functools.lru_cache(maxsize=None)
def _entry_points() -> dict[str, str]:
    """``{"alleleflux-qc": "package.module:main", ...}`` from pyproject.toml."""
    with open(REPO / "pyproject.toml", "rb") as handle:
        return tomllib.load(handle)["project"]["scripts"]


@functools.lru_cache(maxsize=None)
def _tool_flags(tool: str) -> frozenset[str]:
    """Every ``--flag`` in the ``--help`` text of one ``alleleflux-*`` tool.

    The tool's entry function is called in a fresh Python process (the same
    interpreter that runs the tests), so the answer does not depend on which
    ``alleleflux-*`` executables happen to be first on PATH.
    """
    module, function = _entry_points()[tool].split(":")
    code = (
        f"import sys; sys.argv = [{tool!r}, '--help']; "
        f"from {module} import {function}; {function}()"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, f"{tool} --help failed:\n{result.stderr[-800:]}"
    return frozenset(re.findall(r"(?<![\w-])(--[A-Za-z][\w-]*)", result.stdout))


def _subcommands() -> dict[str, frozenset[str]]:
    """``{"run": {"--config", ...}, "init-config": {...}, ...}`` of the main command."""
    from alleleflux.cli import cli

    return {
        name: frozenset(
            option
            for param in command.params
            for option in param.opts + param.secondary_opts
        )
        | {"--help"}
        for name, command in cli.commands.items()
    }


def test_the_docs_are_found():
    # Guards every test below against passing because nothing was read.
    files = _doc_files()
    assert REPO / "README.md" in files and len(files) > 15
    assert any(
        "alleleflux run" in line
        for f in files
        for line in _command_lines(f.read_text())
    )


def test_every_alleleflux_subcommand_in_the_docs_exists():
    """``alleleflux <word>`` on a command line: <word> is a real subcommand,
    and every ``--flag`` after it is one of that subcommand's options."""
    subcommands = _subcommands()
    problems = []
    for path in _doc_files():
        for line in _command_lines(path.read_text()):
            match = re.match(r"alleleflux\s+([a-z][\w-]*)", line)
            if not match:
                continue  # not a call of the main command (or only its own flags)
            name = match.group(1)
            if name not in subcommands:
                problems.append(
                    f"{_label(path)}: no subcommand {name!r} in: {line[:90]}"
                )
                continue
            for flag in _flags(line):
                if flag not in subcommands[name]:
                    problems.append(
                        f"{_label(path)}: 'alleleflux {name}' has no {flag} in: {line[:90]}"
                    )
    assert problems == []


def test_inline_mentions_of_the_main_command_name_real_subcommands():
    """`` `alleleflux <word>` `` in running text: <word> is a real subcommand."""
    subcommands = _subcommands()
    problems = []
    for path in _doc_files():
        for name in re.findall(r"`alleleflux\s+([a-z][\w-]*)[^`]*`", path.read_text()):
            if name not in subcommands:
                problems.append(f"{_label(path)}: `alleleflux {name}`")
    assert sorted(set(problems)) == []


def test_every_tool_named_in_the_docs_is_an_entry_point():
    """Every ``alleleflux-<name>`` written anywhere in the docs is installed."""
    tools = set(_entry_points())
    problems = []
    for path in _doc_files():
        for name in set(
            re.findall(r"(?<![\w/.-])alleleflux-[a-z][a-z0-9-]*", path.read_text())
        ):
            name = name.rstrip("-")
            if name not in tools and name not in NOT_A_TOOL:
                problems.append(f"{_label(path)}: {name}")
    assert sorted(problems) == []


def test_every_flag_in_a_docs_example_exists():
    """``alleleflux-<tool> --flag ...`` on a command line: the tool has that flag."""
    tools = set(_entry_points())
    problems = []
    for path in _doc_files():
        for line in _command_lines(path.read_text()):
            match = re.match(r"(alleleflux-[a-z][a-z0-9-]*)(\s|$)", line)
            if not match or match.group(1) not in tools:
                continue  # unknown names are reported by the test above
            tool = match.group(1)
            for flag in _flags(line):
                if flag not in _tool_flags(tool):
                    problems.append(
                        f"{_label(path)}: {tool} has no {flag} in: {line[:90]}"
                    )
    assert sorted(set(problems)) == []


def _group_pair_lists(node) -> list:
    """Every value stored under a ``groups_combinations`` key, at any depth."""
    found = []
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "groups_combinations":
                found.append(value)
            found.extend(_group_pair_lists(value))
    elif isinstance(node, list):
        for item in node:
            found.extend(_group_pair_lists(item))
    return found


def test_group_pairs_in_docs_are_treatment_control_maps():
    """A YAML example that sets ``groups_combinations`` writes each pair as
    ``{treatment: ..., control: ...}``, the only form the workflow reads.

        - treatment: "treatment"          read by the workflow
          control: "control"
        - ["treatment", "control"]        TypeError when the run starts
    """
    problems, checked = [], 0
    for path in _doc_files():
        for language, body in _code_blocks(path.read_text()):
            if language not in ("yaml", "yml") or "groups_combinations" not in body:
                continue
            try:
                parsed = yaml.safe_load(body)
            except yaml.YAMLError as error:
                problems.append(
                    f"{_label(path)}: YAML example does not parse ({error})"[:200]
                )
                continue
            for pairs in _group_pair_lists(parsed):
                checked += 1
                good = isinstance(pairs, list) and all(
                    isinstance(pair, dict) and {"treatment", "control"} <= set(pair)
                    for pair in pairs
                )
                if not good:
                    problems.append(
                        f"{_label(path)}: groups_combinations: {pairs!r}"[:200]
                    )
    assert problems == []
    assert checked > 0  # the docs do show at least one such example


def test_alleleflux_tools_lists_every_installed_tool_once():
    """``alleleflux tools`` shows a hand-written list (a category and one line
    of description per tool).  It must name every installed tool exactly once
    and nothing that is not installed, so a tool added to pyproject.toml
    without a line there fails this test.

        installed tools (pyproject.toml)     45
        listed by `alleleflux tools`         30   <- before 2026-12-15: 15 tools invisible
    """
    from alleleflux.cli import ALLELEFLUX_TOOLS

    listed = [name for tools in ALLELEFLUX_TOOLS.values() for name, _text in tools]
    installed = set(_entry_points()) - {
        "alleleflux"
    }  # the main command lists the others
    assert sorted(set(listed)) == sorted(listed), "a tool is listed twice"
    assert sorted(installed - set(listed)) == [], "installed but not listed"
    assert sorted(set(listed) - installed) == [], "listed but not installed"


def test_the_main_help_text_names_real_subcommands():
    """The Quick Start lines in ``alleleflux --help`` name commands that exist."""
    from alleleflux.cli import cli

    named = set(re.findall(r"alleleflux\s+([a-z][\w-]*)", cli.help or ""))
    assert named and named <= set(cli.commands)


@pytest.mark.parametrize("tool", sorted(_entry_points()))
def test_every_entry_point_answers_help(tool):
    """Each installed command prints its help: its module imports and its
    argument parser builds.  (A tool that cannot do this cannot be documented.)"""
    if tool == "alleleflux":
        from alleleflux.cli import cli

        assert cli.commands  # the main command is a click group, checked above
        return
    assert "--help" in _tool_flags(tool)
