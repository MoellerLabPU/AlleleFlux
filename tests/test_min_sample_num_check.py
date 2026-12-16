"""Unit tests for the parse-time check of ``quality_control.min_sample_num``.

``check_min_sample_num`` (in ``common.smk``) runs while the Snakefile is still
being read, so a run with a minimum of fewer than two samples stops before any
job is submitted.

Why two is the floor: every per-site test judges a difference against the spread
of the samples, and one sample has no spread.  With a minimum of 1 a test step
would run to its end and then stop on every site that had a single sample
("a p-value that is empty and that the data do not explain").  Refusing the
setting at the start says the same thing hours earlier.

The function is sliced out of the ``.smk`` source and exec'd on its own, as in
``test_data_type_checks.py``.
"""

from __future__ import annotations

from pathlib import Path

import pytest

COMMON_SMK = (
    Path(__file__).resolve().parents[1]
    / "alleleflux"
    / "smk_workflow"
    / "alleleflux_pipeline"
    / "shared"
    / "common.smk"
)
FUNC = "check_min_sample_num"


def _slice_function(lines, name):
    """Return the source of one top-level function of the ``.smk`` file."""
    start = next(i for i, ln in enumerate(lines) if ln.startswith(f"def {name}("))
    end = start + 1
    while end < len(lines):
        ln = lines[end]
        # The function ends at the next line that starts in column 0.
        if ln.strip() and not ln[0].isspace():
            break
        end += 1
    return "\n".join(lines[start:end])


def _load():
    """Exec the function on its own and hand it back."""
    lines = COMMON_SMK.read_text().splitlines()
    namespace = {}
    exec(compile(_slice_function(lines, FUNC), str(COMMON_SMK), "exec"), namespace)
    return namespace[FUNC]


def _config(value):
    """The smallest config the check reads."""
    return {"quality_control": {"min_sample_num": value}}


@pytest.mark.parametrize("value", [2, 3, 4, 8, 50])
def test_two_or_more_is_accepted_and_returned(value):
    assert _load()(_config(value)) == value


@pytest.mark.parametrize("value", [1, 0, -3])
def test_below_two_is_refused_and_the_message_names_the_setting(value):
    with pytest.raises(ValueError) as error:
        _load()(_config(value))
    message = str(error.value)
    assert "quality_control.min_sample_num" in message
    assert "at least 2" in message
    # The message shows what was written, so the user finds it in the file.
    assert repr(value) in message


@pytest.mark.parametrize("value", [2.5, 4.0, "4", None, True, [4]])
def test_anything_but_a_whole_number_is_refused(value):
    # True is refused although Python counts it as the number 1: a yes/no value
    # here is a typing mistake, not a sample count.
    with pytest.raises(ValueError) as error:
        _load()(_config(value))
    assert "quality_control.min_sample_num" in str(error.value)
    assert "whole number" in str(error.value)


def test_the_check_runs_when_the_workflow_is_read():
    """The function must be CALLED at module level, not only defined."""
    source = COMMON_SMK.read_text()
    called_at_module_level = [
        ln
        for ln in source.splitlines()
        if "check_min_sample_num(config)" in ln and not ln.startswith(("def ", " "))
    ]
    assert len(called_at_module_level) == 1, called_at_module_level
