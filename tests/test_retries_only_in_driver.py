"""Retries are decided by the driver only, never inside a job.

Why this matters.  A cluster job gets its memory when it is submitted, so only
a NEW submission can give a failed job more memory.  Snakemake starts the copy
of itself that runs inside a job with ``--retries 0`` for that reason, but a
rule's own ``retries:`` directive overrides that setting.  With a retry count
inside the job, a rule that ran out of memory was started again in the same
job, at the same real limit, while its log printed the raised number.

So ``get_retries`` (``shared/common.smk``) gives the configured count to the
driver and 0 to every copy of Snakemake that runs inside a job.

Two kinds of test:

* unit tests on the helper, sliced out of ``common.smk`` and run with a
  stand-in ``workflow`` object (as in ``test_figure_targets.py``);
* one real Snakemake run of a three-line workflow through the cluster-generic
  executor, with a "submit" command that just runs the job script on this
  machine.  Its rule fails on attempt 1 and passes on attempt 2.  We count how
  often the driver submitted a job and how often the command ran:

      retries inside the job (the fault):  1 submission, command run twice in it
      retries in the driver (wanted):      2 submissions, command run once in each
"""

from __future__ import annotations

import os
import subprocess
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pytest

COMMON_SMK = (
    Path(__file__).resolve().parents[1]
    / "alleleflux"
    / "smk_workflow"
    / "alleleflux_pipeline"
    / "shared"
    / "common.smk"
)

# The helpers get_mem_mb needs, in the order they are defined in common.smk.
HELPERS = (
    "parse_mem",
    "get_resource",
    "_get_retries_for_rule",
    "_get_step_value",
    "get_retries",
    "get_mem_mb",
)


def _slice_function(lines, name):
    """Source of one top-level function of a .smk file (def line to next top-level line)."""
    start = next(i for i, ln in enumerate(lines) if ln.startswith(f"def {name}("))
    end = start + 1
    while end < len(lines):
        ln = lines[end]
        if ln.strip() and not ln[0].isspace():
            break
        end += 1
    return "\n".join(lines[start:end])


def _helpers(config, is_main_process):
    """The real helpers, with ``config`` and a stand-in ``workflow`` as their globals.

    ``is_main_process`` is what Snakemake's own ``workflow.is_main_process``
    answers: True in the driver, False in the copy that runs inside a job.
    """
    lines = COMMON_SMK.read_text().splitlines()
    src = "\n\n".join(_slice_function(lines, name) for name in HELPERS)
    namespace = {
        "config": config,
        "workflow": SimpleNamespace(is_main_process=is_main_process),
    }
    exec(compile(src, str(COMMON_SMK), "exec"), namespace)
    return namespace


# Example config: 2 retries for every rule, 4 for one rule, 0 for another;
# the gene rule starts at 180G and gains 170G per attempt.
CONFIG = {
    "resources": {"retries": 2, "mem_per_job": "8G"},
    "resources_override": {
        "profile": {"retries": 4},
        "qc": {"retries": 0},
        "gene_de_novo": {"mem_per_job": "180G", "mem_step": "170G"},
    },
}


class TestRetryCountByProcess:
    def test_driver_gets_the_configured_count(self):
        fns = _helpers(CONFIG, is_main_process=True)
        assert fns["get_retries"]("gene_de_novo") == 2  # the global count
        assert fns["get_retries"]("profile") == 4  # its own override
        assert fns["get_retries"]("qc") == 0  # switched off for this rule
        assert fns["get_retries"]() == 2  # no rule named

    def test_inside_a_job_the_count_is_zero(self):
        fns = _helpers(CONFIG, is_main_process=False)
        assert fns["get_retries"]("gene_de_novo") == 0
        assert fns["get_retries"]("profile") == 0
        assert fns["get_retries"]("qc") == 0
        assert fns["get_retries"]() == 0

    def test_default_is_two_in_the_driver_when_nothing_is_configured(self):
        assert _helpers({}, is_main_process=True)["get_retries"]("any_rule") == 2
        assert _helpers({}, is_main_process=False)["get_retries"]("any_rule") == 0


class TestMemoryStillFollowsTheAttempt:
    """The memory helper must not change: inside the job, attempt 2 still reads
    the raised number, the one the driver submitted the job with."""

    @pytest.mark.parametrize("is_main_process", [True, False])
    def test_memory_grows_with_the_attempt_in_both_processes(self, is_main_process):
        mem_mb = _helpers(CONFIG, is_main_process)["get_mem_mb"]("gene_de_novo")
        assert callable(mem_mb)
        # 180G = 184,320 MB; each further attempt adds 170G = 174,080 MB
        assert mem_mb(None, 1) == 184_320
        assert mem_mb(None, 2) == 184_320 + 174_080
        assert mem_mb(None, 3) == 184_320 + 2 * 174_080


# ---------------------------------------------------------------------------
# A real Snakemake run: who retries, the driver or the job?
# ---------------------------------------------------------------------------

# The workflow loads the two real helpers from common.smk into its own globals,
# where ``config`` and ``workflow`` are Snakemake's own objects.
SNAKEFILE = """
def _slice(lines, name):
    start = next(i for i, ln in enumerate(lines) if ln.startswith(f"def {name}("))
    end = start + 1
    while end < len(lines) and not (lines[end].strip() and not lines[end][0].isspace()):
        end += 1
    return "\\n".join(lines[start:end])

_lines = open(config["common_smk"]).read().splitlines()
exec("\\n\\n".join(_slice(_lines, n) for n in ("_get_retries_for_rule", "get_retries")), globals())

rule all:
    input: config["work"] + "/done.txt"

# Fails on attempt 1, passes on attempt 2.  Every run of the command leaves a
# line in runs.log: the attempt number and the id of the job script's shell.
rule flaky:
    output: config["work"] + "/done.txt"
    retries: get_retries("flaky")
    params: log=config["work"] + "/runs.log"
    # only a resource function is told the attempt number
    resources: attempt_seen=lambda wildcards, attempt: attempt
    shell:
        "echo attempt={resources.attempt_seen} job=$JOB_SHELL_PID >> {params.log}; "
        "test {resources.attempt_seen} -ge 2 && touch {output}"
"""

# "Submitting" = note the submission, then run the job script here in the
# background.  JOB_SHELL_PID tells the runs of one submission apart from the
# runs of another.  The printed number is the job id Snakemake keeps.
SUBMIT_SH = """\
#!/bin/bash
echo "$1" >> "{work}/submissions.log"
( export JOB_SHELL_PID=$BASHPID; bash "$1" > "{work}/job_$BASHPID.log" 2>&1 ) &
echo $!
"""


def test_a_failed_job_is_retried_by_the_driver_not_inside_the_job(tmp_path):
    work = tmp_path / "work"
    work.mkdir()
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(textwrap.dedent(SNAKEFILE))
    submit = tmp_path / "submit.sh"
    submit.write_text(SUBMIT_SH.format(work=work))

    command = [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(snakefile),
        "--directory",
        str(work),
        "--executor",
        "cluster-generic",
        "--cluster-generic-submit-cmd",
        f"bash {submit}",
        "--jobs",
        "1",
        "--latency-wait",
        "5",
        "--config",
        f"common_smk={COMMON_SMK}",
        f"work={work}",
    ]
    # the job script calls this same interpreter; keep its folder first on PATH
    env = dict(os.environ)
    env["PATH"] = f"{Path(sys.executable).parent}{os.pathsep}{env['PATH']}"
    done = subprocess.run(command, capture_output=True, text=True, env=env, timeout=600)
    assert done.returncode == 0, done.stdout + done.stderr
    assert (work / "done.txt").exists()

    submissions = (work / "submissions.log").read_text().splitlines()
    runs = [
        dict(part.split("=") for part in line.split())
        for line in (work / "runs.log").read_text().splitlines()
    ]

    # the command ran twice in all: attempt 1 failed, attempt 2 passed
    assert [run["attempt"] for run in runs] == ["1", "2"], runs
    # ... and the second run was a NEW submission by the driver,
    assert len(submissions) == 2, (submissions, runs)
    # ... not a second go inside the first job
    assert runs[0]["job"] != runs[1]["job"], runs
