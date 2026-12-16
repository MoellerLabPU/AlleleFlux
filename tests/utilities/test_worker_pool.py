"""Tests for the worker pool the de novo commands hand their per-MAG jobs to.

The one behaviour that matters most: a worker process that is killed from the
outside (the kernel does this when a job runs past its memory limit) must stop
the whole command with an error.  ``multiprocessing.Pool`` does not notice such
a death and waits forever for the lost result.
"""

import functools
import multiprocessing
import os
import re
import signal
import sys
import threading
import time
import warnings
from pathlib import Path

import pytest

from alleleflux.scripts.utilities import worker_pool as worker_pool_module
from alleleflux.scripts.utilities.worker_pool import WorkerPool, run_in_worker_pool


# The job functions live at module level: a worker process receives them by name.
def _square(number):
    return number * number


def _die_on_three(number):
    """Job 3 kills its own worker process the way the kernel kills one for memory."""
    if number == 3:
        os.kill(os.getpid(), signal.SIGKILL)
    return number


def _refuse_three(number):
    if number == 3:
        raise ValueError(f"job {number} is not allowed")
    return number


def _sleep_or_refuse(word):
    """ "fail" raises at once; anything else is a job that takes 30 seconds."""
    if word == "fail":
        raise ValueError(f"job {word} is not allowed")
    time.sleep(30)
    return word


def test_every_job_comes_back_whatever_the_order():
    got = sorted(run_in_worker_pool(_square, [1, 2, 3, 4, 5], cpus=2))
    assert got == [1, 4, 9, 16, 25]


def test_no_jobs_gives_no_results():
    assert list(run_in_worker_pool(_square, [], cpus=2)) == []


def test_a_killed_worker_stops_the_run_with_an_error():
    """Five jobs, the worker running job 3 is killed: the caller gets an error
    that says a worker died, instead of waiting forever for job 3's result."""
    with pytest.raises(RuntimeError, match="worker process died"):
        list(run_in_worker_pool(_die_on_three, [1, 2, 3, 4, 5], cpus=2))


def test_an_error_inside_a_job_reaches_the_caller_unchanged():
    """A job's own exception is not swallowed and not renamed."""
    with pytest.raises(ValueError, match="job 3 is not allowed"):
        list(run_in_worker_pool(_refuse_three, [1, 2, 3, 4, 5], cpus=2))


def test_an_error_in_one_job_does_not_wait_for_the_other_jobs():
    """Two jobs sleep for 30 s, the third fails at once.  The error must reach
    the caller within a few seconds, and the two sleeping workers must be
    stopped instead of being left to finish in the background."""
    before = set(multiprocessing.active_children())
    started = time.monotonic()
    with pytest.raises(ValueError, match="job fail is not allowed"):
        list(run_in_worker_pool(_sleep_or_refuse, ["sleep", "sleep", "fail"], cpus=3))
    assert time.monotonic() - started < 10
    # give the stopped workers a moment to exit, then count the pool's survivors
    deadline = time.monotonic() + 10
    left = [c for c in multiprocessing.active_children() if c not in before]
    while left and time.monotonic() < deadline:
        time.sleep(0.1)
        left = [c for c in multiprocessing.active_children() if c not in before]
    assert left == []


def test_fewer_than_one_worker_is_refused():
    with pytest.raises(ValueError, match="cpus"):
        list(run_in_worker_pool(_square, [1], cpus=0))


# ---------------------------------------------------------------------------
# WorkerPool: the same safety for every step (added 2026-12-10)
# ---------------------------------------------------------------------------
# Seen on 2026-12-10: a mixed-model run on 20,000 positions lost its three
# workers about 12 minutes in.  multiprocessing.Pool replaced them silently
# and the run then waited for ever for the sites those workers had been
# holding.  WorkerPool offers the part of Pool's interface the steps use
# (context manager, imap_unordered with batches, a start-up function) and
# stops with an error instead.


def _remember(word):
    """Start-up function of a worker: keep ``word`` where its jobs can read it."""
    global _REMEMBERED
    _REMEMBERED = word


def _recall(_job):
    return _REMEMBERED


def _quick_or_sleep(word):
    """ "quick" returns at once; anything else is a job that takes 30 seconds."""
    if word != "quick":
        time.sleep(30)
    return word


def _pool_survivors(before):
    """Worker processes started since ``before`` that are still alive, after
    giving stopped workers up to 10 seconds to exit."""
    deadline = time.monotonic() + 10
    left = [c for c in multiprocessing.active_children() if c not in before]
    while left and time.monotonic() < deadline:
        time.sleep(0.1)
        left = [c for c in multiprocessing.active_children() if c not in before]
    return left


def test_pool_gives_every_result_also_in_batches():
    with WorkerPool(processes=2) as pool:
        got = sorted(pool.imap_unordered(_square, range(1, 11), chunksize=3))
    assert got == [n * n for n in range(1, 11)]


def test_pool_draws_jobs_a_few_at_a_time():
    """1,000 jobs from a generator: when the first result arrives only a handful
    may have been drawn.  (A per-site step has up to a million jobs, each a small
    table; drawing them all up front would hold them all in memory at once.)"""
    drawn = []

    def jobs():
        for number in range(1000):
            drawn.append(number)
            yield number

    with WorkerPool(processes=2) as pool:
        results = pool.imap_unordered(_square, jobs())
        first = next(results)
        drawn_when_first_result_came = len(drawn)
        rest = list(results)
    # the pool's full hand of jobs, plus the one drawn to replace the finished job
    assert drawn_when_first_result_came <= pool.max_in_flight + 1
    assert pool.max_in_flight < 20
    assert sorted([first] + rest) == [n * n for n in range(1000)]


def test_run_in_worker_pool_draws_jobs_a_few_at_a_time():
    drawn = []

    def jobs():
        for number in range(1000):
            drawn.append(number)
            yield number

    results = run_in_worker_pool(_square, jobs(), cpus=2)
    next(results)
    assert len(drawn) < 20
    assert len(list(results)) == 999


def test_a_killed_worker_stops_a_batched_run_with_an_error():
    """20 jobs in batches of 4; the worker running job 3 is killed."""
    with pytest.raises(RuntimeError, match="worker process died"):
        with WorkerPool(processes=2) as pool:
            list(pool.imap_unordered(_die_on_three, range(1, 21), chunksize=4))


def test_each_worker_runs_the_start_up_function():
    with WorkerPool(processes=2, initializer=_remember, initargs=("hello",)) as pool:
        got = set(pool.imap_unordered(_recall, range(6)))
    assert got == {"hello"}


@pytest.mark.skipif(
    sys.platform != "linux", reason="workers are copies of the parent on Linux only"
)
def test_on_linux_a_worker_is_a_copy_of_the_parent_on_every_python():
    """A worker sees what the parent held in memory when the pool was created.

    Up to Python 3.13 that was Linux's default (start method "fork").  From
    Python 3.14 the default is "forkserver": a worker starts fresh, re-imports
    its modules and sees nothing the parent set afterwards.  The steps were
    written and validated with copies (the workers keep the parent's logging
    set-up, and tables handed to the start-up function are shared, not
    copied), so the pool asks for copies by name.

        parent sets _REMEMBERED = "set in the parent", no start-up function
        worker is a copy    -> every job answers "set in the parent"   (wanted)
        worker starts fresh -> NameError: _REMEMBERED is not defined   (3.14 default)
    """
    global _REMEMBERED
    _REMEMBERED = "set in the parent"
    try:
        with WorkerPool(processes=2) as pool:
            got = set(pool.imap_unordered(_recall, range(4)))
    finally:
        del _REMEMBERED  # leave the module as the other tests expect it
    assert got == {"set in the parent"}


def test_one_pool_serves_several_rounds():
    """profile_mags keeps one pool for all genomes and calls it once per genome."""
    with WorkerPool(processes=2) as pool:
        first = sorted(pool.imap_unordered(_square, [1, 2, 3]))
        second = sorted(pool.imap_unordered(_square, [4, 5]))
    assert (first, second) == ([1, 4, 9], [16, 25])


def test_leaving_the_pool_early_stops_the_busy_workers():
    """Like multiprocessing.Pool: leaving the ``with`` block ends the workers,
    it does not wait for jobs nobody will read (two 30-second jobs here)."""
    before = set(multiprocessing.active_children())
    started = time.monotonic()
    with WorkerPool(processes=2) as pool:
        results = pool.imap_unordered(_quick_or_sleep, ["quick", "sleep", "sleep"])
        assert next(results) == "quick"
    assert time.monotonic() - started < 10
    assert _pool_survivors(before) == []


def test_pool_refuses_a_batch_size_below_one():
    with WorkerPool(processes=1) as pool:
        with pytest.raises(ValueError, match="chunksize"):
            pool.imap_unordered(_square, [1], chunksize=0)


# ---------------------------------------------------------------------------
# The workers start when the pool is created, not at the first job
# ---------------------------------------------------------------------------
# A step creates its pool first and its progress bar second, and a progress
# bar runs a helper thread (measured: 1 thread before a tqdm bar, 2 after).
# Copying a process that has several threads (fork) can leave a lock stuck in
# the copy, and Python 3.12 warns about every such fork.  multiprocessing.Pool
# started its workers when it was created, so before the bar; WorkerPool must
# do the same.


def _fork_warnings_while(work):
    """Run ``work()`` while a second thread is alive in this process (standing
    in for a progress bar's helper thread) and return ``(result, messages)``:
    what ``work`` returned and the text of every warning about a fork that
    was raised meanwhile.

    On Python 3.12 and later a worker started by fork during ``work`` gives one
    message; a pool whose workers were started earlier gives none.  (Older
    Pythons never warn, so there the list is always empty.)
    """
    stop = threading.Event()
    helper = threading.Thread(target=stop.wait)
    helper.start()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = work()
    finally:
        stop.set()
        helper.join()
    return result, [str(w.message) for w in caught if "fork()" in str(w.message)]


def test_the_pool_starts_its_workers_when_it_is_created():
    with WorkerPool(processes=2) as pool:
        got, fork_warnings = _fork_warnings_while(
            lambda: sorted(pool.imap_unordered(_square, range(1, 6)))
        )
    assert got == [1, 4, 9, 16, 25]
    assert fork_warnings == []


def test_run_in_worker_pool_starts_its_workers_when_it_is_called():
    results = run_in_worker_pool(_square, range(1, 6), cpus=2)
    got, fork_warnings = _fork_warnings_while(lambda: sorted(results))
    assert got == [1, 4, 9, 16, 25]
    assert fork_warnings == []


def test_run_in_worker_pool_refuses_no_workers_at_the_call_itself():
    """The answer to a wrong ``cpus`` must not wait for the first result."""
    with pytest.raises(ValueError, match="cpus"):
        run_in_worker_pool(_square, [1], cpus=0)


def _refuse_to_start():
    """A start-up function that fails, e.g. its lookup table is missing."""
    raise FileNotFoundError("lookup table not found")


def test_a_start_up_function_that_fails_stops_the_pool_when_it_is_created():
    before = set(multiprocessing.active_children())
    with pytest.raises(RuntimeError, match="could not start"):
        WorkerPool(processes=2, initializer=_refuse_to_start)
    assert _pool_survivors(before) == []


# ---------------------------------------------------------------------------
# The steps: a killed worker must stop them, not freeze them
# ---------------------------------------------------------------------------


def _report_outcome(sender, target, args):
    """Child process: run ``target(*args)`` and report how it ended."""
    os.setsid()  # own process group, so the caller can stop this child AND its workers
    try:
        target(*args)
        sender.send(("finished",))
    except BaseException as error:  # the test wants to see ANY ending
        sender.send(("error", type(error).__name__, str(error)))


def _outcome_within(seconds, target, *args):
    """Run ``target(*args)`` in a child process and say how it ended.

    Returns ("finished",), ("error", class name, message) or, when nothing came
    back within ``seconds``, ("froze",).  The child and every process it started
    are stopped before returning, so a frozen step cannot outlive the test.
    """
    context = multiprocessing.get_context("fork")
    receiver, sender = context.Pipe(duplex=False)
    child = context.Process(target=_report_outcome, args=(sender, target, args))
    child.start()
    sender.close()
    try:
        return receiver.recv() if receiver.poll(seconds) else ("froze",)
    finally:
        if child.is_alive():
            # The child leads its own process group (os.setsid above): this stops
            # the child and its workers, and nothing else.
            os.killpg(child.pid, signal.SIGKILL)
        child.join()


def _result_or_death(args, shape):
    """Stands in for a step's per-site function: the worker handling position 3
    is killed (as the kernel or a node's process reaper would); every other site
    returns a well-formed result for the step named by ``shape``."""
    name, _rows = args
    if name[2] == 3:
        os.kill(os.getpid(), signal.SIGKILL)
    p_values = {"A_frequency_p_value_tTest": 0.5}
    statuses = {"status_tTest": "ok"}
    if shape == "paired":
        return (name, p_values, statuses, 4, "")
    if shape == "unpaired":
        return (name, p_values, statuses, 4, 4, "")
    return (name, p_values, statuses, {"num_samples_g": 4}, "")  # one-group step


_SIX_SITES = [(("contig1", "gene1", position), None) for position in range(1, 7)]


def _paired_step(out_dir):
    from alleleflux.scripts.statistics.two_sample_paired import perform_paired_tests

    func = functools.partial(_result_or_death, shape="paired")
    perform_paired_tests(func, _SIX_SITES, 2, 6, out_dir, "MAG_1")


def _unpaired_step(out_dir):
    from alleleflux.scripts.statistics.two_sample_unpaired import (
        perform_unpaired_tests,
    )

    func = functools.partial(_result_or_death, shape="unpaired")
    perform_unpaired_tests(func, _SIX_SITES, "g1", "g2", 2, 6, out_dir, "MAG_1")


def _one_group_step(out_dir):
    from alleleflux.scripts.statistics.single_sample import perform_one_sample_tests

    func = functools.partial(_result_or_death, shape="one_group")
    perform_one_sample_tests(func, _SIX_SITES, "g", 2, 6, out_dir, "MAG_1")


@pytest.mark.parametrize(
    "step", [_paired_step, _unpaired_step, _one_group_step], ids=lambda f: f.__name__
)
def test_a_killed_worker_stops_the_step_instead_of_freezing_it(step, tmp_path):
    """Six sites, two workers, the worker on site 3 is killed.  The step must end
    with the "worker process died" error within 30 seconds and write nothing."""
    outcome = _outcome_within(30, step, str(tmp_path))
    assert outcome[0] == "error", outcome
    assert outcome[1] == "RuntimeError" and "worker process died" in outcome[2], outcome
    assert list(tmp_path.iterdir()) == []


# Scripts that still start a multiprocessing.Pool, and why they are allowed to.
# None: the last one, the dN/dS script, was switched to WorkerPool on
# 2026-12-15.  A script added here needs a reason written next to it.
_STILL_ON_THE_OLD_POOL = []


def test_no_other_script_starts_the_pool_that_freezes():
    """Every script that starts worker processes must do it through WorkerPool
    (or run_in_worker_pool).  A new ``multiprocessing.Pool(...)`` anywhere in the
    package fails this test."""
    scripts = Path(worker_pool_module.__file__).resolve().parents[1]
    starts_a_pool = re.compile(r"(?<![A-Za-z_])Pool\(")
    offenders = sorted(
        str(path.relative_to(scripts))
        for path in scripts.rglob("*.py")
        if path.name != "worker_pool.py" and starts_a_pool.search(path.read_text())
    )
    assert offenders == _STILL_ON_THE_OLD_POOL
