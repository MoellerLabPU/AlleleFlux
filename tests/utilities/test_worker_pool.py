"""Tests for the worker pool the de novo commands hand their per-MAG jobs to.

The one behaviour that matters most: a worker process that is killed from the
outside (the kernel does this when a job runs past its memory limit) must stop
the whole command with an error.  ``multiprocessing.Pool`` does not notice such
a death and waits forever for the lost result.
"""

import multiprocessing
import os
import signal
import time

import pytest

from alleleflux.scripts.utilities.worker_pool import run_in_worker_pool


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
