"""A pool of worker processes that stops loudly when one of its workers dies.

Why this exists.  The commands hand their jobs (one per MAG, per sample or per
site) to a pool of ``--cpus`` worker processes.  A worker can be killed from
the outside: on a cluster the kernel kills a process of a job that runs past
its memory limit, and a login node's process monitor kills long busy
processes.  ``multiprocessing.Pool`` does not notice such a death: it starts
a replacement worker, the killed worker's result never arrives, and
``imap_unordered`` waits for it forever.  The command then sits idle until
its time limit and writes nothing.  (Seen 2026-12-10: a mixed-model run on
20,000 positions lost its three workers about 12 minutes in and froze.)

``WorkerPool`` is built on the standard library's
``concurrent.futures.ProcessPoolExecutor`` instead, which raises
``BrokenProcessPool`` as soon as a worker terminates abruptly.  That error is
re-raised here with a message that names the likely cause.

Two ways to use it::

    # 1. In place of multiprocessing.Pool (same words, same meaning):
    with WorkerPool(processes=8) as pool:
        for result in pool.imap_unordered(test_one_site, sites):
            ...   # results arrive as they finish, in no particular order

    # 2. As one call, when there is nothing else to do with the pool:
    for mag_id, table in run_in_worker_pool(count_one_mag, jobs, cpus=8):
        ...

    # a worker is killed          -> RuntimeError("a worker process died ...")
    # a job raises ValueError     -> that same ValueError reaches the caller

Only the part of ``multiprocessing.Pool`` that AlleleFlux uses is offered:
the context manager, ``imap_unordered`` (with ``chunksize``) and a start-up
function for each worker (``initializer`` / ``initargs``).
"""

import concurrent.futures
import itertools
import multiprocessing
import queue
import sys
from concurrent.futures.process import BrokenProcessPool

# How many batches of jobs the pool holds per worker at any moment (being
# worked on, or waiting in line).  Jobs are drawn from the caller's iterable
# only as fast as the workers finish them, so a step with a million sites
# never has a million jobs in memory.  Four per worker: enough that no worker
# ever waits for the parent to hand it the next batch, few enough that the
# jobs in line are a handful of small tables.
BATCHES_IN_FLIGHT_PER_WORKER = 4

_DEAD_WORKER_MESSAGE = (
    "a worker process died before returning its result (killed from "
    "outside; on a cluster this is most often the kernel stopping a "
    "process of a job that ran past its memory limit). The results are "
    "incomplete, so the run stops here: rerun with more memory or fewer "
    "workers (--cpus)."
)

_FAILED_START_MESSAGE = (
    "a worker process could not start: its start-up function failed (that "
    "function's own error is logged just above this one) or the worker was "
    "killed from outside while it started. No job was run."
)


def worker_start_context():
    """The way worker processes are started: the same on every Python version.

    Returns a ``multiprocessing`` context (the object whose ``Pool``,
    ``Process`` ... start processes one particular way).

    On Linux a worker is a COPY of the parent process (start method "fork").
    That was Python's default on Linux up to 3.13; from Python 3.14 the
    default is "forkserver", where a worker starts fresh and re-imports its
    modules.  The steps were written and validated with copies, and two things
    depend on it:

    * a worker keeps the parent's logging set-up, so the log lines written
      inside a worker are shown (with fresh workers they are lost);
    * what is handed to a worker's start-up function (the large lookup
      tables) is shared with the parent, not copied into every worker.

    So the start method is named here, once, and no longer follows Python's
    default.  Python's documentation gives exactly this as the way to keep
    "fork" (``mp_context=multiprocessing.get_context("fork")``).

    On every other system the platform's own default is kept (macOS and
    Windows start fresh workers, "spawn", on every Python version: "fork" is
    not safe on macOS and does not exist on Windows).

        platform    Python 3.12    Python 3.14, default    Python 3.14, this function
        Linux       fork           forkserver              fork
        macOS       spawn          spawn                   spawn

    Copying a process that has several threads can leave a lock stuck in the
    copy.  ``WorkerPool`` avoids that by starting its workers when it is
    created, before any helper thread exists (see ``WorkerPool.__init__``).
    """
    method = "fork" if sys.platform == "linux" else None  # None: platform default
    return multiprocessing.get_context(method)


def _do_nothing():
    """The warm-up job of ``WorkerPool.__init__``: returns at once.
    Module-level so a worker can find it by name."""
    return None


def _run_batch(func, batch):
    """Worker side: run ``func`` on every job of one batch and return the
    results in the same order.  Module-level so a worker can find it by name.

    Example: ``_run_batch(abs, [-2, 1])`` -> ``[2, 1]``.
    """
    return [func(job) for job in batch]


def _batches(jobs, size):
    """Cut an iterator of jobs into lists of up to ``size`` jobs, one list at
    a time (nothing is read from ``jobs`` before a list is asked for).

    Example: ``list(_batches(iter(range(5)), 2))`` -> ``[[0, 1], [2, 3], [4]]``.
    """
    while True:
        batch = list(itertools.islice(jobs, size))
        if not batch:
            return
        yield batch


class WorkerPool:
    """Worker processes that run jobs in parallel and never freeze on a dead worker.

    Parameters
    ----------
    processes : number of worker processes, at least 1.
    initializer, initargs : optional start-up function and its arguments; each
        worker calls ``initializer(*initargs)`` once, before its first job (the
        way to give every worker a large lookup table once instead of with
        every job).

    The workers are started when the pool is created (not at the first job),
    so create the pool BEFORE anything that runs a helper thread, such as a
    progress bar.  If a worker cannot get through its start-up function the
    pool is not created: ``RuntimeError("a worker process could not start
    ...")``.

    Use it as a context manager.  Leaving the ``with`` block normally, with
    every result read, waits for the workers to exit.  Leaving it any other
    way (an error, or results nobody read) stops the workers at once, as
    ``multiprocessing.Pool`` does.

    Attribute ``max_in_flight``: the most batches the pool holds at a time
    (``processes * BATCHES_IN_FLIGHT_PER_WORKER``).

    Example::

        with WorkerPool(processes=2) as pool:
            sorted(pool.imap_unordered(abs, [-2, 1, -3]))        # [1, 2, 3]

        with WorkerPool(processes=2, initializer=load_table, initargs=(path,)) as pool:
            for row in pool.imap_unordered(look_up, keys, chunksize=100):
                ...
    """

    def __init__(self, processes: int, initializer=None, initargs=()):
        if processes < 1:
            raise ValueError(f"processes must be at least 1, got {processes}")
        self.max_in_flight = processes * BATCHES_IN_FLIGHT_PER_WORKER
        # The processes this pool starts are the children that appear from
        # here on.  Remembering who was already there lets the clean-up stop
        # exactly the pool's own workers and nobody else's.
        self._already_running = set(multiprocessing.active_children())
        self._executor = concurrent.futures.ProcessPoolExecutor(
            max_workers=processes,
            initializer=initializer,
            initargs=initargs,
            # Named, so it does not follow Python's default (which changed in
            # Python 3.14): see worker_start_context.
            mp_context=worker_start_context(),
        )
        # Batches handed to the workers whose result has not been read yet.
        self._in_flight = 0
        # Start the workers NOW, while this process is as it was when the pool
        # was asked for.  Left alone, the executor starts them at the first
        # job, which in a step comes after the progress bar exists -- and a
        # progress bar runs a helper thread.  A worker is a copy (fork) of
        # this process, and copying a process that has several threads can
        # leave a lock stuck in the copy; Python 3.12 warns about every such
        # fork.  multiprocessing.Pool, which this class replaces, also
        # started its workers when it was created.
        #
        # How: hand over one job that does nothing.  On Python 3.12 with the
        # "fork" start method the executor starts ALL its workers at its
        # first job (read in concurrent/futures/process.py: the first submit
        # calls _launch_processes), before its own helper thread.  Waiting
        # for the job's result also shows that a worker got through its
        # start-up function; a start-up function that fails ends its worker,
        # which the executor reports as BrokenProcessPool.
        try:
            self._executor.submit(_do_nothing).result()
        except BrokenProcessPool as err:
            self._stop_now()
            raise RuntimeError(_FAILED_START_MESSAGE) from err

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        if exc_type is None and self._in_flight == 0:
            # Normal end, every result read: let the workers exit.
            self._executor.shutdown(wait=True)
        else:
            self._stop_now()
        return False  # an error from inside the block always reaches the caller

    def _stop_now(self):
        """Drop the jobs that have not started and stop the workers mid-job.

        Without the second step the interpreter would wait at exit for every
        running job, which can be hours for a large MAG.
        """
        self._executor.shutdown(wait=False, cancel_futures=True)
        for child in multiprocessing.active_children():
            if child not in self._already_running:
                child.terminate()

    def imap_unordered(self, func, jobs, chunksize: int = 1):
        """Run ``func(job)`` for every job; yield each result as it finishes.

        Parameters
        ----------
        func : a module-level function of one argument, or a
            ``functools.partial`` of one (a worker receives it by name).
        jobs : iterable of the arguments, one per call.  It is read a few
            batches at a time (at most ``max_in_flight`` batches are with the
            workers at any moment), so it may be a generator over millions of
            jobs.
        chunksize : jobs per batch, at least 1.  One batch travels to a
            worker and back as one message, which saves time when a job takes
            far less than a millisecond.  It does not change the results.

        Yields the results in order of completion, NOT in the order of
        ``jobs`` (within a batch the order is kept).  The first jobs are
        handed over when the first result is asked for (the workers themselves
        have been running since the pool was created).

        Raises
        ------
        ValueError : ``chunksize`` is below 1 (raised by this call itself).
        RuntimeError : a worker process died without returning.  Nothing more
            is yielded: a run that lost a worker has lost that worker's jobs.
        Exception : any exception a job raises reaches the caller as it is.

        Example: 5 jobs, ``chunksize=2`` -> batches [j1, j2], [j3, j4], [j5];
        if [j3, j4] finishes first its two results are yielded first.
        """
        if chunksize < 1:
            raise ValueError(f"chunksize must be at least 1, got {chunksize}")
        return self._results(func, _batches(iter(jobs), chunksize))

    def _hand_over(self, func, batch, finished):
        """Give one batch to the workers; its future lands in ``finished``
        the moment it is done -- with a result, with the job's own error, or
        with BrokenProcessPool when a worker died."""
        future = self._executor.submit(_run_batch, func, batch)
        self._in_flight += 1
        future.add_done_callback(finished.put)

    def _results(self, func, batches):
        """The generator behind ``imap_unordered`` (see there)."""
        # Every future of THIS call is put here when it is done, whatever way
        # it ended, so the loop below can never wait for a result that will
        # not come.
        finished = queue.SimpleQueue()
        waiting = 0  # this call's batches that are with the workers
        try:
            # Deal the pool its first hand of batches ...
            for batch in itertools.islice(batches, self.max_in_flight):
                self._hand_over(func, batch, finished)
                waiting += 1
            # ... then, for each batch that comes back, hand over the next one
            # BEFORE giving its results to the caller, so the workers stay busy
            # while the caller works on the results.
            while waiting:
                future = finished.get()
                waiting -= 1
                self._in_flight -= 1
                # .result() re-raises whatever the job raised, unchanged, or
                # BrokenProcessPool when a worker died.
                results = future.result()
                for batch in itertools.islice(batches, 1):
                    self._hand_over(func, batch, finished)
                    waiting += 1
                yield from results
        except BrokenProcessPool as err:
            raise RuntimeError(_DEAD_WORKER_MESSAGE) from err


def run_in_worker_pool(func, jobs, cpus: int):
    """Run ``func(job)`` for every job in ``cpus`` worker processes; yield the results.

    ``WorkerPool`` as one call, for a caller that has nothing else to do with
    the pool.

    Parameters
    ----------
    func : a module-level function of one argument (a worker receives it by name).
    jobs : iterable of the arguments, one per call.  It is read a few jobs at
        a time, as the workers finish them.
    cpus : number of worker processes, at least 1.

    The workers are started by this call itself, before it returns, so in
    ``for result in tqdm(run_in_worker_pool(...))`` they exist before the
    progress bar and its helper thread do (see ``WorkerPool.__init__``).

    Returns an iterator that yields each result as soon as its job finishes;
    the order is the order of completion, NOT the order of ``jobs`` (the
    caller must not rely on it).

    Raises
    ------
    ValueError : ``cpus`` is below 1 (raised by this call itself).
    RuntimeError : a worker process died without returning (killed from the
        outside, most often by the kernel for memory).  Nothing more is
        yielded: a run that lost a worker has lost that worker's result.
    Exception : any exception a job raises reaches the caller as it is.

    In every error case, and when the caller stops reading early, the workers
    that are still busy are stopped at once, so the caller's error is not
    held back until the other jobs have finished.

    Example: ``sorted(run_in_worker_pool(abs, [-2, 1, -3], cpus=2))`` ->
    ``[1, 2, 3]``.
    """
    if cpus < 1:
        raise ValueError(f"cpus must be at least 1, got {cpus}")
    # Not a generator on purpose: a generator's body runs only when its first
    # result is asked for, which would start the workers after the caller's
    # progress bar.  The pool is created here; the generator below only reads
    # from it and closes it.
    return _results_then_close(WorkerPool(processes=cpus), func, jobs)


def _results_then_close(pool, func, jobs):
    """Generator half of ``run_in_worker_pool``: yield every result of
    ``pool.imap_unordered(func, jobs)``, then close the pool.

    The ``with`` block closes the pool whichever way the reading ends: all
    results read (the workers exit), an error, or a caller that stops reading
    early (the busy workers are stopped at once).
    """
    with pool:
        yield from pool.imap_unordered(func, jobs)
