"""A pool of worker processes that stops loudly when one of its workers dies.

Why this exists.  The per-MAG commands hand one job per MAG to a pool of
``--cpus`` worker processes.  On a cluster the kernel kills a process of a job
that runs past its memory limit.  ``multiprocessing.Pool`` does not notice
such a death: it starts a replacement worker, the killed worker's result never
arrives, and ``imap_unordered`` waits for it forever.  The job then sits idle
until its time limit and writes nothing.

``run_in_worker_pool`` uses the standard library's
``concurrent.futures.ProcessPoolExecutor`` instead, which raises
``BrokenProcessPool`` as soon as a worker terminates abruptly.  That error is
re-raised here with a message that names the likely cause.

Example::

    for mag_id, table in run_in_worker_pool(count_one_mag, jobs, cpus=8):
        ...   # results arrive as they finish, in no particular order

    # a worker is killed for memory -> RuntimeError("a worker process died ...")
    # a job raises ValueError       -> that same ValueError reaches the caller
"""

import concurrent.futures
import multiprocessing
from concurrent.futures.process import BrokenProcessPool


def run_in_worker_pool(func, jobs, cpus: int):
    """Run ``func(job)`` for every job in ``cpus`` worker processes; yield the results.

    Parameters
    ----------
    func : a module-level function of one argument (a worker receives it by name).
    jobs : iterable of the arguments, one per call.  Every job is handed to
        the pool before the first result is read, so ``jobs`` must be finite.
    cpus : number of worker processes, at least 1.

    Yields each result as soon as its job finishes; the order is the order of
    completion, NOT the order of ``jobs`` (the caller must not rely on it).

    Raises
    ------
    ValueError : ``cpus`` is below 1.
    RuntimeError : a worker process died without returning (killed from the
        outside, most often by the kernel for memory).  Nothing more is
        yielded: a run that lost a worker has lost that worker's result.
    Exception : any exception a job raises reaches the caller as it is.

    In every error case the workers that are still busy are stopped at once,
    so the caller's error is not held back until the other jobs have finished.

    Example: ``sorted(run_in_worker_pool(abs, [-2, 1, -3], cpus=2))`` ->
    ``[1, 2, 3]``.
    """
    if cpus < 1:
        raise ValueError(f"cpus must be at least 1, got {cpus}")

    # The processes this pool starts are the children that appear from here
    # on.  Remembering who was already there lets the clean-up below stop
    # exactly the pool's own workers and nobody else's.
    already_running = set(multiprocessing.active_children())
    pool = concurrent.futures.ProcessPoolExecutor(max_workers=cpus)
    finished_cleanly = False
    try:
        futures = [pool.submit(func, job) for job in jobs]
        for future in concurrent.futures.as_completed(futures):
            # .result() re-raises whatever the job raised, unchanged.
            yield future.result()
        finished_cleanly = True
    except BrokenProcessPool as err:
        raise RuntimeError(
            "a worker process died before returning its result (killed from "
            "outside; on a cluster this is most often the kernel stopping a "
            "process of a job that ran past its memory limit). The results are "
            "incomplete, so the run stops here: rerun with more memory or fewer "
            "workers (--cpus)."
        ) from err
    finally:
        if finished_cleanly:
            pool.shutdown(wait=True)
        else:
            # An error (or a caller that stopped reading early): drop the jobs
            # that have not started, then stop the workers that are mid-job.
            # Without the second step the interpreter would wait at exit for
            # every running job, which can be hours for a large MAG.
            pool.shutdown(wait=False, cancel_futures=True)
            for child in multiprocessing.active_children():
                if child not in already_running:
                    child.terminate()
