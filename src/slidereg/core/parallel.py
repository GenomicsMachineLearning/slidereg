"""How many threads to use, and how to change it.

Parallelism is by threads: ITK/elastix threads its own heavy loops, and slidereg runs image tiles, windows and nuclei in
a thread pool.
"""
from __future__ import annotations

import os
import sys
from contextlib import contextmanager

# First one set (and a positive integer) wins: the scheduler allocation, else the cores this
# process may actually use.
_ENV_ORDER = ("SLURM_CPUS_PER_TASK", "PBS_CPUS", "PBS_NCPUS", "NCPUS", "PBS_NUM_PPN")


def usable_cpus() -> int:
    """Cores this process is allowed to run on (``os.sched_getaffinity``), which respects cgroup /
    cpuset limits; ``os.cpu_count()`` on platforms without it (it reports every core of the
    machine, e.g. 512 inside a 12-CPU allocation)."""
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        n = os.cpu_count() or 1
    return max(1, n)


def default_workers() -> int:
    """Threads to use: SLURM_CPUS_PER_TASK, else PBS_CPUS (also PBS_NCPUS, NCPUS, PBS_NUM_PPN),
    else the cores this process may use (``usable_cpus``)."""
    for name in _ENV_ORDER:
        v = os.environ.get(name, "").strip()
        if v.isdigit() and int(v) > 0:
            return int(v)
    return usable_cpus()


def set_workers(n: int | None = None) -> int:
    """Set the ITK/elastix thread count (and return the worker count for the thread pools).

    Safe to call at any time: before itk is imported it sets the environment variable, afterwards
    it also updates ITK's global default. ``None`` uses ``default_workers()``.
    """
    n = int(n) if n else default_workers()
    if n < 1:
        raise ValueError("workers must be >= 1")
    os.environ["ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS"] = str(n)
    if "itk" in sys.modules:
        sys.modules["itk"].MultiThreaderBase.SetGlobalDefaultNumberOfThreads(n)
    return n


@contextmanager
def main_script_hidden():
    """Processes started in here do not import the running script again, as Python's "spawn" does. A script without
    ``if __name__ == "__main__":`` would otherwise start its whole work once more in every process."""
    main = sys.modules["__main__"]
    hidden = {k: vars(main).pop(k) for k in ("__file__", "__spec__") if k in vars(main)}
    main.__spec__ = None
    try:
        yield
    finally:
        vars(main).update(hidden)


def resolve_workers(workers=None) -> int:
    """``workers`` if given, else ``default_workers()``."""
    return int(workers) if workers else default_workers()
