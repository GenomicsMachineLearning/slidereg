import subprocess
import sys

import pytest

from slidereg import default_workers
from slidereg.cli import build_parser
from slidereg.core.parallel import resolve_workers, set_workers

VARS = ("SLURM_CPUS_PER_TASK", "PBS_CPUS", "PBS_NCPUS", "NCPUS", "PBS_NUM_PPN")


@pytest.fixture
def clean_env(monkeypatch):
    for v in VARS:
        monkeypatch.delenv(v, raising=False)
    return monkeypatch


def test_fallback_is_the_affinity_not_the_machine(clean_env):
    import os

    clean_env.setattr(os, "sched_getaffinity", lambda pid: set(range(12)), raising=False)
    clean_env.setattr(os, "cpu_count", lambda: 512)
    assert default_workers() == 12


def test_fallback_without_affinity_uses_cpu_count(clean_env):
    import os

    clean_env.delattr(os, "sched_getaffinity", raising=False)
    clean_env.setattr(os, "cpu_count", lambda: 8)
    assert default_workers() == 8


def test_default_workers_priority(clean_env):
    import os

    assert default_workers() == len(os.sched_getaffinity(0))
    clean_env.setenv("PBS_CPUS", "6")
    assert default_workers() == 6
    clean_env.setenv("SLURM_CPUS_PER_TASK", "3")        # SLURM wins over PBS
    assert default_workers() == 3
    clean_env.setenv("SLURM_CPUS_PER_TASK", "abc")      # junk is ignored
    assert default_workers() == 6
    clean_env.setenv("PBS_CPUS", "0")                   # non-positive is ignored
    assert default_workers() == len(os.sched_getaffinity(0))


def test_pbs_alternatives(clean_env):
    clean_env.setenv("PBS_NCPUS", "5")
    assert default_workers() == 5


def test_resolve_and_set_workers(clean_env):
    import os

    assert resolve_workers(4) == 4
    assert set_workers(2) == 2
    assert os.environ["ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS"] == "2"
    import pytest as _p
    with _p.raises(ValueError):
        set_workers(-1)


def test_cli_accepts_workers_after_the_subcommand():
    p = build_parser()
    a = p.parse_args(["register-nuclei", "--fixed", "a", "--moving", "b", "--out", "o", "--workers", "7"])
    assert a.workers == 7
    assert p.parse_args(["export-final", "--xenium", "a", "--target", "b", "--stage2", "s", "--out", "o"]).workers is None
    assert p.parse_args(["unpack", "x.zarr.tar.gz", "--workers", "2"]).workers == 2


def test_a_script_needs_no_main_guard(tmp_path):
    """Python's "spawn" imports the running script again in every new process, which would start its work once more there."""
    (tmp_path / "script.py").write_text("""
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from slidereg.core.parallel import main_script_hidden, usable_cpus
print("the script runs")
with ProcessPoolExecutor(2, mp_context=mp.get_context("spawn")) as pool:
    with main_script_hidden():
        jobs = [pool.submit(usable_cpus) for _ in range(2)]
    print("workers answer", all(j.result() >= 1 for j in jobs), __file__.endswith("script.py"))
""")
    out = subprocess.run([sys.executable, tmp_path / "script.py"], capture_output=True, text=True, timeout=100)
    assert out.stdout.split("\n")[:-1] == ["the script runs", "workers answer True True"], out.stderr
