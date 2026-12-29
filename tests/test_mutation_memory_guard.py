"""
scripts/mutation_memory_guard.py runs `mutmut run` and kills a mutant's fork whose
process tree holds more resident memory than the limit, with SIGUSR2.

A mutant that turns a loop endless can fill a runner's memory long before mutmut's time
limit, and the runner then dies with no results (bayesian.py _mass_by_ancestor).
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")

SCRIPT = Path(__file__).parent.parent / "scripts" / "mutation_memory_guard.py"
LIMIT_MB = 200
HOG = "import time; block = b'x' * (400 * 1024 * 1024); time.sleep(20)"

# Stands in for mutmut: forks one child per "mutant" and reports how each ended
PARENT = """
import os, subprocess, sys, time
def mutant(work):
    pid = os.fork()
    if pid == 0:
        work()
        os._exit(1)
    return os.waitstatus_to_exitcode(os.waitpid(pid, 0)[1])
def hog():
    block = b"x" * (400 * 1024 * 1024)
    time.sleep(20)
def hogging_subprocess():
    subprocess.run([sys.executable, "-c", sys.argv[1]])
print("small", mutant(lambda: None))
print("hog", mutant(hog))
print("grandchild", mutant(hogging_subprocess))
sys.exit(int(sys.argv[2]))
"""


def _guard(*command: str) -> subprocess.CompletedProcess[str]:
    argv = [sys.executable, str(SCRIPT), "--limit-mb", str(LIMIT_MB), "--", *command]
    return subprocess.run(argv, capture_output=True, text=True, check=False, timeout=60)


def test_a_fork_over_the_limit_is_killed_with_its_own_signal() -> None:
    done = _guard(sys.executable, "-c", PARENT, HOG, "7")

    killed = -signal.SIGUSR2
    lines = done.stdout.splitlines()
    assert [line for line in lines if line.startswith(("small", "hog", "grandchild"))] == [
        "small 1",
        f"hog {killed}",
        f"grandchild {killed}",
    ]
    assert done.stderr.count("over the 200 MB limit") == 2
    assert "largest resident size of one process" in done.stderr
    # the command's own exit status comes through
    assert done.returncode == 7


def test_the_command_itself_over_the_limit_is_stopped() -> None:
    done = _guard(sys.executable, "-c", HOG)

    assert done.returncode == 128 + signal.SIGKILL
    assert "over the 200 MB limit" in done.stderr
