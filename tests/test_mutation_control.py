"""
scripts/mutation_control.py runs, for each mutated function, the tests mutmut would run
against one of its mutants: together, fastest first, in a fork of a frozen process, on
unmutated code.

mutmut's clean-test check runs the whole selection in one process that was never frozen,
so it passed a test that failed in every mutant's fork, and each of those failures was
counted as a kill (52cd896). These tests drive run_control with pytest, in a subprocess
so that the freeze and the forks stay out of this one.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import read_git_object

pytestmark = pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "mutation_control.py"
# Before 8e4065d's `gc.unfreeze()` in the pool fixture
BAD_TESTS = "8e4065d^:tests/test_batch_pool.py"
BAD_TEST = "test_without_a_shared_classifier_each_worker_loads_its_own"

DRIVER = """
import gc, importlib.util, json, sys
import pytest
# Python 3.12 starts with objects already frozen, which would satisfy the replay even
# if run_control never froze
gc.unfreeze()
spec = importlib.util.spec_from_file_location("mutation_control", sys.argv[1])
control = importlib.util.module_from_spec(spec)
spec.loader.exec_module(control)
options = json.loads(sys.argv[2])
def run(tests, plugin):
    args = [*tests, "-x", "-q", "-p", "no:cacheprovider", *options]
    return int(pytest.main(args, plugins=[plugin]))
print("RESULT " + json.dumps(control.run_control(json.loads(sys.argv[3]), run, 2)))
"""


def _load():
    spec = importlib.util.spec_from_file_location("mutation_control", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _control(groups: dict[str, list[str]], cwd: Path, *options: str) -> dict[str, dict]:
    """The functions whose tests failed, with the failing test and the exit status."""
    argv = [sys.executable, "-c", DRIVER, str(SCRIPT), json.dumps(options), json.dumps(groups)]
    done = subprocess.run(argv, cwd=cwd, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout.rsplit("RESULT ", 1)[1])


def _toy(tmp_path: Path, name: str, body: str) -> tuple[str, str]:
    (tmp_path / name).write_text(body)
    (tmp_path / "pytest.ini").write_text("[pytest]\n")
    return ("-c", "pytest.ini")


def test_groups_are_in_mutmuts_order_fastest_first() -> None:
    got = _load().groups_by_function(
        {"m.x_f": {"t::slow", "t::fast", "t::middle"}},
        {"t::slow": 2.0, "t::fast": 0.1, "t::middle": 1.0},
    )

    assert got == {"m.x_f": ["t::fast", "t::middle", "t::slow"]}


def test_a_test_broken_by_an_earlier_one_in_its_group_fails(tmp_path: Path) -> None:
    options = _toy(
        tmp_path,
        "test_pair.py",
        "STATE = []\n\n"
        "def test_leaves():\n    STATE.append(1)\n\n"
        "def test_expects_clean():\n    assert not STATE\n",
    )
    leaves, expects = "test_pair.py::test_leaves", "test_pair.py::test_expects_clean"

    # Each passes alone, and so does the pair the other way round
    alone = {"m.x_a": [leaves], "m.x_b": [expects], "m.x_c": [expects, leaves]}
    assert _control(alone, tmp_path, *options) == {}

    failed = _control({"m.x_f": [leaves, expects], "m.x_g": [leaves, expects]}, tmp_path, *options)

    failure = {"test": expects, "exit_code": 1}
    assert failed == {"m.x_f": failure, "m.x_g": failure}


POOL = "yallhap.cli_batch.x__classify_in_pool"
SHARED_TEST = "test_shared_classifier_pool_forks_with_it_and_cleans_up"


def test_control_fails_the_historical_pool_test_naming_it(tmp_path: Path) -> None:
    options = _toy(tmp_path, "test_old_pool.py", read_git_object(BAD_TESTS).decode())
    bad, shared = (f"test_old_pool.py::{name}" for name in (BAD_TEST, SHARED_TEST))

    # The shared test unfreezes the collector, so after it the other one passes
    assert _control({POOL: [shared, bad]}, tmp_path, *options) == {}

    failed = _control({POOL: [bad, shared]}, tmp_path, *options)

    assert failed == {POOL: {"test": bad, "exit_code": 1}}


def test_control_passes_the_current_pool_tests() -> None:
    bad, shared = (f"tests/test_batch_pool.py::{name}" for name in (BAD_TEST, SHARED_TEST))

    assert _control({"m.x_a": [bad, shared], "m.x_b": [shared, bad]}, ROOT) == {}


def test_a_crash_and_an_uncollectable_group_are_failures(tmp_path: Path) -> None:
    options = _toy(
        tmp_path,
        "test_crash.py",
        "import os, signal\n\ndef test_crash():\n    os.kill(os.getpid(), signal.SIGKILL)\n",
    )
    groups = {"m.x_f": ["test_crash.py::test_crash"], "m.x_g": ["test_crash.py::test_gone"]}

    assert _control(groups, tmp_path, *options) == {
        "m.x_f": {"test": "test_crash.py::test_crash", "exit_code": -9},
        "m.x_g": {"test": None, "exit_code": 4},
    }


def test_each_fork_has_its_own_pytest_temp_root(tmp_path: Path) -> None:
    # Forks running at once under one root clean each other's numbered directories,
    # which failed random tests with "unclosed scandir iterator"
    log = str(tmp_path / "roots.txt")
    body = "def test_{name}(tmp_path):\n    open({log!r}, 'a').write(str(tmp_path.parents[2]) + '\\n')\n"
    options = _toy(
        tmp_path, "test_roots.py", body.format(name="a", log=log) + body.format(name="b", log=log)
    )
    groups = {"m.x_a": ["test_roots.py::test_a"], "m.x_b": ["test_roots.py::test_b"]}

    assert _control(groups, tmp_path, *options) == {}

    first, second = Path(log).read_text().split()
    assert first != second
    assert not Path(first).exists()
