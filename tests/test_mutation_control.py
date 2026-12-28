"""
scripts/mutation_control.py runs each test the mutation run selects alone, on unmutated
code, in its own fork of a frozen process.

mutmut's clean-test check runs the whole selection in one process that was never frozen,
so it passed a test that failed in every mutant's fork, and each of those failures was
counted as a kill (52cd896). These tests drive run_control with pytest, in a subprocess
so that the freeze and the forks stay out of this one.
"""

from __future__ import annotations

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
import importlib.util, json, sys
import pytest
spec = importlib.util.spec_from_file_location("mutation_control", sys.argv[1])
control = importlib.util.module_from_spec(spec)
spec.loader.exec_module(control)
options = json.loads(sys.argv[2])
run = lambda test: int(pytest.main([test, "-q", "-x", "-p", "no:cacheprovider", *options]))
print("RESULT " + json.dumps(control.run_control(json.loads(sys.argv[3]), run, 2)))
"""


def _control(tests: list[str], cwd: Path, *options: str) -> dict[str, int]:
    """The tests that failed, and their exit codes."""
    argv = [sys.executable, "-c", DRIVER, str(SCRIPT), json.dumps(options), json.dumps(tests)]
    done = subprocess.run(argv, cwd=cwd, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout.rsplit("RESULT ", 1)[1])


def _test_ids(path: str, cwd: Path, *options: str) -> list[str]:
    argv = [sys.executable, "-m", "pytest", path, "--collect-only", "-q", "-p", "no:cacheprovider"]
    done = subprocess.run([*argv, *options], cwd=cwd, capture_output=True, text=True, check=True)
    return [line for line in done.stdout.splitlines() if "::" in line]


def test_control_fails_the_historical_pool_test_that_passes_with_its_file(tmp_path: Path) -> None:
    (tmp_path / "test_old_pool.py").write_bytes(read_git_object(BAD_TESTS))
    (tmp_path / "pytest.ini").write_text("[pytest]\n")
    options = ("-c", "pytest.ini")

    # The whole file in one frozen fork passes: an earlier test unfreezes the collector
    assert _control(["test_old_pool.py"], tmp_path, *options) == {}
    failed = _control(_test_ids("test_old_pool.py", tmp_path, *options), tmp_path, *options)
    assert failed == {f"test_old_pool.py::{BAD_TEST}": 1}


def test_control_passes_the_current_pool_tests() -> None:
    tests = _test_ids("tests/test_batch_pool.py", ROOT)

    assert f"tests/test_batch_pool.py::{BAD_TEST}" in tests
    assert _control(tests, ROOT) == {}


def test_a_crash_and_an_uncollectable_test_are_failures(tmp_path: Path) -> None:
    (tmp_path / "test_crash.py").write_text(
        "import os, signal\n\ndef test_crash():\n    os.kill(os.getpid(), signal.SIGKILL)\n"
    )
    (tmp_path / "pytest.ini").write_text("[pytest]\n")

    failed = _control(
        ["test_crash.py::test_crash", "test_crash.py::test_gone"], tmp_path, "-c", "pytest.ini"
    )

    assert failed == {"test_crash.py::test_crash": -9, "test_crash.py::test_gone": 4}


def test_modules_whose_kills_a_test_counts_towards() -> None:
    import importlib.util

    spec = importlib.util.spec_from_file_location("mutation_control", SCRIPT)
    assert spec is not None and spec.loader is not None
    control = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(control)

    got = control.modules_by_test(
        {
            "yallhap.cli_batch.x__classify_in_pool": {"tests/a.py::t", "tests/a.py::u"},
            "yallhap.call.x_f": {"tests/a.py::t"},
        }
    )

    assert got == {"tests/a.py::t": ["call.py", "cli_batch.py"], "tests/a.py::u": ["cli_batch.py"]}


def test_each_fork_has_its_own_pytest_temp_root(tmp_path: Path) -> None:
    # Forks running at once under one root clean each other's numbered directories,
    # which failed random tests with "unclosed scandir iterator"
    body = "def test_{name}(tmp_path):\n    open({log!r}, 'a').write(str(tmp_path.parents[2]) + '\\n')\n"
    log = str(tmp_path / "roots.txt")
    (tmp_path / "test_roots.py").write_text(
        body.format(name="a", log=log) + body.format(name="b", log=log)
    )
    (tmp_path / "pytest.ini").write_text("[pytest]\n")
    tests = ["test_roots.py::test_a", "test_roots.py::test_b"]

    assert _control(tests, tmp_path, "-c", "pytest.ini") == {}

    first, second = Path(log).read_text().split()
    assert first != second
    assert not Path(first).exists()
