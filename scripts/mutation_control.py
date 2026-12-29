#!/usr/bin/env python3
"""
For each mutated function, run the tests mutmut runs against one of its mutants, on
unmutated code, the way mutmut runs them: all of them in one fork of a process whose
collector is frozen, fastest first.

A test that fails there fails in the mutants' forks too, whatever the mutant does, and
mutmut counts that as a kill. mutmut's clean-test check does not see it: it runs the
whole selection in one process before anything is frozen (52cd896: a pool test that
asserted nothing was frozen counted 40 mutants as killed). Running each test alone does
not see a test that fails only after an earlier one in its group.

Run it after `mutmut run`, which records which tests reach which function. It writes
mutants/control.json, which scripts/check_mutation.py reads and fails on. mutmut keeps
cached verdicts when only conftest.py or a test helper changes, so start from nothing:

Usage:
    rm -rf mutants && PYTHONPATH=src python scripts/mutation_memory_guard.py -- mutmut run &&
        PYTHONPATH=src python scripts/mutation_control.py [--max-children N]

Exit status: 0 when every group was run, whether or not it passed (check_mutation.py
judges that); 2 when the control could not run.
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import tempfile
import traceback
from collections.abc import Callable
from pathlib import Path
from typing import IO, Any

ROOT = Path(__file__).resolve().parent.parent
LOG_TAIL = 4000  # bytes of a failed test's output to print


class _Recorder:
    """A pytest plugin that leaves the running test, or the failed one, in a file."""

    def __init__(self, path: Path) -> None:
        self.path, self.failed = path, False

    def pytest_runtest_logstart(self, nodeid: str) -> None:
        if not self.failed:
            self.path.write_text(nodeid)

    def pytest_runtest_logreport(self, report: Any) -> None:
        if report.failed and not self.failed:
            self.failed = True
            self.path.write_text(report.nodeid)


def groups_by_function(
    tests_by_function: dict[str, set[str]], duration_by_test: dict[str, float]
) -> dict[str, list[str]]:
    """The tests mutmut runs for each function's mutants, in its order: fastest first."""
    return {
        function: sorted(tests, key=lambda test: (duration_by_test[test], test))
        for function, tests in sorted(tests_by_function.items())
        if tests
    }


def run_control(
    groups: dict[str, list[str]],
    run_group: Callable[[list[str], object], int],
    workers: int,
) -> dict[str, dict]:
    """
    Run each function's tests in a fork of this process, frozen, `workers` forks at a time.

    `run_group(tests, plugin)` runs them with the plugin and returns the exit status.
    Functions with the same tests share one run. Returns, for each function whose tests
    did not pass, {"test": the failing one (None before any ran), "exit_code": ...},
    the exit code negative for a signal.
    """
    functions: dict[tuple[str, ...], list[str]] = {}
    for function, tests in groups.items():
        functions.setdefault(tuple(tests), []).append(function)
    waiting = list(functions)[::-1]
    running: dict[int, tuple[tuple[str, ...], IO[bytes], Path]] = {}
    failed: dict[str, dict] = {}
    # A temp root each, or the forks clean up each other's pytest directories and
    # tests fail on "unclosed scandir iterator"
    temp = tempfile.TemporaryDirectory()
    gc.freeze()  # as mutmut does before its first fork
    try:
        while waiting or running:
            while waiting and len(running) < workers:
                tests, log = waiting.pop(), tempfile.TemporaryFile()  # noqa: SIM115, closed below
                root = Path(tempfile.mkdtemp(dir=temp.name))
                sys.stdout.flush()
                sys.stderr.flush()
                pid = os.fork()
                if pid == 0:
                    os.environ["PYTEST_DEBUG_TEMPROOT"] = str(root)
                    _run_in_child(list(tests), run_group, _Recorder(root / "test"), log)
                running[pid] = (tests, log, root / "test")
            pid, status = os.wait()
            if pid not in running:  # a process a test module started in this one
                continue
            tests, log, seen = running.pop(pid)
            with log:
                code = os.waitstatus_to_exitcode(status)
                if code != 0:
                    test = seen.read_text() if seen.exists() else None
                    failed.update(
                        (name, {"test": test, "exit_code": code}) for name in functions[tests]
                    )
                    log.seek(max(log.seek(0, os.SEEK_END) - LOG_TAIL, 0))
                    print(f"--- {functions[tests][0]} at {test} (exit {code})")
                    print(log.read().decode(errors="replace"))
    finally:
        gc.unfreeze()
        temp.cleanup()
    return dict(sorted(failed.items()))


def _run_in_child(
    tests: list[str],
    run_group: Callable[[list[str], object], int],
    recorder: _Recorder,
    log: IO[bytes],
) -> None:
    """Exit this forked process with the tests' status; never returns."""
    code = 1
    try:
        os.dup2(log.fileno(), 1)
        os.dup2(log.fileno(), 2)
        code = run_group(tests, recorder)
    except BaseException:  # the log is all the parent sees of this process
        traceback.print_exc()
    finally:
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(code)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--max-children",
        type=int,
        default=os.cpu_count() or 1,
        help="forks to run at once (default: %(default)s)",
    )
    args = parser.parse_args()

    # beside this file, on sys.path when it runs as a script
    from check_mutation import recorded_helpers

    # mutmut is installed only where mutation testing runs
    from mutmut.configuration import get_mutants_dir
    from mutmut.mutation.trampoline import set_mutant_under_test
    from mutmut.runners.harness import PytestRunner
    from mutmut.state import state
    from mutmut.stats import load_stats
    from mutmut.utils.file_utils import change_cwd, setup_source_paths

    os.chdir(ROOT)  # mutmut reads pyproject.toml and mutants/ from here
    out = get_mutants_dir().resolve() / "control.json"
    out.unlink(missing_ok=True)
    if not load_stats():
        print("no mutmut stats: run `mutmut run` first", file=sys.stderr)
        return 2
    helpers = recorded_helpers(out.parent, ROOT / "tests")
    groups = groups_by_function(state().tests_by_mangled_function_name, state().duration_by_test)

    setup_source_paths()  # import the copy under mutants/, as the mutants' tests do
    set_mutant_under_test("")  # no mutant: every function runs its original body
    os.environ["PY_IGNORE_IMPORTMISMATCH"] = "1"
    runner = PytestRunner()
    # The forks inherit a process that has run the selection once, as mutmut's do
    if runner.run_tests(mutant_name=None, tests=[]) != 0:
        print("the clean test run failed", file=sys.stderr)
        return 2

    def run_group(tests: list[str], plugin: object) -> int:
        with change_cwd(get_mutants_dir()):
            # run_tests takes no plugin; these are the arguments it builds
            args = runner._pytest_args_regular_run(tests)
            return runner.execute_pytest(args, plugins=[plugin])

    failed = run_control(groups, run_group, args.max_children)
    failures = [
        {"function": name, "tests_in_group": len(groups[name]), **failure}
        for name, failure in failed.items()
    ]
    result = {"functions_run": len(groups), "helpers": helpers, "failures": failures}
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(f"control: {len(groups)} functions run, {len(failures)} failed; wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
