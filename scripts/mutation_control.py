#!/usr/bin/env python3
"""
Run each test the mutation run selects alone, on unmutated code, the way mutmut runs
it: in its own fork of a process whose collector is frozen.

A test that fails there fails in the mutants' forks too, whatever the mutant does, and
mutmut counts that as a kill. mutmut's clean-test check does not see it: it runs the
whole selection in one process before anything is frozen (52cd896: a pool test that
asserted nothing was frozen counted 40 mutants as killed). Running a test's file whole
does not see it either, because an earlier test there can unfreeze the collector.

Run it after `mutmut run`, which records which tests reach which function. It writes
mutants/control.json, which scripts/check_mutation.py reads and fails on.

Usage:
    PYTHONPATH=src python scripts/mutation_control.py [--max-children N]

Exit status: 0 when every test was run, whether or not it passed (check_mutation.py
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
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import IO

ROOT = Path(__file__).resolve().parent.parent
LOG_TAIL = 4000  # bytes of a failed test's output to print


def run_control(
    tests: Iterable[str], run_test: Callable[[str], int], workers: int
) -> dict[str, int]:
    """
    Run `run_test` on each test in a fork of this process, frozen, `workers` at a time.

    Returns the exit status of each test that did not pass (negative for a signal).
    """
    waiting = sorted(tests, reverse=True)
    running: dict[int, tuple[str, IO[bytes]]] = {}
    failed: dict[str, int] = {}
    # A temp root each, or the forks clean up each other's pytest directories and
    # tests fail on "unclosed scandir iterator"
    temp = tempfile.TemporaryDirectory()
    gc.freeze()  # as mutmut does before its first fork
    try:
        while waiting or running:
            while waiting and len(running) < workers:
                test, log = waiting.pop(), tempfile.TemporaryFile()  # noqa: SIM115, closed below
                root = tempfile.mkdtemp(dir=temp.name)
                sys.stdout.flush()
                sys.stderr.flush()
                pid = os.fork()
                if pid == 0:
                    os.environ["PYTEST_DEBUG_TEMPROOT"] = root
                    _run_in_child(test, run_test, log)
                running[pid] = (test, log)
            pid, status = os.wait()
            if pid not in running:  # a process a test module started in this one
                continue
            test, log = running.pop(pid)
            with log:
                code = os.waitstatus_to_exitcode(status)
                if code != 0:
                    failed[test] = code
                    log.seek(max(log.seek(0, os.SEEK_END) - LOG_TAIL, 0))
                    print(f"--- {test} (exit {code})\n{log.read().decode(errors='replace')}")
    finally:
        gc.unfreeze()
        temp.cleanup()
    return dict(sorted(failed.items()))


def _run_in_child(test: str, run_test: Callable[[str], int], log: IO[bytes]) -> None:
    """Exit this forked process with the test's status; never returns."""
    code = 1
    try:
        os.dup2(log.fileno(), 1)
        os.dup2(log.fileno(), 2)
        code = run_test(test)
    except BaseException:  # the log is all the parent sees of this process
        traceback.print_exc()
    finally:
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(code)


def modules_by_test(tests_by_function: dict[str, set[str]]) -> dict[str, list[str]]:
    """The mutated modules each test reaches, from mutmut's tests per function."""
    modules: dict[str, set[str]] = {}
    for function, tests in tests_by_function.items():
        for test in tests:
            modules.setdefault(test, set()).add(f"{function.split('.')[1]}.py")
    return {test: sorted(names) for test, names in modules.items()}


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--max-children",
        type=int,
        default=os.cpu_count() or 1,
        help="tests to run at once (default: %(default)s)",
    )
    args = parser.parse_args()

    # mutmut is installed only where mutation testing runs
    from mutmut.configuration import get_mutants_dir
    from mutmut.mutation.trampoline import set_mutant_under_test
    from mutmut.runners.harness import PytestRunner
    from mutmut.state import state
    from mutmut.stats import load_stats
    from mutmut.utils.file_utils import setup_source_paths

    os.chdir(ROOT)  # mutmut reads pyproject.toml and mutants/ from here
    out = get_mutants_dir().resolve() / "control.json"
    out.unlink(missing_ok=True)
    if not load_stats():
        print("no mutmut stats: run `mutmut run` first", file=sys.stderr)
        return 2
    modules = modules_by_test(state().tests_by_mangled_function_name)

    setup_source_paths()  # import the copy under mutants/, as the mutants' tests do
    set_mutant_under_test("")  # no mutant: every function runs its original body
    os.environ["PY_IGNORE_IMPORTMISMATCH"] = "1"
    runner = PytestRunner()
    # The forks inherit a process that has run the selection once, as mutmut's do
    if runner.run_tests(mutant_name=None, tests=[]) != 0:
        print("the clean test run failed", file=sys.stderr)
        return 2

    failed = run_control(
        modules,
        lambda test: runner.run_tests(mutant_name=None, tests=[test]),
        args.max_children,
    )
    failures = [
        {"test": test, "exit_code": code, "modules": modules[test]} for test, code in failed.items()
    ]
    out.write_text(json.dumps({"tests_run": len(modules), "failures": failures}, indent=2) + "\n")
    print(f"control: {len(modules)} tests run alone, {len(failures)} failed; wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
