#!/usr/bin/env python3
"""
Compare a mutmut run with the committed baseline (K4), and fail on a regression.

mutmut writes one `<module>.py.meta` file per mutated module under
mutants/src/yallhap/. This script reads those, counts killed and total mutants
per module, and checks them against .github/mutation-baseline.json:

  1. A module's kill rate (killed / total) must not fall below its baseline.
  2. No function may have more surviving mutants than the baseline records for
     it. A mutant's number shifts when code above it changes, so survivors are
     counted per function, not matched by name. A function in a module changed
     since the baseline, or a new function, therefore fails on any survivor the
     baseline doesn't list.
  3. Every baseline module must be in the run, and every mutant must have been
     checked.

Before any of that, the run's control must have passed: scripts/mutation_control.py
runs each function's tests together on unmutated code, as mutmut runs them against a
mutant, and writes mutants/control.json. A test that fails there counts mutants as
killed that no test detects, which only raises the kill counts, so the checks above
cannot see it. A failed, missing or out-of-date control fails the run and refuses
--update. So does a change to conftest.py, or to any other file under tests/ that is
not a test_*.py module, since the first control over this mutants/ directory: mutmut
keeps its cached verdicts then. A baseline is refreshed from an empty one:

    rm -rf mutants && PYTHONPATH=src python scripts/mutation_memory_guard.py -- mutmut run &&
        PYTHONPATH=src python scripts/mutation_control.py &&
        python scripts/check_mutation.py --update

A baseline entry with "provisional": true (a module whose first full run hasn't
happened yet) only gets check 3; the run prints its numbers so --update can
record them.

Exit statuses (mutmut.stats.status_by_exit_code): 1, 3 (pytest failed), 37 (type
check), the timeouts 24, -24, 36, 152, 255 and scripts/mutation_memory_guard.py's SIGUSR2
count as killed (the last are listed by name); 0, 5 and 33 (no
test reaches the mutant) count as survivors. Any other code (35 "suspicious",
-9 and -11 segfaults, 34 skipped, 2 interrupted, codes mutmut doesn't know) says
nothing about the tests, so the mutant is left out of both killed and total and
its key is printed. More than EXCLUDED_CAP of a module's mutants being left out
fails the run: the kill rate would no longer mean much.

Usage:
    python scripts/check_mutation.py             # compare; exit 1 on a regression
    python scripts/check_mutation.py --update    # rewrite the baseline from this run
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).parent.parent
BASELINE = ROOT / ".github" / "mutation-baseline.json"
MUTANTS = ROOT / "mutants"
SOURCE = Path("src") / "yallhap"

REFRESH = (
    "rm -rf mutants && PYTHONPATH=src python scripts/mutation_memory_guard.py -- mutmut run && "
    "PYTHONPATH=src python scripts/mutation_control.py && python scripts/check_mutation.py --update"
)

# SIGUSR2 from scripts/mutation_memory_guard.py, as Linux and macOS number it
OUT_OF_MEMORY = {-12, -31}
# mutmut's exit codes: see mutmut.stats.status_by_exit_code
KILLED = {1, 3, 24, -24, 36, 37, 152, 255} | OUT_OF_MEMORY
SURVIVED = {0, 5, 33}
EXCLUDED_CAP = 0.02  # of a module's mutants
RATE_TOLERANCE = 1e-9


def _function(mutant_key: str) -> str:
    """`yallhap.scoring.x_f__mutmut_3` -> `yallhap.scoring.x_f`."""
    return mutant_key.partition("__mutmut_")[0]


def read_module(meta_path: Path, source_path: Path) -> dict:
    """Killed/total, per-function survivors and the source hash of one module."""
    codes = json.loads(meta_path.read_text())["exit_code_by_key"]
    unchecked = sorted(key for key, code in codes.items() if code is None)
    excluded = sorted(
        key for key, code in codes.items() if code is not None and code not in KILLED | SURVIVED
    )
    survivors = Counter(_function(key) for key, code in codes.items() if code in SURVIVED)
    excluded_by_function = Counter(_function(key) for key in excluded)
    killed = sum(1 for code in codes.values() if code in KILLED)
    return {
        "killed": killed,
        "total": len(codes) - len(excluded),
        "survivors_by_function": dict(sorted(survivors.items())),
        "excluded_by_function": dict(sorted(excluded_by_function.items())),
        "source_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
        "unchecked": unchecked,
        "excluded": excluded,
        "out_of_memory": sorted(key for key, code in codes.items() if code in OUT_OF_MEMORY),
    }


def read_run(mutants_dir: Path, source_dir: Path) -> dict[str, dict]:
    """Every module mutmut mutated, keyed by file name."""
    return {
        meta.name.removesuffix(".meta"): read_module(
            meta, source_dir / meta.name.removesuffix(".meta")
        )
        for meta in sorted((mutants_dir / SOURCE).glob("*.py.meta"))
    }


def compare(baseline: dict[str, dict], run: dict[str, dict]) -> list[str]:
    """Why the run is worse than the baseline; empty when it is not."""
    problems = [
        f"{name}: in this run but not in the baseline (run with --update)"
        for name in sorted(set(run) - set(baseline))
    ]
    for name, base in sorted(baseline.items()):
        now = run.get(name)
        if now is None:
            problems.append(f"{name}: in the baseline but not in this run")
            continue
        if now["unchecked"]:
            problems.append(f"{name}: {len(now['unchecked'])} mutants were not checked")
        if now["total"] == 0:
            problems.append(f"{name}: no mutant gave a usable result")
            continue
        left_out = len(now["excluded"])
        if left_out > EXCLUDED_CAP * (now["total"] + left_out):
            problems.append(
                f"{name}: {left_out} mutants ended suspicious or crashed (cap {EXCLUDED_CAP:.0%}): "
                + ", ".join(now["excluded"])
            )
        if base.get("provisional"):
            continue
        # A suspicious or crashed mutant may be killed or survive in the next run, either
        # way. So a mutant left out now counts as killed for the rate, and each function
        # may have as many extra survivors as it had mutants left out in the baseline run.
        # (the baseline's left-out mutants count as possible survivors)
        base_left_out = sum(base.get("excluded_by_function", {}).values())
        old_rate = base["killed"] / (base["total"] + base_left_out)
        new_rate = (now["killed"] + left_out) / (now["total"] + left_out)
        if new_rate < old_rate - RATE_TOLERANCE:
            problems.append(
                f"{name}: kill rate fell from {old_rate:.1%} ({base['killed']}/{base['total']}) "
                f"to {new_rate:.1%} ({now['killed']}/{now['total']})"
            )
        changed = now["source_sha256"] != base["source_sha256"]
        for function, count in now["survivors_by_function"].items():
            allowed = base["survivors_by_function"].get(function, 0) + base.get(
                "excluded_by_function", {}
            ).get(function, 0)
            if count > allowed:
                problems.append(
                    f"{name}: new surviving mutant in {function} "
                    f"({count} survive, baseline {allowed}; file {'changed' if changed else 'unchanged'} "
                    "since the baseline)"
                )
    return problems


def helper_hashes(tests_dir: Path) -> dict[str, str]:
    """A hash of each file under tests/ that is not a test_*.py module."""
    hashes = {}
    for path in sorted(tests_dir.rglob("*")):
        name = path.relative_to(tests_dir)
        cached = any(part == "__pycache__" or part.startswith(".") for part in name.parts)
        if path.is_file() and not cached and not path.match("test_*.py"):
            hashes[name.as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    return hashes


def recorded_helpers(mutants_dir: Path, tests_dir: Path) -> dict[str, str]:
    """helper_hashes as the first control over this mutants directory saw them."""
    path = mutants_dir / "helpers.json"
    if not path.exists():
        path.write_text(json.dumps(helper_hashes(tests_dir), indent=2) + "\n")
    return json.loads(path.read_text())


def control_problems(mutants_dir: Path, tests_dir: Path) -> list[str]:
    """Why this run's kills cannot be trusted; empty when its control passed."""
    path = mutants_dir / "control.json"
    if not path.exists():
        return [f"control: no control results at {path} (run scripts/mutation_control.py)"]
    metas = (mutants_dir / SOURCE).glob("*.py.meta")
    if any(meta.stat().st_mtime > path.stat().st_mtime for meta in metas):
        return [f"control: {path} is older than the mutation run (rerun mutation_control.py)"]
    control = json.loads(path.read_text())
    if not control["functions_run"]:
        return ["control: the control ran no functions"]
    then, now = control["helpers"], helper_hashes(tests_dir)
    problems = [
        f"control: {name} changed since this mutants/ directory was first run, and mutmut "
        "keeps its cached verdicts"
        for name in sorted(then.keys() | now.keys())
        if then.get(name) != now.get(name)
    ]
    return problems + [
        f"control: {f['function']} fails on unmutated code when its {f['tests_in_group']} tests "
        f"run together in a frozen fork, at {f['test'] or 'no test (collection)'} "
        f"(exit {f['exit_code']}), so its kills cannot be trusted"
        for f in control["failures"]
    ]


def _entry(module: dict) -> dict:
    """The baseline entry for a module: what the run measured, minus run-only fields."""
    return {k: v for k, v in module.items() if k not in ("unchecked", "excluded", "out_of_memory")}


def _summary(run: dict[str, dict]) -> str:
    return "\n".join(
        f"  {name}: {m['killed']}/{m['total']} killed ({m['killed'] / max(m['total'], 1):.1%})"
        for name, m in sorted(run.items())
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--update", action="store_true", help="rewrite the baseline from this run")
    parser.add_argument(
        "--baseline", type=Path, default=BASELINE, help="baseline JSON (default: %(default)s)"
    )
    parser.add_argument(
        "--mutants-dir", type=Path, default=MUTANTS, help="mutmut's output (default: %(default)s)"
    )
    parser.add_argument(
        "--source-dir",
        type=Path,
        default=ROOT / SOURCE,
        help="the mutated sources (default: %(default)s)",
    )
    parser.add_argument(
        "--tests-dir",
        type=Path,
        default=ROOT / "tests",
        help="the tests mutmut ran (default: %(default)s)",
    )
    args = parser.parse_args()

    run = read_run(args.mutants_dir, args.source_dir)
    if not run:
        print(f"no mutmut results under {args.mutants_dir}", file=sys.stderr)
        return 2
    print(_summary(run))

    for name, module in sorted(run.items()):
        if module["excluded"]:
            print(f"left out of {name}: {', '.join(module['excluded'])}")
        if module["out_of_memory"]:
            print(
                f"killed by the memory limit, not by a test, in {name}: "
                + ", ".join(module["out_of_memory"])
            )

    untrusted = control_problems(args.mutants_dir, args.tests_dir)
    for problem in untrusted:
        print(f"FAIL {problem}", file=sys.stderr)
    if untrusted:
        print(f"to run again from scratch: {REFRESH}", file=sys.stderr)

    if args.update:
        if untrusted:
            print("refusing to update: the control did not pass", file=sys.stderr)
            return 1
        unchecked = {name: m["unchecked"] for name, m in run.items() if m["unchecked"]}
        if unchecked:
            print(
                f"refusing to update: mutants not checked in {sorted(unchecked)}", file=sys.stderr
            )
            return 1
        # Modules not in this run (a partial run) keep their entries
        merged = json.loads(args.baseline.read_text()) if args.baseline.exists() else {}
        merged.update({name: _entry(m) for name, m in run.items()})
        args.baseline.write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n")
        print(f"wrote {args.baseline}")
        return 0

    baseline = json.loads(args.baseline.read_text())
    for name, module in sorted(run.items()):
        if baseline.get(name, {}).get("provisional"):
            # CI uploads the .meta files; this entry replaces the provisional one
            print(f"would-be baseline for {name}:")
            print(json.dumps({name: _entry(module)}, indent=2, sort_keys=True))
    problems = compare(baseline, run)
    for problem in problems:
        print(f"FAIL {problem}", file=sys.stderr)
    return 1 if problems or untrusted else 0


if __name__ == "__main__":
    sys.exit(main())
