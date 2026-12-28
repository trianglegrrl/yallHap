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
runs each selected test alone on unmutated code and writes mutants/control.json. A
test that fails there counts mutants as killed that no test detects, which only
raises the kill counts, so the checks above cannot see it. A failed, missing or
out-of-date control fails the run and refuses --update.

A baseline entry with "provisional": true (a module whose first full run hasn't
happened yet) only gets check 3; the run prints its numbers so --update can
record them.

Exit statuses (mutmut.stats.status_by_exit_code): 1, 3 (pytest failed), 37 (type
check) and the timeouts 24, -24, 36, 152, 255 count as killed; 0, 5 and 33 (no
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

# mutmut's exit codes: see mutmut.stats.status_by_exit_code
KILLED = {1, 3, 24, -24, 36, 37, 152, 255}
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


def control_problems(mutants_dir: Path) -> list[str]:
    """Why this run's kills cannot be trusted; empty when its control passed."""
    path = mutants_dir / "control.json"
    if not path.exists():
        return [f"control: no control results at {path} (run scripts/mutation_control.py)"]
    metas = (mutants_dir / SOURCE).glob("*.py.meta")
    if any(meta.stat().st_mtime > path.stat().st_mtime for meta in metas):
        return [f"control: {path} is older than the mutation run (rerun mutation_control.py)"]
    control = json.loads(path.read_text())
    if not control["tests_run"]:
        return ["control: the control ran no tests"]
    return [
        f"control: {f['test']} fails on unmutated code in its own frozen fork "
        f"(exit {f['exit_code']}), so kills in {', '.join(f['modules'])} cannot be trusted"
        for f in control["failures"]
    ]


def _entry(module: dict) -> dict:
    """The baseline entry for a module: what the run measured, minus run-only fields."""
    return {k: v for k, v in module.items() if k not in ("unchecked", "excluded")}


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
    args = parser.parse_args()

    run = read_run(args.mutants_dir, args.source_dir)
    if not run:
        print(f"no mutmut results under {args.mutants_dir}", file=sys.stderr)
        return 2
    print(_summary(run))

    for name, module in sorted(run.items()):
        if module["excluded"]:
            print(f"left out of {name}: {', '.join(module['excluded'])}")

    untrusted = control_problems(args.mutants_dir)
    for problem in untrusted:
        print(f"FAIL {problem}", file=sys.stderr)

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
