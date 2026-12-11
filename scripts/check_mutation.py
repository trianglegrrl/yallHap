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

A baseline entry with "provisional": true (a module whose first full run hasn't
happened yet) only gets check 3; the run prints its numbers so --update can
record them.

Timeouts count as killed. Mutants no test reaches count as survivors.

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
KILLED = {1, 3, 24, -24, 36, 152, 255}
SURVIVED = {0, 5, 33}
RATE_TOLERANCE = 1e-9


def _function(mutant_key: str) -> str:
    """`yallhap.scoring.x_f__mutmut_3` -> `yallhap.scoring.x_f`."""
    return mutant_key.partition("__mutmut_")[0]


def read_module(meta_path: Path, source_path: Path) -> dict:
    """Killed/total, per-function survivors and the source hash of one module."""
    codes = json.loads(meta_path.read_text())["exit_code_by_key"]
    unchecked = sorted(key for key, code in codes.items() if code is None)
    survivors = Counter(_function(key) for key, code in codes.items() if code in SURVIVED)
    killed = sum(1 for code in codes.values() if code in KILLED)
    return {
        "killed": killed,
        "total": len(codes),
        "survivors_by_function": dict(sorted(survivors.items())),
        "source_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
        "unchecked": unchecked,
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
    problems = []
    for name, base in sorted(baseline.items()):
        now = run.get(name)
        if now is None:
            problems.append(f"{name}: in the baseline but not in this run")
            continue
        if now["unchecked"]:
            problems.append(f"{name}: {len(now['unchecked'])} mutants were not checked")
        if base.get("provisional"):
            continue
        old_rate = base["killed"] / base["total"]
        new_rate = now["killed"] / now["total"]
        if new_rate < old_rate - RATE_TOLERANCE:
            problems.append(
                f"{name}: kill rate fell from {old_rate:.1%} ({base['killed']}/{base['total']}) "
                f"to {new_rate:.1%} ({now['killed']}/{now['total']})"
            )
        changed = now["source_sha256"] != base["source_sha256"]
        for function, count in now["survivors_by_function"].items():
            allowed = base["survivors_by_function"].get(function, 0)
            if count > allowed:
                problems.append(
                    f"{name}: new surviving mutant in {function} "
                    f"({count} survive, baseline {allowed}; file {'changed' if changed else 'unchanged'} "
                    "since the baseline)"
                )
    return problems


def _summary(run: dict[str, dict]) -> str:
    return "\n".join(
        f"  {name}: {m['killed']}/{m['total']} killed ({m['killed'] / m['total']:.1%})"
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

    if args.update:
        kept = {name: {k: v for k, v in m.items() if k != "unchecked"} for name, m in run.items()}
        args.baseline.write_text(json.dumps(kept, indent=2, sort_keys=True) + "\n")
        print(f"wrote {args.baseline}")
        return 0

    problems = compare(json.loads(args.baseline.read_text()), run)
    for problem in problems:
        print(f"FAIL {problem}", file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
