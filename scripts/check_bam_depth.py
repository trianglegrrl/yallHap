#!/usr/bin/env python3
"""
Judge a minimum of 3 reads for well-covered BAM files by the rule of METHOD_LOG.md
entry 8, from an export of the `bam-check` analysis (`hk bench export`).

3 reads is out if, in either repetition, any of these is not 0:

    check-depth-vs-released   check-d3 against check-d10             conflict, above
    check-vcf-calls           check-d3                               conflict
    check-thin-vs-full        check-d3-thin-well against check-d10   conflict

or if more thinned copies are above their man's full-file call, or without a call, under
`check-d3-thin-well` than under `check-d10-thin-well` (the `above` and `no_call` counts
of `check-thin-vs-full`, added); or if a criterion of `check-d3` against `check-d10`, or
of `check-d3-thin-well` against `check-d10-thin-well`, is not met in every row of the
export's criteria table; or if any man has a call from his full file at 10 reads and
none at 3 (`a_only` of a `no-call` row is not 0).

A thinned copy with a shallower call at 3 reads than the same copy has at 10 is counted
and reported (`above` of `check-thin-vs-released`), and is no limit. Depths 1 and 2 are
reported by the same lines and decide nothing.

A row the rule needs and the export lacks is an error. Standard library only. Usage:

    python3 -I scripts/check_bam_depth.py <export directory>
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

JUDGED_DEPTH = 3
REPORTED_DEPTHS = (1, 2)
REPETITIONS = (1, 2)
RELEASED = "check-d10"
THIN = "-thin-well"
DEEPER_TRUTH = "check-depth-vs-released"
FULL_TRUTH = "check-thin-vs-full"
SELF_TRUTH = "check-thin-vs-released"
# truth, suffix of the config, the config it is compared with, the counts that must be 0
LIMITS = (
    (DEEPER_TRUTH, "", RELEASED, ("conflict", "above")),
    ("check-vcf-calls", "", "", ("conflict",)),
    (FULL_TRUTH, THIN, RELEASED, ("conflict",)),
)
# config suffix, and the measures the criteria table must hold for the judged depth
CRITERIA = (("", ("conflicts", "no-call")), (THIN, ("no-call",)))


@dataclass(frozen=True)
class Depth:
    """What the export says of one depth."""

    depth: int
    deeper: int
    shallower_than_itself: int
    not_at_full_call: int
    released_not_at_full_call: int
    broken: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class Decision:
    depths: dict[int, Depth]

    @property
    def passed(self) -> bool:
        """Whether the judged depth is within every limit."""
        return not self.depths[JUDGED_DEPTH].broken


def _rows(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _cell(rows: Sequence[dict], config: str, truth: str, against: str, repetition: int) -> dict:
    found = [
        row
        for row in rows
        if row["config"] == config
        and row["truth"] == truth
        and row["against"] == against
        and row["repetition"] == str(repetition)
    ]
    if len(found) != 1:
        raise ValueError(
            f"the accuracy table has {len(found)} rows for {config} on {truth}, "
            f"repetition {repetition}; the rule needs one"
        )
    return found[0]


def _not_at_full_call(rows: Sequence[dict], config: str, repetition: int) -> int:
    """Thinned copies above their man's full-file call, or without a call."""
    cell = _cell(rows, config, FULL_TRUTH, RELEASED, repetition)
    return int(cell["above"]) + int(cell["no_call"])


def _criterion(criteria: Sequence[dict], depth: int) -> list[str]:
    broken = []
    for suffix, measures in CRITERIA:
        config, released = f"check-d{depth}{suffix}", f"{RELEASED}{suffix}"
        mine = [row for row in criteria if row["a"] == config and row["b"] == released]
        for measure in measures:
            for repetition in REPETITIONS:
                if not any(
                    row["measure"] == measure and row["repetition"] == str(repetition)
                    for row in mine
                ):
                    raise ValueError(
                        f"the criteria table has no {measure} row for {config} against "
                        f"{released}, repetition {repetition}"
                    )
        if any(row["met"] != "True" for row in mine):
            broken.append(f"criterion: {config} against {released} is not met")
        lost = max(int(row["a_only"] or 0) for row in mine if row["measure"] == "no-call")
        if lost and not suffix:
            broken.append(f"lost calls: {lost} with a call at 10 reads and none under {config}")
    return broken


def _depth(rows: Sequence[dict], criteria: Sequence[dict], depth: int) -> Depth:
    config = f"check-d{depth}"
    broken = []
    for truth, suffix, against, columns in LIMITS:
        for repetition in REPETITIONS:
            cell = _cell(rows, config + suffix, truth, against, repetition)
            broken += [
                f"{truth}: {column} {cell[column]} (repetition {repetition})"
                for column in columns
                if int(cell[column]) != 0
            ]
    sums = []
    for repetition in REPETITIONS:
        mine = _not_at_full_call(rows, config + THIN, repetition)
        released = _not_at_full_call(rows, RELEASED + THIN, repetition)
        sums.append((mine, released))
        if mine > released:
            broken.append(
                f"{FULL_TRUTH}: {mine} copies above the full-file call or without a call, "
                f"{released} at 10 reads (repetition {repetition})"
            )
    deeper = min(
        int(_cell(rows, config, DEEPER_TRUTH, RELEASED, repetition)["below"])
        for repetition in REPETITIONS
    )
    shallower = max(
        int(_cell(rows, config + THIN, SELF_TRUTH, RELEASED + THIN, repetition)["above"])
        for repetition in REPETITIONS
    )
    if depth == JUDGED_DEPTH:
        broken += _criterion(criteria, depth)
    return Depth(depth, deeper, shallower, max(m for m, _ in sums), min(r for _, r in sums), broken)


def decide(export: Path) -> Decision:
    rows, criteria = _rows(export / "accuracy.tsv"), _rows(export / "criteria.tsv")
    depths = (*REPORTED_DEPTHS, JUDGED_DEPTH)
    return Decision({depth: _depth(rows, criteria, depth) for depth in depths})


def report(decision: Decision) -> str:
    lines = []
    for found in decision.depths.values():
        role = "judged" if found.depth == JUDGED_DEPTH else "reported, not judged"
        state = "; ".join(found.broken) if found.broken else "within every limit"
        lines.append(
            f"depth {found.depth} ({role}): {found.deeper} deeper calls on full files, "
            f"{found.not_at_full_call} copies above the full-file call or without a call "
            f"({found.released_not_at_full_call} at 10 reads), "
            f"{found.shallower_than_itself} shallower than the same copy at 10 reads, {state}"
        )
    if decision.passed:
        lines.append(f"verdict: {JUDGED_DEPTH} reads is within every limit")
    else:
        lines.append(f"verdict: {JUDGED_DEPTH} reads is out; BAM input keeps its 10 reads")
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("export", type=Path, help="a directory `hk bench export` wrote")
    args = parser.parse_args(argv)
    try:
        print(report(decide(args.export)), end="")
    except (OSError, ValueError, KeyError) as error:
        print(f"check_bam_depth: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
