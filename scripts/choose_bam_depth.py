#!/usr/bin/env python3
"""
Choose the minimum read depth for well-covered BAM files by the rule of METHOD_LOG.md
entry 6, from an export of the `bam-choose` analysis (`hk bench export`).

A depth N of 1, 2 and 3 is out if, in either repetition, any of these is not 0:

    bam-depth-vs-released   bam-dN against bam-d10                      conflict, above
    bam-vcf-calls           bam-dN                                      conflict
    bam-thin-vs-released    bam-dN-thin-well against bam-d10-thin-well  above
    bam-thin-vs-full        bam-dN-thin-well against bam-d10            conflict

or if a criterion of `bam-dN` against `bam-d10`, or of `bam-dN-thin-well` against
`bam-d10-thin-well`, is not met in every row of the export's criteria table; or if any
man or copy has a call at 10 reads and none at N (`a_only` of a `no-call` row is not 0):
a lost call is the shallowest call there is. Among the depths left, the one with the most deeper calls is chosen: the
`below` count of the first line, the smaller of the two repetitions. A tie goes to the
larger depth. With none left, BAM input keeps its 10 reads.

A row the rule needs and the export lacks is an error. Standard library only. Usage:

    python3 -I scripts/choose_bam_depth.py <export directory>
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

DEPTHS = (1, 2, 3)
REPETITIONS = (1, 2)
RELEASED = "bam-d10"
DEEPER_TRUTH = "bam-depth-vs-released"
# truth, suffix of the config, the config it is compared with, the counts that must be 0
LIMITS = (
    (DEEPER_TRUTH, "", RELEASED, ("conflict", "above")),
    ("bam-vcf-calls", "", "", ("conflict",)),
    ("bam-thin-vs-released", "-thin-well", f"{RELEASED}-thin-well", ("above",)),
    ("bam-thin-vs-full", "-thin-well", RELEASED, ("conflict",)),
)


@dataclass(frozen=True)
class Depth:
    """What the export says of one depth."""

    depth: int
    deeper: int
    broken: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class Decision:
    depths: dict[int, Depth]

    @property
    def chosen(self) -> int | None:
        """The depth the rule chooses, or None where every depth is out."""
        left = [found for found in self.depths.values() if not found.broken]
        if not left:
            return None
        return max(left, key=lambda found: (found.deeper, found.depth)).depth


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


# config suffix, and the measures the criteria table must hold for it
JUDGED = (("", ("conflicts", "no-call")), ("-thin-well", ("no-call",)))


def _criterion(criteria: Sequence[dict], depth: int) -> list[str]:
    broken = []
    for suffix, measures in JUDGED:
        config, released = f"bam-d{depth}{suffix}", f"{RELEASED}{suffix}"
        mine = [row for row in criteria if row["a"] == config and row["b"] == released]
        for measure in measures:
            if not any(row["measure"] == measure for row in mine):
                raise ValueError(
                    f"the criteria table has no {measure} row for {config} against {released}"
                )
        if any(row["met"] != "True" for row in mine):
            broken.append(f"criterion: {config} against {released} is not met")
        lost = max(int(row["a_only"] or 0) for row in mine if row["measure"] == "no-call")
        if lost:
            broken.append(f"lost calls: {lost} with a call at 10 reads and none under {config}")
    return broken


def _depth(rows: Sequence[dict], criteria: Sequence[dict], depth: int) -> Depth:
    broken = []
    for truth, suffix, against, columns in LIMITS:
        for repetition in REPETITIONS:
            cell = _cell(rows, f"bam-d{depth}{suffix}", truth, against, repetition)
            broken += [
                f"{truth}: {column} {cell[column]} (repetition {repetition})"
                for column in columns
                if int(cell[column]) != 0
            ]
    deeper = min(
        int(_cell(rows, f"bam-d{depth}", DEEPER_TRUTH, RELEASED, repetition)["below"])
        for repetition in REPETITIONS
    )
    return Depth(depth, deeper, broken + _criterion(criteria, depth))


def decide(export: Path) -> Decision:
    rows, criteria = _rows(export / "accuracy.tsv"), _rows(export / "criteria.tsv")
    return Decision({depth: _depth(rows, criteria, depth) for depth in DEPTHS})


def report(decision: Decision) -> str:
    lines = []
    for found in decision.depths.values():
        state = "; ".join(found.broken) if found.broken else "within every limit"
        lines.append(f"depth {found.depth}: {found.deeper} deeper calls, {state}")
    chosen = decision.chosen
    lines.append(f"chosen: {chosen}" if chosen else "chosen: none; BAM input keeps its 10 reads")
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("export", type=Path, help="a directory `hk bench export` wrote")
    args = parser.parse_args(argv)
    try:
        print(report(decide(args.export)), end="")
    except (OSError, ValueError, KeyError) as error:
        print(f"choose_bam_depth: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
