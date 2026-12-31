#!/usr/bin/env python3
"""
Write the lists of one set of men for the BAM depth test (issue 12).

Reads the record of the fetch (scripts/fetch_bam_men.sh), the coverage count of every
full and thinned file (scripts/bam_coverage.py), and the scored table that holds each
man's call from a VCF. Writes, under --out with the prefix --name:

    thin-all.table.tsv          every fetched man at every level, for harness/wrappers/thin_bams.sh
    full-well.samples           the men whose full file is well covered
    full-shallow.samples        the men whose full file is not: reported, not judged
    full-well.pairs.tsv         each such man with himself (one file under two settings)
    full-well.labels.tsv        each such man's call from the VCF
    thin-well.samples           thinned copies that are still well covered
    thin-shallow.samples        thinned copies that are not
    thin-<group>.table.tsv      the lines of thin-all for that group
    thin-well.same.pairs.tsv    each well-covered copy with itself
    thin-<group>.full.pairs.tsv each copy with its man's full file

A copy is named <man>-t<percent>. Copies of a man whose full file is not well covered are
left out. A list with nothing in it is not written. With --plan only the first file is
written, which needs only the fetch record: the copies must exist before they are counted.

Standard library only. Usage:

    python3 -I scripts/make_bam_sets.py --fetch fetch.tsv --plan --name bam-choose --out harness/data
    python3 -I scripts/make_bam_sets.py --fetch fetch.tsv --coverage coverage.tsv \\
        --calls results/gnomad_v312_1kg/calls.tsv --name bam-choose --out harness/data
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Sequence
from pathlib import Path

LEVELS = (80, 70, 68, 66, 64, 62, 60, 50, 25)
SEED = 20261231
CALL_COLUMN = "heuristic.call"


def fetched(fetch: Path) -> list[str]:
    """The men whose file was fetched, sorted by id."""
    with open(fetch, encoding="utf-8", newline="") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    if any(len(row) != 6 or row[2] not in ("ok", "failed") for row in rows):
        raise ValueError(f"{fetch}: a line is not a fetch record")
    return sorted(row[1] for row in rows if row[2] == "ok")


def copy_name(man: str, level: int) -> str:
    return f"{man}-t{level:02d}"


def table_line(man: str, level: int, seed: int) -> str:
    return f"{copy_name(man, level)}\t{man}\t{level / 100:g}\t{seed}"


def _well_covered(coverage: Path) -> dict[str, bool]:
    with open(coverage, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if any(row.get("well_covered") not in ("yes", "no") for row in rows):
        raise ValueError(f"{coverage}: a line is not a coverage row")
    return {row["file"]: row["well_covered"] == "yes" for row in rows}


def _calls(calls: Path, column: str) -> dict[str, str]:
    with open(calls, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"sample", column} - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{calls}: no column named {', '.join(sorted(missing))}")
        return {row["sample"]: row[column] for row in reader}


def _text(lines: Sequence[str]) -> str:
    return "".join(f"{line}\n" for line in lines)


def plan(fetch: Path, levels: Sequence[int] = LEVELS, seed: int = SEED) -> dict[str, str]:
    """The table of every copy to make."""
    men = fetched(fetch)
    lines = sorted(table_line(man, level, seed) for man in men for level in levels)
    return {"thin-all.table.tsv": _text(lines)}


def build(
    fetch: Path,
    coverage: Path,
    calls: Path,
    column: str = CALL_COLUMN,
    levels: Sequence[int] = LEVELS,
    seed: int = SEED,
) -> dict[str, str]:
    """Every file's text, by the part of its name after the prefix."""
    men = fetched(fetch)
    well = _well_covered(coverage)
    copies = [(man, level) for man in men for level in levels]
    unseen = [name for name in [*men, *(copy_name(*copy) for copy in copies)] if name not in well]
    if unseen:
        raise ValueError(f"no coverage row for {len(unseen)} file(s)")
    called = _calls(calls, column)
    judged = [man for man in men if well[man]]
    uncalled = [man for man in judged if not called.get(man)]
    if uncalled:
        raise ValueError(f"no call in the table for {len(uncalled)} man/men")

    made = plan(fetch, levels, seed)
    lists: dict[str, list[str]] = {
        "full-well.samples": judged,
        "full-shallow.samples": [man for man in men if not well[man]],
        "full-well.pairs.tsv": [f"{man}\t{man}" for man in judged],
        "full-well.labels.tsv": [f"{man}\t{called[man]}" for man in judged],
    }
    for group, wanted in (("well", True), ("shallow", False)):
        mine = sorted(
            (copy_name(man, level), man, level)
            for man, level in copies
            if well[man] and well[copy_name(man, level)] is wanted
        )
        lists[f"thin-{group}.samples"] = [name for name, _, _ in mine]
        lists[f"thin-{group}.table.tsv"] = [table_line(man, level, seed) for _, man, level in mine]
        lists[f"thin-{group}.full.pairs.tsv"] = [f"{name}\t{man}" for name, man, _ in mine]
        if wanted:
            lists["thin-well.same.pairs.tsv"] = [f"{name}\t{name}" for name, _, _ in mine]
    made.update({name: _text(lines) for name, lines in lists.items() if lines})
    return made


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--plan", action="store_true", help="write only the table of copies")
    parser.add_argument("--coverage", type=Path)
    parser.add_argument("--calls", type=Path)
    parser.add_argument("--name", required=True, help="the prefix of every file written")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.plan:
            made = plan(args.fetch)
        elif args.coverage is None or args.calls is None:
            parser.error("--coverage and --calls are needed without --plan")
        else:
            made = build(args.fetch, args.coverage, args.calls)
    except (OSError, ValueError) as error:
        print(f"make_bam_sets: {error}", file=sys.stderr)
        return 1
    for part, text in sorted(made.items()):
        (args.out / f"{args.name}.{part}").write_text(text, encoding="utf-8")
        print(f"{args.name}.{part}: {text.count(chr(10))} lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
