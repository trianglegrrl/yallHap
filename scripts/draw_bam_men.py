#!/usr/bin/env python3
"""
Rank the men of a scored table for the BAM depth test (issue 12).

The men are the rows of a calls.tsv under results/. Each id is hashed with the seed text
(sha256 of "<seed><tab><id>") and the ids are put in order of their hashes, smallest
first. The first --count of the order are the set. The rest of the order is written too,
because a man whose alignment cannot be fetched, or whose file fails `samtools quickcheck`,
is replaced by the next man in the order.

The order does not depend on the order of the table or on Python's random module.

Writes one file, --out: a header, then `rank`, tab, `sample`, for the first --listed men.

Standard library only. Usage:

    python3 -I scripts/draw_bam_men.py --calls results/gnomad_v312_1kg/calls.tsv \\
        --seed yallhap-issue-12 --count 100 --listed 150 --out harness/data/bam-choose.rank.tsv
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import Counter
from collections.abc import Iterable, Sequence
from pathlib import Path


def rank(seed: str, sample: str) -> str:
    """The hash that orders an id."""
    return hashlib.sha256(f"{seed}\t{sample}".encode()).hexdigest()


def order(samples: Iterable[str], seed: str) -> tuple[str, ...]:
    """Every id, smallest hash first."""
    ids = list(samples)
    repeated = sorted(name for name, seen in Counter(ids).items() if seen > 1)
    if repeated:
        raise ValueError(f"listed more than once: {', '.join(repeated[:5])}")
    if any(not name or name != name.strip() for name in ids):
        raise ValueError("an id is empty or has white space at an end")
    return tuple(sorted(ids, key=lambda name: rank(seed, name)))


def read_samples(calls: Path) -> list[str]:
    """The `sample` column of a calls.tsv."""
    with open(calls, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "sample" not in (reader.fieldnames or ()):
            raise ValueError(f"{calls}: no column named sample")
        return [row["sample"] for row in reader]


def write_order(ranked: Sequence[str], count: int, listed: int, out: Path) -> None:
    if not 1 <= count <= listed <= len(ranked):
        raise ValueError(
            f"need 1 <= count <= listed <= {len(ranked)}, the number of ids; "
            f"got count {count}, listed {listed}"
        )
    lines = ["rank\tsample", *(f"{n}\t{name}" for n, name in enumerate(ranked[:listed], start=1))]
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--calls", type=Path, required=True)
    parser.add_argument("--seed", required=True)
    parser.add_argument("--count", type=int, required=True, help="the size of the set")
    parser.add_argument("--listed", type=int, required=True, help="how much of the order to write")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        ranked = order(read_samples(args.calls), args.seed)
        write_order(ranked, args.count, args.listed, args.out)
    except (OSError, ValueError) as error:
        print(f"draw_bam_men: {error}", file=sys.stderr)
        return 1
    print(
        f"{args.out}: {args.listed} of {len(ranked)} men ranked; the first {args.count} are the set"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
