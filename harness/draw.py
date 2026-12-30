#!/usr/bin/env python3
"""
Draw the pilot's men from the scored 1000 Genomes Phase 3 men.

The men are the rows of results/1kg_phase3/calls.tsv. Each id is hashed with the seed
(sha256 of "<seed><tab><id>"), and the ids with the smallest hashes are taken. The
draw therefore does not depend on the order of the table or on Python's random module.

Writes three files into --out:

    pilot.samples      the ids drawn, sorted, one to a line
    pilot.labels.tsv   id, tab, the table's `label` column (yhaplo's 1000Y call)
    pilot.pairs.tsv    id, tab, the same id: the thinned and the full copy of one man

Standard library only. Usage:

    python3 -I harness/draw.py --calls results/1kg_phase3/calls.tsv \\
        --seed 20261230 --count 100 --out harness/data
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

SAMPLES_NAME = "pilot.samples"
LABELS_NAME = "pilot.labels.tsv"
PAIRS_NAME = "pilot.pairs.tsv"


def rank(seed: int, sample: str) -> str:
    """The hash that orders an id in the draw."""
    return hashlib.sha256(f"{seed}\t{sample}".encode()).hexdigest()


def draw(samples: Iterable[str], seed: int, count: int) -> tuple[str, ...]:
    """The `count` ids with the smallest hashes, sorted by id."""
    ids = list(samples)
    repeated = sorted(name for name, seen in Counter(ids).items() if seen > 1)
    if repeated:
        raise ValueError(f"listed more than once: {', '.join(repeated[:5])}")
    if not 1 <= count <= len(ids):
        raise ValueError(f"count must be from 1 to {len(ids)}, the number of ids; got {count}")
    chosen = sorted(ids, key=lambda name: rank(seed, name))[:count]
    return tuple(sorted(chosen))


def read_scored(calls: Path) -> dict[str, str]:
    """Each scored man's label, from the `sample` and `label` columns of calls.tsv."""
    with open(calls, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"sample", "label"} - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{calls}: no column named {', '.join(sorted(missing))}")
        rows = [(row["sample"], row["label"]) for row in reader]
    unlabelled = [sample for sample, label in rows if not sample or not label]
    if unlabelled:
        raise ValueError(f"{calls}: a row without a sample or a label: {unlabelled[:5]}")
    labels = dict(rows)
    if len(labels) != len(rows):
        raise ValueError(f"{calls}: a sample has more than one row")
    return labels


def _lines(rows: Iterable[Sequence[str]]) -> str:
    return "".join("\t".join(row) + "\n" for row in rows)


def files(labels: Mapping[str, str], chosen: Sequence[str]) -> dict[str, str]:
    """The text of each file, by name."""
    return {
        SAMPLES_NAME: _lines([name] for name in chosen),
        LABELS_NAME: _lines([name, labels[name]] for name in chosen),
        PAIRS_NAME: _lines([name, name] for name in chosen),
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").strip().splitlines()[0])
    parser.add_argument("--calls", type=Path, required=True, help="results/1kg_phase3/calls.tsv")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True, help="directory to write into")
    args = parser.parse_args(argv)

    labels = read_scored(args.calls)
    chosen = draw(labels, args.seed, args.count)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, text in files(labels, chosen).items():
        (args.out / name).write_text(text, encoding="utf-8")
    print(f"drew {len(chosen)} of {len(labels)} men with seed {args.seed} into {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
