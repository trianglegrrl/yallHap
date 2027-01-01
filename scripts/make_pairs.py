#!/usr/bin/env python3
"""
List the father-son pairs of the `pairs` analysis (harness/bench.toml).

A pair is a row of the 1000 Genomes pedigree whose `sex` is 1 and whose `fatherID` is not
0, where the son and the father are both among the men of a released table: the 2,220
men of results/downsample_agreement/calls.tsv, who are the 1000 Genomes men yallHap
called from gnomAD v3.1.2. This is the rule the preprint's father-son test used.

The pedigree is 1kGP.3202_samples.pedigree_info.txt of the 1000 Genomes high-coverage
collection (Byrska-Bishop et al. 2022), four columns separated by single spaces:

    https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt

A copy is committed as harness/data/1kGP.3202_samples.pedigree_info.txt, and the file
given must have the checksum below.

Writes two files. --pairs: one line a pair, father, tab, son, in the order of the
pedigree. --samples: every man of a pair once, sorted. Neither is overwritten.

Standard library only. Usage:

    python3 -I scripts/make_pairs.py \\
        --pedigree harness/data/1kGP.3202_samples.pedigree_info.txt \\
        --men results/downsample_agreement/calls.tsv \\
        --pairs harness/data/pairs.pairs.tsv --samples harness/data/pairs.samples
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import NamedTuple

PEDIGREE_SHA256 = "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9"
PEDIGREE_HEADER = ("sampleID", "fatherID", "motherID", "sex")
MALE, FEMALE = "1", "2"
NO_PARENT = "0"


class Person(NamedTuple):
    sample: str
    father: str
    mother: str
    sex: str


def check_sha256(path: Path, expected: str) -> None:
    found = hashlib.sha256(path.read_bytes()).hexdigest()
    if found != expected:
        raise ValueError(f"{path}: sha256 is {found}, not {expected}")


def read_pedigree(path: Path) -> tuple[Person, ...]:
    """Every row of the pedigree; a file in another format is refused."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or tuple(lines[0].split(" ")) != PEDIGREE_HEADER:
        raise ValueError(f"{path}: line 1 is not the header {' '.join(PEDIGREE_HEADER)}")
    people = []
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split(" ")
        if len(fields) != len(PEDIGREE_HEADER) or not all(fields):
            raise ValueError(f"{path}: line {number} does not have four fields")
        person = Person(*fields)
        if person.sex not in (MALE, FEMALE):
            raise ValueError(f"{path}: line {number}: sex is neither 1 nor 2")
        people.append(person)
    if not people:
        raise ValueError(f"{path}: no rows")
    if len({person.sample for person in people}) != len(people):
        raise ValueError(f"{path}: a sample is listed more than once")
    return tuple(people)


def read_men(table: Path) -> frozenset[str]:
    """The ids in the `sample` column of a calls.tsv."""
    with open(table, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "sample" not in (reader.fieldnames or ()):
            raise ValueError(f"{table}: no column named sample")
        return frozenset(row["sample"] for row in reader)


def pairs(
    people: Iterable[Person], listed: frozenset[str] | set[str]
) -> tuple[tuple[str, str], ...]:
    """(father, son) for every son with a father, both listed, in the pedigree's order."""
    return tuple(
        (person.father, person.sample)
        for person in people
        if person.sex == MALE
        and person.father != NO_PARENT
        and person.father in listed
        and person.sample in listed
    )


def men(found: Iterable[tuple[str, str]]) -> tuple[str, ...]:
    """Every man of a pair, once, sorted."""
    return tuple(sorted({man for pair in found for man in pair}))


def _write_new(path: Path, lines: Iterable[str]) -> None:
    with open(path, "x", encoding="utf-8") as handle:  # "x": never overwrite
        handle.writelines(f"{line}\n" for line in lines)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--pedigree", type=Path, required=True)
    parser.add_argument("--men", type=Path, required=True, help="a calls.tsv with a sample column")
    parser.add_argument("--pairs", type=Path, required=True, help="written: father, tab, son")
    parser.add_argument("--samples", type=Path, required=True, help="written: one man a line")
    args = parser.parse_args(argv)
    try:
        check_sha256(args.pedigree, PEDIGREE_SHA256)
        found = pairs(read_pedigree(args.pedigree), read_men(args.men))
        if not found:
            raise ValueError("no pair: no son and father are both in the list of men")
        for path in (args.pairs, args.samples):
            if path.exists():
                raise ValueError(f"{path} exists and is not overwritten")
        _write_new(args.pairs, (f"{father}\t{son}" for father, son in found))
        _write_new(args.samples, men(found))
    except (OSError, ValueError) as error:
        print(f"make_pairs: {error}", file=sys.stderr)
        return 1
    print(f"{args.pairs}: {len(found)} pairs; {args.samples}: {len(men(found))} men")
    return 0


if __name__ == "__main__":
    sys.exit(main())
