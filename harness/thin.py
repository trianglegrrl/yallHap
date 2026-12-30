#!/usr/bin/env python3
"""
Cut a VCF to the pilot's men and, with --sites, to a random draw of its records.

    python3 -I harness/thin.py IN.vcf.gz OUT.vcf --samples harness/data/pilot.samples
    python3 -I harness/thin.py IN.vcf.gz OUT.vcf --samples harness/data/pilot.samples \\
        --sites 1000 --seed 20261230

The sample columns named in --samples are kept, in the order the file has them. Every
other column and every header line is copied as it is, so INFO values that count
samples (AC, AN) still describe the whole file.

With --sites N, N data records are kept. Each record is hashed with the seed (sha256 of
"<seed><tab>CHROM<tab>POS<tab>REF<tab>ALT<tab>k", where k counts earlier records with
the same four fields) and the N smallest hashes are taken. The draw is over every
record of the file and does not look at genotypes, at the samples kept or at any tool's
markers.

IN is read with gzip (which reads bgzip files); OUT is plain text and must not exist.
harness/wrappers/make_vcf.sh compresses and indexes it. Standard library only.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import sys
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path

FIXED_COLUMNS = 9  # CHROM POS ID REF ALT QUAL FILTER INFO FORMAT
COLUMN_LINE = "#CHROM"


def read_ids(path: Path) -> tuple[str, ...]:
    """The non-empty lines of a sample list; a repeated id is refused."""
    ids = tuple(line.strip() for line in path.read_text(encoding="utf-8").splitlines())
    ids = tuple(name for name in ids if name)
    repeated = sorted(name for name, seen in Counter(ids).items() if seen > 1)
    if not ids or repeated:
        raise ValueError(f"{path}: no ids, or ids listed twice: {', '.join(repeated[:5])}")
    return ids


def rank(seed: int, key: str, occurrence: int) -> str:
    """The hash that orders a record in the draw."""
    return hashlib.sha256(f"{seed}\t{key}\t{occurrence}".encode()).hexdigest()


def site_key(fields: Sequence[str]) -> str:
    """CHROM, POS, REF and ALT of a record's fields."""
    return "\t".join((fields[0], fields[1], fields[3], fields[4]))


def choose(keys: Sequence[str], seed: int, count: int) -> frozenset[int]:
    """The positions, in `keys`, of the `count` records drawn."""
    if not 1 <= count <= len(keys):
        raise ValueError(f"cannot draw {count} sites: the file has {len(keys)} records")
    seen: Counter[str] = Counter()
    ranked = []
    for position, key in enumerate(keys):
        ranked.append((rank(seed, key, seen[key]), position))
        seen[key] += 1
    return frozenset(position for _, position in sorted(ranked)[:count])


def _columns(header: str, keep: Sequence[str]) -> tuple[int, ...]:
    """The indexes of the kept sample columns, from the #CHROM line."""
    names = header.split("\t")
    samples = names[FIXED_COLUMNS:]
    missing = sorted(set(keep) - set(samples))
    if missing:
        raise ValueError(f"samples not in the file: {', '.join(missing[:5])}")
    wanted = set(keep)
    return tuple(i for i, name in enumerate(names) if i >= FIXED_COLUMNS and name in wanted)


def _cut(fields: Sequence[str], columns: Sequence[int]) -> str:
    return "\t".join([*fields[:FIXED_COLUMNS], *(fields[i] for i in columns)])


def records(lines: Iterable[str]) -> Iterator[tuple[int, str, list[str] | None]]:
    """(line number, line, fields) of each line; fields is None for a header line.

    A data line with another number of columns than the #CHROM line is refused, as is a
    data line before it: a file cut short must not pass for a smaller one.
    """
    width = 0
    for number, raw in enumerate(lines, start=1):
        line = raw.rstrip("\r\n")
        if line.startswith("##") and not width:
            yield number, line, None
        elif line.startswith(COLUMN_LINE) and not width:
            width = len(line.split("\t"))
            if width <= FIXED_COLUMNS:
                raise ValueError(f"line {number}: the {COLUMN_LINE} line names no sample")
            yield number, line, None
        else:
            fields = line.split("\t")
            if not width or len(fields) != width:
                raise ValueError(
                    f"line {number}: {len(fields)} columns where the {COLUMN_LINE} line "
                    f"has {width or 'not been read'}"
                )
            yield number, line, fields
    if not width:
        raise ValueError(f"no {COLUMN_LINE} line")


def site_keys(lines: Iterable[str]) -> list[str]:
    """The key of every data record, in file order."""
    return [site_key(fields) for _, _, fields in records(lines) if fields is not None]


def cut_lines(
    lines: Iterable[str], keep: Sequence[str], chosen: frozenset[int] | None
) -> Iterator[str]:
    """The output lines: headers, then the records in `chosen` (all if None)."""
    columns: tuple[int, ...] = ()
    position = 0
    for _, line, fields in records(lines):
        if fields is None and line.startswith(COLUMN_LINE):
            columns = _columns(line, keep)
            yield _cut(line.split("\t"), columns)
        elif fields is None:
            yield line
        else:
            if chosen is None or position in chosen:
                yield _cut(fields, columns)
            position += 1


def _open(path: Path) -> Iterator[str]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        yield from handle


def write(source: Path, out: Path, keep: Sequence[str], sites: int | None, seed: int) -> int:
    """Write the cut file; returns the number of data records written."""
    chosen = None if sites is None else choose(site_keys(_open(source)), seed, sites)
    written = 0
    partial = out.with_name(out.name + ".partial")
    try:
        with open(partial, "x", encoding="utf-8", newline="") as handle:
            for line in cut_lines(_open(source), keep, chosen):
                handle.write(line + "\n")
                written += not line.startswith("#")
        os.link(partial, out)  # fails if `out` exists, where a rename would replace it
    finally:
        partial.unlink(missing_ok=True)
    return written


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").strip().splitlines()[0])
    parser.add_argument("source", type=Path, help="VCF, gzip or bgzip compressed")
    parser.add_argument("out", type=Path, help="plain-text VCF to write; must not exist")
    parser.add_argument("--samples", type=Path, required=True, help="ids to keep, one a line")
    parser.add_argument("--sites", type=int, help="number of records to keep (needs --seed)")
    parser.add_argument("--seed", type=int, help="seed of the draw (needs --sites)")
    args = parser.parse_args(argv)
    if (args.sites is None) != (args.seed is None):
        parser.error("--sites and --seed go together")
    if args.out.exists():
        raise FileExistsError(f"{args.out} exists")

    keep = read_ids(args.samples)
    written = write(args.source, args.out, keep, args.sites, args.seed or 0)
    print(f"wrote {written} records for {len(keep)} samples to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
