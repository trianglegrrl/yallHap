#!/usr/bin/env python3
"""
Say which BAM files are well covered, as the BAM depth rule of issue 12 defines it.

A file is well covered when at least half of the tree's sites with any read have 10 or
more. The depth of a site is the one yallHap's pileup gives it (`read_bam_variants`, with
yallHap's default base and mapping quality), before any depth filter. No haplogroup is
called.

Writes --out: a header, then one line a file: name, sites with a read, sites with 10 or
more, the share to four places, yes or no. The name is the file's name up to its first dot.

Needs yallhap installed. Usage:

    python3 scripts/bam_coverage.py --tree yfull_tree.json --snp-db ybrowse_snps_grch38.csv \\
        --reference grch38 --out coverage.tsv a.chrY.bam b.chrY.bam
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

DEEP = 10
SHARE = 0.5
HEADER = "file\tsites_with_reads\tsites_10_or_more\tshare\twell_covered"


@dataclass(frozen=True)
class Coverage:
    with_reads: int
    deep: int

    @property
    def well_covered(self) -> bool:
        return self.with_reads > 0 and self.deep >= SHARE * self.with_reads


def coverage(depths: Iterable[int | None]) -> Coverage:
    """Count the sites with a read, and those with DEEP or more."""
    seen = [depth for depth in depths if depth]
    return Coverage(with_reads=len(seen), deep=sum(depth >= DEEP for depth in seen))


def row(name: str, found: Coverage) -> str:
    share = f"{found.deep / found.with_reads:.4f}" if found.with_reads else ""
    well = "yes" if found.well_covered else "no"
    return f"{name}\t{found.with_reads}\t{found.deep}\t{share}\t{well}"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--snp-db", type=Path, required=True)
    parser.add_argument("--reference", choices=("grch37", "grch38", "t2t"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("bams", type=Path, nargs="+")
    args = parser.parse_args(argv)

    from yallhap.classifier import HaplogroupClassifier
    from yallhap.snp_table import load_for_tree
    from yallhap.tree import Tree

    tree = Tree.from_json(args.tree)
    classifier = HaplogroupClassifier(
        tree=tree, snp_db=load_for_tree(args.snp_db, tree), reference=args.reference
    )
    lines = [HEADER]
    for bam in args.bams:
        variants, _sample = classifier.read_bam_variants(bam)
        lines.append(row(bam.name.split(".")[0], coverage(v.depth for v in variants.values())))
    args.out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
