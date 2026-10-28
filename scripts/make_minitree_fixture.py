#!/usr/bin/env python3
"""
Build the real-format test fixture in tests/fixtures/minitree/.

Takes the full YFull tree and YBrowse SNP CSVs and keeps a small slice:
for each target haplogroup, its root-to-target path, every direct child of
each node on that path (as a leaf stub), and the target's own subtree to a
limited depth. YBrowse rows are kept only for SNP names in that slice, in the
original GFF-CSV format, so tests exercise the same loaders users do. ISOGG
rows are kept for the same names, including rows that place a SNP in another
clade (recurrent mutations, list errors), which the ISOGG mapper must refuse.

Usage:
    python scripts/make_minitree_fixture.py \
        --tree data/yfull_tree.json \
        --grch38 data/ybrowse_snps_grch38.csv \
        --grch37 data/ybrowse_snps_grch37.csv \
        --isogg data/isogg_snps_grch38.txt \
        --out tests/fixtures/minitree
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

TARGETS = ("R-L21", "J-Y8975", "E-M2", "I-FTB22815", "R-DF90", "NO")
SUBTREE_DEPTH = 2
MAX_GROUPS_PER_NODE = 15


def _index(node: dict, parent: str | None, out: dict[str, tuple[dict, str | None]]) -> None:
    name = node.get("id") or "ROOT"
    out[name] = (node, parent)
    for child in node.get("children", []):
        _index(child, name, out)


def _path(name: str, index: dict[str, tuple[dict, str | None]]) -> list[str]:
    path = []
    current: str | None = name
    while current is not None:
        path.append(current)
        current = index[current][1]
    return path[::-1]


def _fields(node: dict) -> dict:
    """Copy a node without children, keeping at most MAX_GROUPS_PER_NODE SNP groups."""
    groups = [g.strip() for g in str(node.get("snps", "")).split(",") if g.strip()]
    fields = {k: v for k, v in node.items() if k != "children"}
    fields["snps"] = ", ".join(groups[:MAX_GROUPS_PER_NODE])
    return fields


def _stub(node: dict) -> dict:
    return _fields(node) | {"children": []}


def _trim(node: dict, depth: int) -> dict:
    kids = [] if depth == 0 else [_trim(c, depth - 1) for c in node.get("children", [])]
    return _fields(node) | {"children": kids}


def build_slice(tree: dict) -> dict:
    index: dict[str, tuple[dict, str | None]] = {}
    _index(tree, None, index)
    keep_full: dict[str, dict] = {t: _trim(index[t][0], SUBTREE_DEPTH) for t in TARGETS}
    on_path = {n for t in TARGETS for n in _path(t, index)}

    def rebuild(node: dict) -> dict:
        name = node.get("id") or "ROOT"
        if name in keep_full:
            return keep_full[name]
        kids = []
        for child in node.get("children", []):
            child_name = child.get("id")
            kids.append(rebuild(child) if child_name in on_path else _stub(child))
        return _fields(node) | {"children": kids}

    return rebuild(tree)


def snp_names(node: dict) -> set[str]:
    names = {
        part.strip()
        for group in str(node.get("snps", "")).split("/")
        for part in group.split(",")
        if part.strip()
    }
    for child in node.get("children", []):
        names |= snp_names(child)
    return names


def filter_csv(src: Path, dst: Path, names: set[str]) -> int:
    kept = 0
    with src.open(newline="") as fin, dst.open("w", newline="") as fout:
        reader = csv.reader(fin)
        writer = csv.writer(fout, quoting=csv.QUOTE_ALL)
        writer.writerow(next(reader))
        for row in reader:
            if len(row) > 8 and row[8] in names:
                writer.writerow(row)
                kept += 1
    return kept


def filter_isogg(src: Path, dst: Path, names: set[str]) -> int:
    kept = 0
    with src.open(encoding="utf-8") as fin, dst.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.split("\t", 1)[0] in names:
                fout.write(line)
                kept += 1
    return kept


def count_nodes(node: dict) -> int:
    return 1 + sum(count_nodes(c) for c in node.get("children", []))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--grch38", type=Path, required=True)
    parser.add_argument("--grch37", type=Path, required=True)
    parser.add_argument("--isogg", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    tree_slice = build_slice(json.loads(args.tree.read_text()))
    names = snp_names(tree_slice)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "tree.json").write_text(json.dumps(tree_slice, separators=(",", ":")))
    n38 = filter_csv(args.grch38, args.out / "snps_grch38.csv", names)
    n37 = filter_csv(args.grch37, args.out / "snps_grch37.csv", names)
    n_isogg = filter_isogg(args.isogg, args.out / "isogg_grch38.txt", names)
    print(
        f"{count_nodes(tree_slice)} nodes, {len(names)} SNP names, "
        f"{n38} GRCh38 rows, {n37} GRCh37 rows, {n_isogg} ISOGG rows"
    )


if __name__ == "__main__":
    main()
