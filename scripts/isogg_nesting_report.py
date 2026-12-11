#!/usr/bin/env python3
"""
Report how well ISOGG labels nest under their parents on a full YFull tree (A9b).

Maps every YFull node to an ISOGG label and prints JSON with:
  violations: nodes whose label does not fit under their parent's label
  inherited: nodes whose own label was refused, so they took the parent's
  changed_from_letters_only: nodes labelled differently than under the old rule,
      which compared leading letters only

Usage:
    python scripts/isogg_nesting_report.py --tree yfull_tree.json --isogg-db isogg_snps_grch38.txt
"""

from __future__ import annotations

import json
from pathlib import Path

import click

from yallhap import isogg
from yallhap.isogg import ISOGGDatabase, ISOGGMapper, _fits_under, clade_letters
from yallhap.tree import Tree


def _letters_only(label: str, parent: str | None, node_name: str) -> bool:
    """The rule before A9b."""
    letters = clade_letters(label)
    if parent is None:
        return letters == clade_letters(node_name)
    return letters in (clade_letters(parent), clade_letters(node_name))


def _old_mapping(tree: Tree, db: ISOGGDatabase) -> dict[str, str | None]:
    """Labels under the letters-only rule."""
    current = isogg._fits_under
    isogg._fits_under = _letters_only
    try:
        mapper = ISOGGMapper(tree, db)
        return {node.name: mapper.to_isogg(node.name) for node in tree.iter_depth_first()}
    finally:
        isogg._fits_under = current


@click.command()
@click.option(
    "--tree",
    "tree_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--isogg-db", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
def main(tree_path: Path, isogg_db: Path) -> None:
    """Print JSON counts and lists of ISOGG nesting violations for a tree."""
    tree = Tree.from_json(tree_path)
    db = ISOGGDatabase.from_file(isogg_db)
    mapper = ISOGGMapper(tree, db)
    old = _old_mapping(tree, db)

    violations: list[dict[str, str | None]] = []
    inherited: list[dict[str, str | None]] = []
    changed: list[dict[str, str | None]] = []
    for node in tree.iter_depth_first():
        label = mapper.to_isogg(node.name)
        parent = mapper.to_isogg(node.parent_name) if node.parent_name else None
        if label is not None and not _fits_under(label, parent, node.name):
            violations.append({"node": node.name, "parent_label": parent, "label": label})
        if old[node.name] != label:
            changed.append({"node": node.name, "old": old[node.name], "new": label})
        if parent is not None and mapper._label_for_node(node.name, node.snps, parent) is None:
            snps = mapper._parse_snps_from_node(node.name, node.snps)
            own_snp = node.name.split("-", 1)[1] if "-" in node.name else None
            refused = mapper._find_isogg_for_node_snps(snps, None, own_snp)
            if refused is None and node.name in mapper._isogg_hgs:
                refused = node.name
            if refused is not None:
                inherited.append({"node": node.name, "refused": refused, "label": label})

    report = {
        "nodes": sum(1 for _ in tree.iter_depth_first()),
        "violations_count": len(violations),
        "inherited_count": len(inherited),
        "changed_count": len(changed),
        "violations": violations,
        "inherited": inherited,
        "changed_from_letters_only": changed,
    }
    click.echo(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
