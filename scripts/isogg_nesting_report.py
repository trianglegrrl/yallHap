#!/usr/bin/env python3
"""
Report ISOGG labelling problems on a full YFull tree (A9b).

Maps every YFull node to an ISOGG label and prints JSON with counts, and the
first nodes of each kind, for checks that can move when the mapping changes:

  skipped_own_label: the node's label is not among its own SNPs' labels, yet one
      of those fits under the grandparent's label (a parent's weak label spread)
  deep_minus_one: the label fits only under the "~" parent's path minus its last
      step, and is two or more steps deeper than the parent's full path
  tokenizer_refusals: the node's own label was refused although the parent's name
      is a plain string prefix of it that ends in a letter step ("...a1i" under
      "...a1ia")
  inherited: nodes whose own label was refused, so they took the parent's

Usage:
    python scripts/isogg_nesting_report.py --tree yfull_tree.json --isogg-db isogg_snps_grch38.txt
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import click

from yallhap.isogg import ISOGGDatabase, ISOGGMapper, _fits_under, alias_names
from yallhap.tree import Tree

SAMPLE = 25


def _paths(label: str) -> list[list[str]]:
    """Single-letter step paths of a label's names, without "~" or bracketed old names."""
    names = [re.sub(r"\[.*\]", "", alias).rstrip("~") for alias in alias_names(label)]
    return [re.findall(r"[A-Z]+|[a-z]|[0-9]+", name) for name in names if "-" not in name]


def _is_deep_minus_one(label: str, parent: str) -> bool:
    """Whether `label` extends only the "~" parent's path minus its last step, by 2+ steps."""
    if "~" not in parent:
        return False
    for path in _paths(parent):
        for child in _paths(label):
            if (
                child[: len(path)] != path
                and child[: len(path) - 1] == path[:-1]
                and len(child) - len(path) >= 2
            ):
                return True
    return False


def _is_letter_boundary_prefix(label: str, parent: str) -> bool:
    """Whether the parent's name is a string prefix of `label` ending in a letter step."""
    prefix = re.sub(r"\[.*\]", "", parent).rstrip("~")
    name = re.sub(r"\[.*\]", "", label).rstrip("~")
    return (
        len(name) > len(prefix)
        and name.startswith(prefix)
        and prefix[-1:].islower()
        and name[len(prefix)].islower()
    )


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
    """Print JSON counts and samples of ISOGG labelling problems for a tree."""
    tree = Tree.from_json(tree_path)
    mapper = ISOGGMapper(tree, ISOGGDatabase.from_file(isogg_db))

    skipped: list[dict[str, str | None]] = []
    deep: list[dict[str, str | None]] = []
    tokenizer: list[dict[str, str | None]] = []
    inherited: list[dict[str, str | None]] = []
    nodes = 0
    for node in tree.iter_depth_first():
        nodes += 1
        label = mapper.to_isogg(node.name)
        parent = mapper.to_isogg(node.parent_name) if node.parent_name else None
        grandparent_name = tree.get(node.parent_name).parent_name if node.parent_name else None
        grandparent = mapper.to_isogg(grandparent_name) if grandparent_name else None

        own_labels = {
            hg
            for snp in mapper._parse_snps_from_node(node.name, node.snps)
            for hg in mapper._snp_to_isogg_all.get(snp, ())
        }
        if (
            label is not None
            and grandparent is not None
            and label not in own_labels
            and any(
                hg != grandparent and _fits_under(hg, grandparent, node.name) for hg in own_labels
            )
        ):
            skipped.append({"node": node.name, "label": label, "grandparent": grandparent})

        if label is not None and parent is not None and _is_deep_minus_one(label, parent):
            deep.append({"node": node.name, "label": label, "parent": parent})

        if parent is not None and label == parent:
            snps = mapper._parse_snps_from_node(node.name, node.snps)
            own_snp = node.name.split("-", 1)[1] if "-" in node.name else None
            refused = mapper._find_isogg_for_node_snps(snps, None, own_snp)
            if refused is not None and refused != parent:
                inherited.append({"node": node.name, "refused": refused, "label": label})
                if _is_letter_boundary_prefix(refused, parent):
                    tokenizer.append({"node": node.name, "refused": refused, "parent": parent})

    report = {
        "nodes": nodes,
        "skipped_own_label_count": len(skipped),
        "deep_minus_one_count": len(deep),
        "tokenizer_refusals_count": len(tokenizer),
        "inherited_count": len(inherited),
        "skipped_own_label": skipped[:SAMPLE],
        "deep_minus_one": deep[:SAMPLE],
        "tokenizer_refusals": tokenizer[:SAMPLE],
        "inherited": inherited[:SAMPLE],
    }
    click.echo(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
