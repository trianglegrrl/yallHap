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
  anchor_accepted: labels that do not fit under the parent's label (taken from a
      higher ancestor's label), with how many steps up from the parent's the split is
  largest_inherited_runs: the subtrees that share one label and hold the most nodes
      whose own label was refused; runs of 100 or more are flagged
  inherited: nodes whose own label was refused, so they took the parent's

Usage:
    python scripts/isogg_nesting_report.py --tree yfull_tree.json --isogg-db isogg_snps_grch38.txt
"""

from __future__ import annotations

import json
import re
from collections import Counter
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


def _fits(label: str, parent: str | None, node_name: str) -> bool:
    """Whether the label fits under the parent's, however deep a "~" match goes."""
    try:
        return _fits_under(label, parent, node_name, True)
    except TypeError:  # before the deep option existed
        return _fits_under(label, parent, node_name)


def _split_depth(label: str, parent: str) -> int:
    """Steps from the end of the parent's path back to where the label leaves it."""
    best = 99
    for path in _paths(parent):
        for child in _paths(label):
            common = 0
            while common < min(len(path), len(child)) and path[common] == child[common]:
                common += 1
            best = min(best, len(path) - common)
    return best


RUN_FLAG = 100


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
@click.option(
    "--ceiling",
    "ceilings",
    multiple=True,
    metavar="KEY=N",
    help="Exit 1 if the report's count KEY (e.g. skipped_own_label_count) exceeds N; repeatable",
)
def main(tree_path: Path, isogg_db: Path, ceilings: tuple[str, ...]) -> None:
    """Print JSON counts and samples of ISOGG labelling problems for a tree."""
    limits: dict[str, int] = {}
    for ceiling in ceilings:
        key, _, limit = ceiling.partition("=")
        if not limit.isdigit():
            raise click.BadParameter(f"{ceiling!r} is not KEY=N", param_hint="--ceiling")
        limits[key] = int(limit)
    tree = Tree.from_json(tree_path)
    mapper = ISOGGMapper(tree, ISOGGDatabase.from_file(isogg_db))

    skipped: list[dict[str, str | None]] = []
    deep: list[dict[str, str | None]] = []
    tokenizer: list[dict[str, str | None]] = []
    inherited: list[dict[str, str | None]] = []
    anchored: list[dict[str, str | int | None]] = []
    refused_nodes: set[str] = set()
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

        if label is not None and parent is not None and not _fits(label, parent, node.name):
            anchored.append(
                {
                    "node": node.name,
                    "label": label,
                    "parent": parent,
                    "split_depth": _split_depth(label, parent),
                }
            )

        if label is not None and parent is not None and _is_deep_minus_one(label, parent):
            deep.append({"node": node.name, "label": label, "parent": parent})

        if parent is not None and label == parent:
            snps = mapper._parse_snps_from_node(node.name, node.snps)
            own_snp = node.name.split("-", 1)[1] if "-" in node.name else None
            refused = mapper._find_isogg_for_node_snps(snps, None, own_snp)
            if refused is not None and refused != parent:
                inherited.append({"node": node.name, "refused": refused, "label": label})
                refused_nodes.add(node.name)
                if _is_letter_boundary_prefix(refused, parent):
                    tokenizer.append({"node": node.name, "refused": refused, "parent": parent})

    runs: list[dict[str, str | int | None]] = []
    for node in tree.iter_depth_first():
        label = mapper.to_isogg(node.name)
        parent = mapper.to_isogg(node.parent_name) if node.parent_name else None
        if label is None or label == parent:
            continue
        size = refused = 0
        stack = [node.name]
        while stack:
            current = stack.pop()
            size += 1
            refused += current in refused_nodes
            stack.extend(
                child.name
                for child in tree.get_children(current)
                if mapper.to_isogg(child.name) == label
            )
        if refused:
            runs.append({"node": node.name, "label": label, "nodes": size, "refused": refused})
    runs.sort(key=lambda run: -int(run["refused"] or 0))

    report = {
        "nodes": nodes,
        "skipped_own_label_count": len(skipped),
        "deep_minus_one_count": len(deep),
        "tokenizer_refusals_count": len(tokenizer),
        "inherited_count": len(inherited),
        "anchor_accepted_count": len(anchored),
        "anchor_split_depths": dict(
            sorted(Counter(int(a["split_depth"] or 0) for a in anchored).items())
        ),
        "runs_flagged": sum(1 for run in runs if int(run["refused"] or 0) >= RUN_FLAG),
        "largest_inherited_runs": runs[:10],
        "anchor_accepted": anchored[:SAMPLE],
        "skipped_own_label": skipped[:SAMPLE],
        "deep_minus_one": deep[:SAMPLE],
        "tokenizer_refusals": tokenizer[:SAMPLE],
        "inherited": inherited[:SAMPLE],
    }
    click.echo(json.dumps(report, indent=2))
    over = []
    for key, maximum in limits.items():
        if key not in report:
            raise click.BadParameter(f"the report has no {key!r}", param_hint="--ceiling")
        if int(report[key]) > maximum:  # type: ignore[call-overload]
            over.append(f"{key} {report[key]} exceeds its ceiling {maximum}")
    if over:
        raise click.ClickException("; ".join(over))


if __name__ == "__main__":
    main()
