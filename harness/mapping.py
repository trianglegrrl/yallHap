"""
Place a tool's call, or a truth label, on the YFull tree for `hk`.

`hk` calls `yfull(tree_path)` with the scoring tree (the YFull JSON file) and gets the
parent of every node and a function from a name to a node, or None.

A name is placed in two steps:

1. by node name: the name is a node of the tree;
2. by defining SNP: the name is `<clade>-<SNP>`, and exactly one node lists that SNP
   (YFull separates a branch's mutations with "," and one mutation's synonyms with "/").
   If the tree has a node called `<clade>`, the SNP's node must be that node or below
   it; otherwise the name and the SNP disagree and the name is not placed.

Anything else is not placed, and `hk` counts it as unplaceable. That includes a SNP two
nodes list, a SNP name the tree does not have (a `.1` or `.2` suffix is part of the
name and is not dropped), and a long name such as ISOGG's that is not a node name.

Standard library only; nothing here imports yallhap.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from pathlib import Path

ROOT = "ROOT"  # the root of YFull's file has an empty id
_NOT_UNIQUE = ""  # marks a SNP that more than one node lists


def _snp_names(listed: object) -> list[str]:
    """The names in a node's `snps` text: "M1, M9/P9" gives M1, M9 and P9."""
    if not isinstance(listed, str):
        return []
    parts = listed.replace("/", ",").split(",")
    return [name for name in (part.strip() for part in parts) if name]


def read_tree(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    """(node -> parent, SNP -> the one node that lists it) from YFull's nested JSON."""
    top = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(top, dict) or not isinstance(top.get("children"), list):
        raise ValueError(f"{path}: not a YFull tree: the top has no list of children")
    parent: dict[str, str] = {}
    by_snp: dict[str, str] = {}
    waiting = [(child, ROOT) for child in top["children"]]
    while waiting:  # a loop, not recursion: the tree is deeper than Python's limit allows
        node, above = waiting.pop()
        name = node.get("id") if isinstance(node, dict) else None
        if not isinstance(name, str) or not name:
            raise ValueError(f"{path}: a node below {above} has no id")
        if name in parent or name == ROOT:
            raise ValueError(f"{path}: node {name} is in the tree more than once")
        parent[name] = above
        for snp in _snp_names(node.get("snps")):
            by_snp[snp] = name if by_snp.get(snp, name) == name else _NOT_UNIQUE
        waiting.extend((child, name) for child in node.get("children") or [])
    return parent, by_snp


def _at_or_below(node: str, clade: str, parent: Mapping[str, str]) -> bool:
    current: str | None = node
    while current is not None and current != clade:
        current = parent.get(current)
    return current == clade


def place(name: str, parent: Mapping[str, str], by_snp: Mapping[str, str]) -> str | None:
    """The node a name stands for, or None."""
    name = name.strip()
    if name in parent:
        return name
    clade, dash, snp = name.rpartition("-")
    node = by_snp.get(snp) if dash else None
    if not node:
        return None
    if clade in parent and not _at_or_below(node, clade, parent):
        return None
    return node


def yfull(tree_path: Path) -> tuple[dict[str, str], Callable[[str], str | None]]:
    """What `hk` scores with: the parent map and the placing function."""
    parent, by_snp = read_tree(tree_path)

    def node_of(name: str) -> str | None:
        return place(name, parent, by_snp)

    return parent, node_of
