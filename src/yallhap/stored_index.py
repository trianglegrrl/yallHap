"""
A tree's site index and shape as bytes, which a SNP table keeps (yallhap.snp_table).

Working the index out from a tree and a SNP database takes longer than the rest of a
classifier's start, and gives the same arrays each time. A table holds them as written
here: every array as little-endian 64-bit integers, and the allele pairs and the
positions left out for conflicting alleles as tab-separated lines.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np

from yallhap.site_index import Array, FlatSites, SiteIndex, TreeArrays, build_site_index
from yallhap.tree import Tree

SITE_ARRAYS = ("positions", "site_position", "site_node", "site_pair", "n_sites")
TREE_ARRAYS = ("parent", "depth", "order", "name_rank", "by_level", "level_sizes")
TEXTS = ("pairs", "conflicts")
SECTIONS = (*TEXTS, *SITE_ARRAYS, *TREE_ARRAYS)
_STORED = np.dtype("<i8")


@dataclass(frozen=True)
class StoredIndex:
    """What a classifier works out from a tree and its SNPs before it can read a sample."""

    index: SiteIndex
    tree: TreeArrays
    conflicts: dict[str, list[int]]  # branch -> positions left out (polarity_conflicts)


def compute(tree: Tree, sites: FlatSites) -> StoredIndex:
    """The index of a tree with these sites, worked out."""
    return StoredIndex(
        build_site_index(len(tree.nodes), sites), TreeArrays.of(tree), sites.conflicts
    )


def _lines(rows: Iterable[tuple[object, object]]) -> bytes:
    return "".join(f"{a}\t{b}\n" for a, b in rows).encode("utf-8")


def _pairs(text: bytes) -> list[tuple[str, str]]:
    """The two fields of each line; ValueError if a line doesn't have two."""
    found = [tuple(line.split("\t")) for line in text.decode("utf-8").splitlines()]
    if any(len(pair) != 2 for pair in found):
        raise ValueError("its lines aren't whole")
    return found  # type: ignore[return-value]


def pack(stored: StoredIndex) -> dict[str, bytes]:
    """Each section's bytes, by name (SECTIONS)."""
    index, tree = stored.index, stored.tree
    if any("\t" in allele or "\n" in allele for pair in index.pairs for allele in pair):
        raise ValueError("an allele has a tab or line break in it")
    left_out = [
        (tree.number[name], position)
        for name, positions in stored.conflicts.items()
        for position in positions
    ]
    arrays = {name: getattr(index, name) for name in SITE_ARRAYS}
    arrays |= {name: getattr(tree, name) for name in TREE_ARRAYS[:4]}
    arrays["by_level"] = np.concatenate(tree.levels) if tree.levels else np.zeros(0, _STORED)
    arrays["level_sizes"] = np.array([len(level) for level in tree.levels], dtype=_STORED)
    packed = {"pairs": _lines(index.pairs), "conflicts": _lines(left_out)}
    return packed | {name: np.asarray(a).astype(_STORED).tobytes() for name, a in arrays.items()}


def _array(section: bytes) -> Array:
    if len(section) % _STORED.itemsize:
        raise ValueError("an array isn't whole")
    return np.frombuffer(section, dtype=_STORED).astype(np.int64, copy=False)


def _within(values: Array, limit: int) -> bool:
    return not len(values) or (int(values.min()) >= 0 and int(values.max()) < limit)


def unpack(sections: dict[str, bytes], names: list[str]) -> StoredIndex:
    """
    The index a table's sections hold, for the tree whose nodes have these names.

    Raises:
        ValueError: If the sections aren't whole or don't fit each other or the tree
    """
    a = {name: _array(sections[name]) for name in (*SITE_ARRAYS, *TREE_ARRAYS)}
    pairs = tuple(_pairs(sections["pairs"]))
    n, n_sites = len(names), len(a["site_node"])
    per_node = ("n_sites", "parent", "depth", "order", "name_rank", "by_level")
    fits = (
        all(len(a[name]) == n for name in per_node)
        and len(a["site_position"]) == len(a["site_pair"]) == n_sites
        and int(a["level_sizes"].sum()) == n
        and _within(a["site_node"], n)
        and _within(a["site_position"], len(a["positions"]))
        and _within(a["site_pair"], len(pairs))
        and _within(a["by_level"], n)
        and _within(a["parent"] + 1, n + 1)
        and bool(np.all(a["positions"][1:] > a["positions"][:-1]))
    )
    if not fits:
        raise ValueError("its index isn't the tree's")
    conflicts: dict[str, list[int]] = {}
    for number, position in _pairs(sections["conflicts"]):
        conflicts.setdefault(names[int(number)], []).append(int(position))
    index = SiteIndex(
        positions=a["positions"],
        pairs=pairs,
        site_position=a["site_position"],
        site_node=a["site_node"],
        site_pair=a["site_pair"],
        n_sites=a["n_sites"],
    )
    levels = np.split(a["by_level"], np.cumsum(a["level_sizes"])[:-1]) if n else []
    tree = TreeArrays(
        names=names,
        number={name: i for i, name in enumerate(names)},
        parent=a["parent"],
        depth=a["depth"],
        levels=levels,
        order=a["order"],
        name_rank=a["name_rank"],
    )
    return StoredIndex(index, tree, conflicts)
