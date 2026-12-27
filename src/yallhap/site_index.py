"""
The tree's nodes and evidence sites as arrays, for the array engine (yallhap.engine).

A site is one (branch, position) pair, as consistent_sites gives it: synonyms count once,
and a position whose synonyms disagree on the alleles is left out. Nodes are numbered in
the tree's own order (`tree.nodes`); sites are listed branch by branch, depth first, in
each branch's order, so a sum over them adds in the order the per-branch code does.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np

from yallhap.tree import Tree

# A SNP as the index needs it: its position and its (ancestral, derived) alleles
Marker = tuple[int, tuple[str, str]]
Array = np.ndarray[Any, np.dtype[Any]]


@dataclass(frozen=True)
class SiteIndex:
    """Every site of a tree on one reference build."""

    positions: Array  # the distinct positions, ascending
    pairs: tuple[tuple[str, str], ...]  # the distinct (ancestral, derived) pairs
    site_position: Array  # per site: index in positions
    site_node: Array  # per site: node number
    site_pair: Array  # per site: index in pairs
    n_sites: Array  # per node: how many sites its branch has

    @cached_property
    def at(self) -> dict[int, int]:
        """Position -> its index in positions."""
        return dict(zip(self.positions.tolist(), range(len(self.positions)), strict=True))

    def alleles(self) -> list[tuple[str, ...]]:
        """
        Per position, every allele the sites there use, the first site's ancestral first.
        """
        _, first = np.unique(self.site_position, return_index=True)
        found = [self.pairs[pair] for pair in self.site_pair[first].tolist()]
        out: list[tuple[str, ...]] = list(found)
        shared = np.bincount(self.site_position)[self.site_position] > 1
        sites = zip(
            self.site_position[shared].tolist(), self.site_pair[shared].tolist(), strict=True
        )
        for position, pair in sites:
            new = tuple(a for a in self.pairs[pair] if a not in out[position])
            if new:
                out[position] += new
        return out


def branch_names(snps: Iterable[str]) -> list[str]:
    """The SNP names on a tree branch; one entry can hold several, comma-separated."""
    return [name.strip() for group in snps for name in group.split(",")]


def _branch_sites(markers: list[Marker]) -> tuple[list[Marker], list[int]]:
    """One marker per position, and the positions whose markers disagree (consistent_sites)."""
    if len(markers) < 2:
        return markers, []
    first: dict[int, tuple[str, str]] = {}
    conflicts: dict[int, None] = {}
    for position, pair in markers:
        if first.setdefault(position, pair) != pair:
            conflicts[position] = None
    return [m for m in first.items() if m[0] not in conflicts], [p for p in first if p in conflicts]


def tree_sites(
    tree: Tree, markers: Mapping[str, Marker]
) -> tuple[dict[str, list[Marker]], dict[str, list[int]]]:
    """Each branch's sites, depth first, and its conflicting positions, from its SNPs' markers."""
    branches: dict[str, list[Marker]] = {}
    conflicts: dict[str, list[int]] = {}
    find = markers.get
    for node in tree.iter_depth_first():
        found = [m for name in branch_names(node.snps) if (m := find(name)) is not None]
        sites, conflicting = _branch_sites(found)
        if conflicting:
            conflicts[node.name] = conflicting
        if sites:
            branches[node.name] = sites
    return branches, conflicts


@dataclass(frozen=True)
class FlatSites:
    """
    A tree's sites as columns, branch by branch in the order they are summed in.

    This is what a SNP table stores, so that a run needn't work the sites out again.
    """

    node: Array  # per site: node number
    position: Array  # per site: its position on the reference
    ancestral: list[str]
    derived: list[str]
    conflicts: dict[str, list[int]]  # branch -> positions left out (polarity_conflicts)


def flatten(
    tree: Tree, branches: Mapping[str, list[Marker]], conflicts: dict[str, list[int]]
) -> FlatSites:
    """The sites of the tree's branches, in the order given, as columns."""
    number = {name: i for i, name in enumerate(tree.nodes)}
    node = [number[name] for name, sites in branches.items() for _ in sites]
    flat = [site for sites in branches.values() for site in sites]
    return FlatSites(
        node=np.array(node, dtype=np.int64),
        position=np.array([pos for pos, _ in flat], dtype=np.int64),
        ancestral=[pair[0] for _, pair in flat],
        derived=[pair[1] for _, pair in flat],
        conflicts=conflicts,
    )


def build_site_index(n_nodes: int, sites: FlatSites) -> SiteIndex:
    """The index of a tree of `n_nodes` nodes with these sites."""
    positions, site_position = np.unique(sites.position, return_inverse=True)
    pair_number: dict[tuple[str, str], int] = {}
    number = pair_number.setdefault
    site_pair = [
        number(pair, len(pair_number)) for pair in zip(sites.ancestral, sites.derived, strict=True)
    ]
    return SiteIndex(
        positions=positions,
        pairs=tuple(pair_number),
        site_position=site_position.reshape(-1),
        site_node=sites.node,
        site_pair=np.array(site_pair, dtype=np.int64),
        n_sites=np.bincount(sites.node, minlength=n_nodes),
    )


@dataclass(frozen=True)
class TreeArrays:
    """A tree's shape by node number (`tree.nodes` order)."""

    names: list[str]
    number: dict[str, int]
    parent: Array  # -1 for a node with no parent
    depth: Array
    levels: list[Array]  # the nodes at each distance below a parentless node, top first
    order: Array  # per node: its place in the depth-first order
    name_rank: Array  # per node: its place among the names in sorted order

    @classmethod
    def of(cls, tree: Tree) -> TreeArrays:
        names = list(tree.nodes)
        number = {name: i for i, name in enumerate(names)}
        nodes = tree.nodes.values()
        parent = np.array(
            [-1 if n.parent_name is None else number[n.parent_name] for n in nodes], dtype=np.int64
        )
        order = np.full(len(names), len(names), dtype=np.int64)
        for i, node in enumerate(tree.iter_depth_first()):
            order[number[node.name]] = i
        rank = np.empty(len(names), dtype=np.int64)
        rank[np.array(sorted(range(len(names)), key=names.__getitem__), dtype=np.int64)] = (
            np.arange(len(names))
        )
        return cls(
            names=names,
            number=number,
            parent=parent,
            depth=np.array([n.depth for n in nodes], dtype=np.int64),
            levels=_levels(parent),
            order=order,
            name_rank=rank,
        )

    def nearest(self, marked: Array) -> Array:
        """Per node, the nearest marked node at or above it, or -1."""
        found = np.where(marked, np.arange(len(marked)), -1)
        for level in self.levels[1:]:
            here = found[level]
            found[level] = np.where(here >= 0, here, found[self.parent[level]])
        return found


def _levels(parent: Array) -> list[Array]:
    """The node numbers by distance from a parentless node."""
    distance = np.where(parent < 0, 0, -1)
    pending = np.nonzero(distance < 0)[0]
    while len(pending):
        above = distance[parent[pending]]
        ready = above >= 0
        if not ready.any():
            raise ValueError("the tree has a cycle")
        distance[pending[ready]] = above[ready] + 1
        pending = pending[~ready]
    by_distance = np.argsort(distance, kind="stable")
    return np.split(by_distance, np.nonzero(np.diff(distance[by_distance]))[0] + 1)
