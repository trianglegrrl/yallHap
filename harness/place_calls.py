#!/usr/bin/env python3
"""
Place yhaplo's, Yleaf's and HaploGrouper's calls on the YFull tree, man by man, for the
`pairs` analysis of harness/bench.toml.

`hk` gives a mapping one printed name and nothing else. These three tools need more than
the name: yhaplo's marker may be listed by YFull under another name and is then found by
its position; Yleaf prints the markers it saw beside the call; and HaploGrouper prints an
ISOGG long name, which is placed by the markers it reports the man as carrying. So each
tool's wrapper runs this script after the tool. It writes a table, `placed.tsv`, with one
row a man: the tool's call as printed, the YFull node, and a status. harness/pairs_parsers.py
reads the table, and harness/mapping.py then places the node name, which is a node.

The rules are those of the yallHap 2.3 preprint's father-son test (`collect.py` in its
results archive, doi:10.5281/zenodo.25765788; DEVIATIONS.md entries 9, 10, 18 and 25):

1. a label that is a node of the tree is that node;
2. else the label's marker, by name, where exactly one node that lists it begins with
   the capital letters the label begins with;
3. else (yhaplo) the marker's GRCh37 position, under the same condition;
4. else the next label the tool gives (yhaplo's representative marker, Yleaf's markers);
5. else the clade the label names. A joint clade (BT, CT, ...) or a clade of haplogroup A
   is the tool's own answer and is `placed`; a single letter is a fallback with its own
   status, `clade`, which the parser gives `hk` as a call that cannot be placed.

HaploGrouper: the deepest node among the derived markers of the called haplogroup, if
all those nodes lie on one line of descent; else the same for its parent, and so on up;
else rule 5.

The GRCh37 positions of YFull's markers are read from the project's copy of YBrowse's
table as yallHap reads it (`HaplogroupClassifier._build_position_index` in yallHap 2.3.1).
That file is private and is named on the command line; nothing of it is written out.

Standard library only; nothing here imports yallhap, the tool under test. Usage:

    python3 -I harness/place_calls.py yhaplo --tree T --snps-grch37 S --samples L \\
        --out placed.tsv --yhaplo-out DIR [--yhaplo-snps-sha256 X]
    python3 -I harness/place_calls.py yleaf --tree T --samples L --out placed.tsv \\
        --yleaf-table hg_prediction.hg
    python3 -I harness/place_calls.py haplogrouper --tree T --snps-grch37 S --samples L \\
        --out placed.tsv --haplogrouper-table out.txt --vcf IN.vcf.gz --build b38 \\
        --haplogrouper-tree F --loci-b37 F --loci-b38 F
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
import time
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import IO, NamedTuple, cast

ROOT = "ROOT"  # the root of YFull's file has an empty id
NO_NODE = "NA"
PLACED, CLADE, UNPLACED, NO_CALL = "placed", "clade", "unplaced", "no_call"
STATUSES = (PLACED, CLADE, UNPLACED, NO_CALL)
NONE_LABELS = frozenset({"", "NA", "nan", "None"})

TABLE_HEADER = ("sample", "raw", "node", "status")
TABLE_END = "#rows"

YBROWSE_SEQIDS = {  # yallhap.snps._YBROWSE_SEQIDS: seqid -> build
    "chry": "grch38",
    "y": "grch38",
    "hg38chry": "grch38",
    "hg19chry": "grch37",
    "t2tchry": "t2t",
}
BASES = frozenset("ACGT")

YHAPLO_GLOB = "haplogroups.*.txt"
YHAPLO_FIELDS = 4
YHAPLO_ROOT = "A"  # the root of yhaplo's tree: no branch was reached
YHAPLO_SNPS = "isogg.snps.unique.2016.01.04.txt"

YLEAF_COLUMNS = ("Sample_name", "Hg", "Hg_marker")

HAPLOGROUPER_ID, HAPLOGROUPER_CALL = "ID", "Haplogroup"
HAPLOGROUPER_ROOT = "YRoot"
HAPLOGROUPER_LOCI_COLUMNS = ("mismatchLoci", "backMutLoci", "thirdAlleleLoci")
BUILDS = ("b37", "b38")

_JOINT_A = re.compile(r"^(A0-T|A[0-9a-z]*)(?:-|$)")
_CAPITALS = re.compile("[A-Z]*")
_YLEAF_EXCLUSIONS = re.compile(r"\*?\(.*\)$")
_SEPARATORS = re.compile(r"[;,/ ]+")
_NOT_DERIVED = re.compile(r"\]([A-Za-z]*?)(\d+)([A-Za-z]+)$")
_NUMBER_SUFFIX = re.compile(r"\.\d+$")


class PlaceError(ValueError):
    """A file is cut, malformed or not what the placement was written for."""


class Placed(NamedTuple):
    sample: str
    raw: str
    node: str
    status: str


class Locus(NamedTuple):
    name: str
    b37: int
    b38: int
    derived: str


@dataclass(frozen=True)
class YTree:
    """YFull's tree: each node's parent and depth, and the nodes that list each SNP."""

    parent: Mapping[str, str | None]
    depth: Mapping[str, int]
    by_snp: Mapping[str, frozenset[str]]
    snps_of: Mapping[str, tuple[str, ...]]


@dataclass(frozen=True)
class HaploGrouperData:
    """HaploGrouper's tree (child -> parent) and each haplogroup's markers."""

    parent: Mapping[str, str]
    loci: Mapping[str, tuple[Locus, ...]]


# --- the tree -----------------------------------------------------------------------------


def _snp_names(listed: object) -> tuple[str, ...]:
    """The names in a node's `snps`: "M1, M9/P9" gives M1, M9 and P9, in that order."""
    groups = [listed] if isinstance(listed, str) else listed if isinstance(listed, list) else []
    parts = (part for group in groups if isinstance(group, str) for part in _split_group(group))
    return tuple(name for name in (part.strip() for part in parts) if name)


def _split_group(group: str) -> list[str]:
    return group.replace("/", ",").split(",")


def read_tree(path: Path) -> YTree:
    """YFull's nested JSON, read as yallhap.tree.Tree reads it."""
    top = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(top, dict) or not isinstance(top.get("children"), list):
        raise PlaceError(f"{path}: not a YFull tree: the top has no list of children")
    parent: dict[str, str | None] = {ROOT: None}
    depth = {ROOT: 0}
    snps_of = {ROOT: _snp_names(top.get("snps"))}
    waiting = [(child, ROOT) for child in top["children"]]
    while waiting:  # a loop, not recursion: the tree is deep
        node, above = waiting.pop()
        name = node.get("id") if isinstance(node, dict) else None
        if not isinstance(name, str) or not name:
            raise PlaceError(f"{path}: a node below {above} has no id")
        if name in parent:
            raise PlaceError(f"{path}: node {name} is in the tree more than once")
        parent[name], depth[name] = above, depth[above] + 1
        snps_of[name] = _snp_names(node.get("snps"))
        waiting.extend((child, name) for child in node.get("children") or [])
    by_snp: dict[str, set[str]] = {}
    for name, snps in snps_of.items():
        for snp in snps:
            by_snp.setdefault(snp, set()).add(name)
    return YTree(parent, depth, {snp: frozenset(nodes) for snp, nodes in by_snp.items()}, snps_of)


def path_to_root(tree: YTree, node: str) -> list[str]:
    """The node, its parent and so on to the root."""
    path: list[str] = []
    current: str | None = node
    while current is not None:
        path.append(current)
        current = tree.parent[current]
    return path


# --- GRCh37 positions of the tree's markers -----------------------------------------------


def _site(row: Mapping[str, str | None]) -> tuple[str, int, str, str] | None:
    """(name, position, ancestral, derived) of a YBrowse row, as yallhap's
    SNPDatabase._parse_ybrowse_gff_row reads it; None for a row it does not load."""
    ancestral = (row.get("allele_anc") or "").strip()
    derived = (row.get("allele_der") or "").strip()
    if ancestral not in BASES or derived not in BASES:
        return None
    try:
        position = int((row.get("start") or "").strip())
    except ValueError:
        return None
    name = (row.get("Name") or "").strip() or (row.get("ID") or "").strip()
    return (name, position, ancestral, derived) if name else None


def _table_rows(path: Path) -> Iterator[dict[str, str | None]]:
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or reader.fieldnames[0] != "seqid":
            raise PlaceError(f"{path.name}: not YBrowse's table: the first column is not seqid")
        yield from reader


def _grch37_sites(path: Path, names: frozenset[str]) -> dict[str, tuple[int, str, str]]:
    """name -> (GRCh37 position, ancestral, derived) for the names the tree lists.

    As yallhap loads the table: the first loaded row of a name is the name's, whatever
    build it is on, so a name whose first row is on another build has no GRCh37 position.
    """
    first: dict[str, tuple[int, str, str] | None] = {}
    for row in _table_rows(path):
        build = YBROWSE_SEQIDS.get((row.get("seqid") or "").strip().lower())
        site = _site(row) if build else None
        if site is None:
            continue
        name, position, ancestral, derived = site
        if ancestral == derived or name not in names or name in first:
            continue
        first[name] = (position, ancestral, derived) if build == "grch37" else None
    return {name: found for name, found in first.items() if found is not None}


def _node_positions(snps: Iterable[str], sites: Mapping[str, tuple[int, str, str]]) -> set[int]:
    """One node's positions (yallhap.snps.consistent_sites): a position whose synonyms
    disagree on the alleles is left out."""
    alleles: dict[int, set[tuple[str, str]]] = {}
    for name in snps:
        if name in sites:
            position, ancestral, derived = sites[name]
            alleles.setdefault(position, set()).add((ancestral, derived))
    return {position for position, seen in alleles.items() if len(seen) == 1}


def read_positions(table: Path, tree: YTree) -> dict[int, frozenset[str]]:
    """GRCh37 position -> the tree nodes with a marker there, from YBrowse's table."""
    sites = _grch37_sites(Path(table), frozenset(tree.by_snp))
    index: dict[int, set[str]] = {}
    for node, snps in tree.snps_of.items():
        for position in _node_positions(snps, sites):
            index.setdefault(position, set()).add(node)
    if not index:
        raise PlaceError(f"{Path(table).name}: no SNP of the tree has a GRCh37 position in it")
    return {position: frozenset(nodes) for position, nodes in index.items()}


# --- the rules ----------------------------------------------------------------------------


def split_label(label: str) -> tuple[str, str]:
    """(clade as the tool names it, marker): "A0-T-L1089" gives ("A0-T", "L1089") and
    "R-M269" gives ("R", "M269")."""
    match = _JOINT_A.match(label)
    clade = match.group(1) if match else label.split("-", 1)[0]
    return clade, label[len(clade) + 1 :]


def capitals(name: str) -> str:
    """The capital letters a name begins with; the root is its own."""
    if name.startswith(ROOT):
        return ROOT
    match = _CAPITALS.match(name)
    return match.group(0) if match else ""


@dataclass(frozen=True)
class Placer:
    """The tree and the position index, and the rules that use them."""

    tree: YTree
    positions: Mapping[int, frozenset[str]]

    def candidate(self, label: str, nodes: Iterable[str]) -> str | None:
        """The one node of these that begins with the capitals the label begins with."""
        wanted = capitals(label)
        hits = {node for node in nodes if capitals(node) == wanted}
        return hits.pop() if len(hits) == 1 else None

    def by_marker(self, label: str, marker: str) -> str | None:
        return self.candidate(label, self.tree.by_snp.get(marker, ()))

    def by_position(self, label: str, position: int) -> str | None:
        return self.candidate(label, self.positions.get(position, ()))

    def named_clade(self, label: str) -> tuple[str | None, str | None]:
        """(node, status) of the clade a label names: a joint clade or a clade of A is the
        tool's own answer, a single letter a fallback."""
        clade = split_label(label)[0]
        of_a = clade.startswith("A")
        names = [clade[:end] for end in range(len(clade), 1, -1)] if of_a else [capitals(clade)]
        node = next((name for name in names if name in self.tree.parent), None)
        if node is None:
            return None, None
        return node, PLACED if len(capitals(clade)) > 1 or of_a else CLADE

    def place(
        self, *labels: str | None, positions: Sequence[tuple[str, int]] = ()
    ) -> tuple[str, str]:
        """(node, status) by node name, marker name, marker position, then the clade named.

        The first label is tried by name and then by `positions`, each a (label, GRCh37
        position); then the other labels by name.
        """
        given = [
            lab.strip().rstrip("~*") for lab in labels if lab and lab.strip() not in NONE_LABELS
        ]
        if not given:
            return NO_NODE, NO_CALL
        for index, label in enumerate(given):
            if label in self.tree.parent:
                return label, PLACED
            if node := self.by_marker(label, split_label(label)[1]):
                return node, PLACED
            for other, position in positions if index == 0 else ():
                if node := self.by_position(other, position):
                    return node, PLACED
        clade, status = self.named_clade(given[0])
        return (clade, status) if clade and status else (NO_NODE, UNPLACED)

    def place_yhaplo(
        self, observed: str, representative: str, where: Mapping[str, int]
    ) -> tuple[str, str]:
        """A yhaplo call: its observed marker, that marker's position, then its
        representative marker. `where` is yhaplo's own list of marker positions."""
        if observed == YHAPLO_ROOT:
            return NO_NODE, NO_CALL
        positions = [
            (label, position)
            for label in (observed, representative)
            if (position := where.get(split_label(label)[1]))
        ]
        return self.place(observed, representative, positions=positions)


# --- reading a tool's output --------------------------------------------------------------


def _whole_lines(path: Path) -> list[str]:
    """The lines of a text file that ends with a line break and is not empty."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as error:
        raise PlaceError(f"{path.name} cannot be read ({type(error).__name__})") from None
    if not text.endswith("\n"):
        raise PlaceError(f"{path.name} is empty or its last line is cut")
    return text.splitlines()


def _table(path: Path, needed: Sequence[str]) -> list[dict[str, str]]:
    """The rows of a tab-separated table with a header, each as wide as the header."""
    header, *lines = _whole_lines(path)
    names = header.split("\t")
    if any(names.count(column) != 1 for column in needed):
        raise PlaceError(f"{path.name}: line 1 needs one column each of {', '.join(needed)}")
    rows = []
    for number, line in enumerate(lines, start=2):
        fields = line.split("\t")
        if len(fields) != len(names):
            raise PlaceError(f"{path.name}: line {number}: {len(fields)} columns, not {len(names)}")
        rows.append(dict(zip(names, fields, strict=True)))
    return rows


def read_yhaplo_positions(path: Path) -> dict[str, int]:
    """Marker -> GRCh37 position from yhaplo's isogg.snps.unique file, as the preprint
    read it: by the first field, and by the whole last field where no first field is it."""
    where: dict[str, int] = {}
    for number, line in enumerate(_whole_lines(path), start=1):
        fields = line.split()
        if len(fields) < 3 or not fields[2].isdigit():
            raise PlaceError(f"{path.name}: line {number}: no marker and position")
        where[fields[0]] = int(fields[2])
        where.setdefault(fields[-1], int(fields[2]))
    return where


def _yhaplo_snps(folder: Path, sha256: str | None) -> dict[str, int]:
    path = folder / YHAPLO_SNPS
    if not path.is_file():
        raise PlaceError(f"yhaplo's output has no {YHAPLO_SNPS}")
    found = hashlib.sha256(path.read_bytes()).hexdigest()
    if sha256 is not None and found != sha256:
        raise PlaceError(f"{YHAPLO_SNPS}: sha256 is {found}, not {sha256}")
    return read_yhaplo_positions(path)


def yhaplo_rows(folder: Path, placer: Placer, snps_sha256: str | None = None) -> list[Placed]:
    """yhaplo's haplogroups file, placed; the marker positions come from the list yhaplo
    writes beside it."""
    found = sorted(folder.glob(YHAPLO_GLOB)) if folder.is_dir() else []
    if len(found) != 1:
        raise PlaceError(f"{len(found)} files named {YHAPLO_GLOB}, not 1")
    where = _yhaplo_snps(folder, snps_sha256)
    rows = []
    for number, line in enumerate(_whole_lines(found[0]), start=1):
        fields = line.split()
        if len(fields) != YHAPLO_FIELDS:
            raise PlaceError(f"{found[0].name}: line {number}: not {YHAPLO_FIELDS} fields")
        sample, observed, representative = fields[:3]
        rows.append(Placed(sample, observed, *placer.place_yhaplo(observed, representative, where)))
    return rows


def yleaf_labels(haplogroup: str, markers: str) -> tuple[str, ...]:
    """The labels of a Yleaf call: the haplogroup without its `*(x...)` exclusions, then
    each marker Yleaf lists, under the haplogroup's letters."""
    raw = haplogroup or "NA"
    base = _YLEAF_EXCLUSIONS.sub("", raw).rstrip("*")
    if base in NONE_LABELS:
        return (base,)
    letters = base.split("-")[0]
    listed = [name for name in _SEPARATORS.split(markers or "") if name]
    return (base, *(f"{letters}-{name}" for name in listed if not name.startswith("etc")))


def yleaf_rows(path: Path, placer: Placer) -> list[Placed]:
    """Yleaf's hg_prediction.hg, placed."""
    rows = []
    for row in _table(path, YLEAF_COLUMNS):
        sample, haplogroup = row["Sample_name"], row["Hg"]
        if not sample:
            raise PlaceError(f"{path.name}: a row has no sample")
        node, status = placer.place(*yleaf_labels(haplogroup, row["Hg_marker"]))
        rows.append(Placed(sample, haplogroup or "NA", node, status))
    return rows


# --- HaploGrouper -------------------------------------------------------------------------


def _tab_rows(path: Path) -> list[list[str]]:
    return [line.split("\t") for line in _whole_lines(path)]


def _loci(b37: Path, b38: Path) -> dict[str, tuple[Locus, ...]]:
    """Each haplogroup's markers from the two locus files, which list the same markers in
    the same order: name, position, derived allele, haplogroup; one header line."""
    old, new = _tab_rows(b37)[1:], _tab_rows(b38)[1:]
    if len(old) != len(new):
        raise PlaceError(f"{b37.name} has {len(old)} rows and {b38.name} has {len(new)}")
    loci: dict[str, list[Locus]] = {}
    for number, (a, b) in enumerate(zip(old, new, strict=True), start=2):
        if len(a) < 4 or len(b) < 4 or not (a[1].isdigit() and b[1].isdigit()):
            raise PlaceError(f"{b37.name} or {b38.name}: line {number} is not a marker")
        if (a[0], a[3]) != (b[0], b[3]):
            raise PlaceError(f"line {number} of the two locus files is not the same marker")
        loci.setdefault(a[3], []).append(Locus(a[0], int(a[1]), int(b[1]), a[2]))
    return {haplogroup: tuple(found) for haplogroup, found in loci.items()}


def read_haplogrouper_data(tree: Path, loci_b37: Path, loci_b38: Path) -> HaploGrouperData:
    rows = _tab_rows(tree)
    parent = {row[0]: row[1] for row in rows if len(row) > 1 and row[1]}
    if not parent:
        raise PlaceError(f"{tree.name}: no haplogroup with a parent")
    return HaploGrouperData(parent, _loci(loci_b37, loci_b38))


def not_derived(row: Mapping[str, str]) -> set[tuple[int, str]]:
    """(position, derived allele) of every marker on the called path that HaploGrouper
    says the man does not carry as derived: a mismatch, a back mutation, a third allele."""
    found = set()
    for column in HAPLOGROUPER_LOCI_COLUMNS:
        for entry in row[column].split(":"):
            if match := _NOT_DERIVED.search(entry):
                found.add((int(match.group(2)), match.group(3)))
    return found


def _marker_node(placer: Placer, haplogroup: str, locus: Locus) -> str | None:
    """The YFull node of one of HaploGrouper's markers: by each of its names, also without
    a `.1` suffix, then by its GRCh37 position."""
    for part in _SEPARATORS.split(locus.name):
        for name in (part, _NUMBER_SUFFIX.sub("", part)):
            if name and (node := placer.by_marker(haplogroup, name)):
                return node
    return placer.by_position(haplogroup, locus.b37)


def _derived_nodes(
    placer: Placer,
    data: HaploGrouperData,
    haplogroup: str,
    build: str,
    sites: set[int] | frozenset[int],
    excluded: set[tuple[int, str]],
) -> set[str]:
    nodes = set()
    for locus in data.loci.get(haplogroup, ()):
        position = locus.b37 if build == "b37" else locus.b38
        if position not in sites or (position, locus.derived) in excluded:
            continue
        if node := _marker_node(placer, haplogroup, locus):
            nodes.add(node)
    return nodes


def place_haplogrouper(
    placer: Placer,
    data: HaploGrouperData,
    row: Mapping[str, str],
    build: str,
    sites: set[int] | frozenset[int],
) -> tuple[str, str, int]:
    """(node, status, levels climbed) of a HaploGrouper call.

    `sites` holds every position of the file HaploGrouper read, in `build`: a marker
    there that is not listed as a mismatch, a back mutation or a third allele is one the
    man carries as derived.
    """
    if build not in BUILDS:
        raise PlaceError(f"the build is {build}, not one of {', '.join(BUILDS)}")
    called = row[HAPLOGROUPER_CALL]
    if called == HAPLOGROUPER_ROOT:
        return NO_NODE, NO_CALL, 0
    excluded = not_derived(row)
    haplogroup: str | None = called
    climbed = 0
    while haplogroup and haplogroup != HAPLOGROUPER_ROOT:
        nodes = _derived_nodes(placer, data, haplogroup, build, sites, excluded)
        if nodes:
            deepest = max(nodes, key=lambda node: placer.tree.depth[node])
            if nodes <= set(path_to_root(placer.tree, deepest)):
                return deepest, PLACED, climbed
        haplogroup = data.parent.get(haplogroup)
        climbed += 1
    clade, status = placer.named_clade(called.split(" ")[0])
    return (clade, status, climbed) if clade and status else (NO_NODE, UNPLACED, climbed)


def haplogrouper_rows(
    path: Path,
    placer: Placer,
    data: HaploGrouperData,
    build: str,
    sites: set[int] | frozenset[int],
) -> list[Placed]:
    """HaploGrouper's table (run with -m), placed."""
    needed = (HAPLOGROUPER_ID, HAPLOGROUPER_CALL, *HAPLOGROUPER_LOCI_COLUMNS)
    rows = []
    for row in _table(path, needed):
        sample, called = row[HAPLOGROUPER_ID], row[HAPLOGROUPER_CALL]
        if not sample or not called:
            raise PlaceError(f"{path.name}: a row has no sample or no haplogroup")
        node, status, _climbed = place_haplogrouper(placer, data, row, build, sites)
        rows.append(Placed(sample, called, node, status))
    return rows


def _open_vcf(path: Path) -> IO[bytes]:
    with open(path, "rb") as handle:
        packed = handle.read(2) == b"\x1f\x8b"
    return cast(IO[bytes], gzip.open(path, "rb")) if packed else open(path, "rb")


def read_sites(vcf: Path) -> set[int]:
    """Every POS of a VCF, plain or compressed."""
    sites = set()
    with _open_vcf(vcf) as handle:
        for number, line in enumerate(handle, start=1):
            if line.startswith(b"#"):
                continue
            fields = line[:200].split(b"\t", 2)
            if len(fields) < 3 and not line.endswith(b"\n"):
                raise PlaceError(f"{vcf.name}: line {number} is cut")
            if len(fields) < 2 or not fields[1].strip().isdigit():
                raise PlaceError(f"{vcf.name}: line {number} has no position")
            sites.add(int(fields[1]))
    if not sites:
        raise PlaceError(f"{vcf.name}: no record")
    return sites


# --- the table ----------------------------------------------------------------------------


def read_samples(path: Path) -> tuple[str, ...]:
    """A sample list as `hk` reads it: the non-empty lines."""
    lines = path.read_text(encoding="utf-8").splitlines()
    return tuple(line.strip() for line in lines if line.strip())


def _check_complete(rows: Sequence[Placed], expected: Sequence[str]) -> None:
    """The men are exactly the sample list, each once. Counts only: an id that is not in
    the list may be another person's."""
    seen = Counter(row.sample for row in rows)
    wanted = set(expected)
    missing = sum(1 for sample in wanted if sample not in seen)
    repeated = sum(1 for count in seen.values() if count > 1)
    unknown = sum(1 for sample in seen if sample not in wanted)
    if missing or repeated or unknown:
        raise PlaceError(
            f"the tool's rows are not the sample list: {missing} missing, {repeated} repeated, "
            f"{unknown} not in the list"
        )


def check_nodes(rows: Iterable[Placed], tree: YTree) -> None:
    """A row with a node names a node below the root; any other row names none."""
    for row in rows:
        has_node = row.status in (PLACED, CLADE)
        if row.status not in STATUSES:
            raise PlaceError("a row has a status that is not one of the four")
        if has_node and (row.node == ROOT or row.node not in tree.parent):
            raise PlaceError("a placed row names no node below the root")
        if not has_node and row.node != NO_NODE:
            raise PlaceError("a row without a node names one")


def write_table(rows: Sequence[Placed], expected: Sequence[str], out: Path) -> None:
    """Write the table: a header, one row a man, and the number of rows at the end, so
    that a table cut at the end of a row does not look whole. Never overwritten."""
    _check_complete(rows, expected)
    for row in rows:
        if any(len(value.splitlines()) != 1 or "\t" in value for value in row):
            raise PlaceError("a value is empty or holds a tab or a line break")
    lines = ["\t".join(TABLE_HEADER), *("\t".join(row) for row in rows)]
    lines.append(f"{TABLE_END}\t{len(rows)}")
    try:
        with open(out, "x", encoding="utf-8") as handle:
            handle.write("\n".join(lines) + "\n")
    except FileExistsError:
        raise PlaceError(f"{out.name} exists and is not overwritten") from None


# --- the command --------------------------------------------------------------------------


def _arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    tools = parser.add_subparsers(dest="tool", required=True)
    for name in ("yhaplo", "yleaf", "haplogrouper"):
        tool = tools.add_parser(name)
        tool.add_argument("--tree", type=Path, required=True, help="YFull's tree, JSON")
        tool.add_argument("--samples", type=Path, required=True, help="the dataset's sample list")
        tool.add_argument("--out", type=Path, required=True, help="the table to write")
        if name != "yleaf":
            tool.add_argument("--snps-grch37", type=Path, required=True, help="YBrowse's table")
    yhaplo, yleaf, haplogrouper = (tools.choices[n] for n in ("yhaplo", "yleaf", "haplogrouper"))
    yhaplo.add_argument("--yhaplo-out", type=Path, required=True, help="yhaplo's -o directory")
    yhaplo.add_argument("--yhaplo-snps-sha256", help=f"the sha256 {YHAPLO_SNPS} must have")
    yleaf.add_argument("--yleaf-table", type=Path, required=True, help="hg_prediction.hg")
    haplogrouper.add_argument("--haplogrouper-table", type=Path, required=True)
    haplogrouper.add_argument("--vcf", type=Path, required=True, help="the file it read")
    haplogrouper.add_argument("--build", choices=BUILDS, required=True)
    haplogrouper.add_argument("--haplogrouper-tree", type=Path, required=True)
    haplogrouper.add_argument("--loci-b37", type=Path, required=True)
    haplogrouper.add_argument("--loci-b38", type=Path, required=True)
    return parser.parse_args(argv)


def _rows(args: argparse.Namespace, tree: YTree) -> list[Placed]:
    if args.tool == "yleaf":
        return yleaf_rows(args.yleaf_table, Placer(tree, {}))
    placer = Placer(tree, read_positions(args.snps_grch37, tree))
    if args.tool == "yhaplo":
        return yhaplo_rows(args.yhaplo_out, placer, args.yhaplo_snps_sha256)
    data = read_haplogrouper_data(args.haplogrouper_tree, args.loci_b37, args.loci_b38)
    sites = read_sites(args.vcf)
    return haplogrouper_rows(args.haplogrouper_table, placer, data, args.build, sites)


def main(argv: Sequence[str] | None = None) -> int:
    args = _arguments(argv)
    started = time.monotonic()
    try:
        tree = read_tree(args.tree)
        rows = _rows(args, tree)
        check_nodes(rows, tree)
        write_table(rows, read_samples(args.samples), args.out)
    except (OSError, PlaceError, json.JSONDecodeError, csv.Error) as error:
        print(f"place_calls {args.tool}: {error}", file=sys.stderr)
        return 1
    counts = Counter(row.status for row in rows)
    summary = ", ".join(f"{counts[status]} {status}" for status in STATUSES)
    seconds = time.monotonic() - started
    print(f"place_calls {args.tool}: {len(rows)} men: {summary}; {seconds:.1f} s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
