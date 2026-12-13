"""
ISOGG SNP database and haplogroup mapping.

Provides ISOGG (International Society of Genetic Genealogy) haplogroup
nomenclature support for YFull haplogroup calls.

Based on pathPhynder's ISOGG SNP lists.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path

from yallhap._deprecation import NO_REPLACEMENT, warn_deprecated
from yallhap.tree import Node, Tree

# ISOGG writes some clades under two names, the letter shortcut first:
# "P1orK2b2a" is P1, also known as K2b2a; "P1~orK2b2a~" is the same, placed approximately
ALIAS_LABEL = re.compile(r"([A-Z]+[a-z0-9]*~?)or([A-Z]+[a-z0-9]*~?)")

# A vote stands for its subtree with this many votes, at this multiple of the runner-up's
MIN_CLEAR_VOTES = 3
CLEAR_MARGIN = 2

# Mapping status of a YFull haplogroup
MAPPED = "mapped"  # an ISOGG name
APPROXIMATE = "approximate"  # an ISOGG name that ISOGG itself places approximately ("~")
UNMAPPED = "unmapped"  # no ISOGG name on the lineage


def alias_names(label: str) -> tuple[str, ...]:
    """The names an ISOGG label gives a clade: ("P1", "K2b2a") for "P1orK2b2a"."""
    match = ALIAS_LABEL.fullmatch(label)
    return match.groups() if match else (label,)


@dataclass(frozen=True)
class ISOGGCall:
    """ISOGG name for a YFull haplogroup, or None, with how it was mapped."""

    haplogroup: str | None
    status: str


@dataclass
class ISOGGSNP:
    """
    An ISOGG SNP marker.

    Attributes:
        name: SNP name (e.g., "M269", "L21")
        haplogroup: ISOGG haplogroup (e.g., "R1b1a1b")
        position: GRCh38 position
        ancestral: Ancestral allele
        derived: Derived allele
    """

    name: str
    haplogroup: str
    position: int
    ancestral: str
    derived: str


class ISOGGDatabase:
    """
    Database of ISOGG SNP markers.

    Supports loading from pathPhynder format files and lookup
    by SNP name or position.
    """

    def __init__(self) -> None:
        """Initialize empty database."""
        # Store all SNPs with same name (some SNPs map to multiple haplogroups)
        self._snps_by_name: dict[str, list[ISOGGSNP]] = {}
        self._snps_by_position: dict[int, list[ISOGGSNP]] = {}
        self._haplogroups: set[str] = set()

    @classmethod
    def from_file(cls, path: Path | str) -> ISOGGDatabase:
        """
        Load ISOGG SNPs from pathPhynder format file.

        File format (tab-separated):
        SNP_name    ISOGG_haplogroup    position    ancestral    derived

        Args:
            path: Path to ISOGG SNP file

        Returns:
            Populated ISOGGDatabase
        """
        db = cls()
        path = Path(path)

        with open(path, encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) < 5:
                    continue

                name, haplogroup, pos_str, ancestral, derived = parts[:5]

                try:
                    position = int(pos_str)
                except ValueError:
                    continue

                snp = ISOGGSNP(
                    name=name,
                    haplogroup=haplogroup,
                    position=position,
                    ancestral=ancestral,
                    derived=derived,
                )
                db._add_snp(snp)

        return db

    def _add_snp(self, snp: ISOGGSNP) -> None:
        """Add a SNP to the database."""
        if snp.name not in self._snps_by_name:
            self._snps_by_name[snp.name] = []
        self._snps_by_name[snp.name].append(snp)
        if snp.position not in self._snps_by_position:
            self._snps_by_position[snp.position] = []
        self._snps_by_position[snp.position].append(snp)
        self._haplogroups.add(snp.haplogroup)

    def get_by_name(self, name: str) -> ISOGGSNP | None:
        """Get first SNP by name."""
        snps = self._snps_by_name.get(name, [])
        return snps[0] if snps else None

    def get_all_by_name(self, name: str) -> list[ISOGGSNP]:
        """Get all SNPs with given name (for recurrent mutations)."""
        return self._snps_by_name.get(name, [])

    def get_by_position(self, position: int) -> ISOGGSNP | None:
        """Get first SNP at position."""
        snps = self._snps_by_position.get(position, [])
        return snps[0] if snps else None

    def get_all_at_position(self, position: int) -> list[ISOGGSNP]:
        """Get all SNPs at position."""
        return self._snps_by_position.get(position, [])

    def get_haplogroups_at_position(self, position: int) -> list[str]:
        """Get all haplogroups with SNPs at position."""
        snps = self._snps_by_position.get(position, [])
        return [snp.haplogroup for snp in snps]

    def get_all_haplogroups(self) -> list[str]:
        """Get list of all unique haplogroups."""
        return sorted(self._haplogroups)

    def get_snp_counts_by_haplogroup(self) -> dict[str, int]:
        """Get count of SNPs per haplogroup."""
        counts: dict[str, int] = {}
        for snp_list in self._snps_by_name.values():
            for snp in snp_list:
                counts[snp.haplogroup] = counts.get(snp.haplogroup, 0) + 1
        return counts

    def __len__(self) -> int:
        """Return total number of SNP entries in database."""
        return sum(len(snps) for snps in self._snps_by_name.values())

    def __iter__(self) -> Iterator[ISOGGSNP]:
        """Iterate over all SNPs."""
        for snp_list in self._snps_by_name.values():
            yield from snp_list

    def __contains__(self, name: str) -> bool:
        """Check if SNP name is in database."""
        return name in self._snps_by_name


def clade_letters(name: str) -> str:
    """Leading clade letters of a YFull or ISOGG name: "R-L21" -> "R", "K2b2" -> "K"."""
    match = re.match(r"[A-Z]+", name.split("-")[0])
    return match.group(0) if match else ""


def _tokens(name: str) -> list[str]:
    """ISOGG's steps: capitals, one lowercase letter, or a number ("O2a1ia" -> O, 2, a, 1, i, a)."""
    return re.findall(r"[A-Z]+|[a-z]|[0-9]+", name)


def _label_token_paths(label: str) -> list[list[str]]:
    """
    Token paths of the names in an ISOGG label, for comparing lineages.

    "E1b1b" is E, 1, b, 1, b. "P1orK2b2a" gives one path per alias. The
    bracketed old name in "NO1[K1a1]" is ignored: the path is that of NO1. A
    range label such as "A0-T" covers the clades that start with its letters
    ("A0", "A1", "A00"), so its path is those letters.
    """
    paths: list[list[str]] = []
    for alias in alias_names(label):
        name = re.sub(r"\[.*\]", "", alias)
        if "-" in name:
            paths.append(_tokens(name.split("-")[0])[:1])
            continue
        paths.append(_tokens(name.rstrip("~")))
    return paths


def label_extends(label: str, parent: str, deep: bool = False) -> bool:
    """
    Whether ISOGG label `label` is `parent` or a descendant of it by name.

    Compares ISOGG's alternating letter/number tokens, so "E1b1" extends "E1b"
    but "E1b10" does not extend "E1b1". A trailing "~" (ISOGG's mark for an
    approximate placement) is ignored on `label`. On `parent` it also lets the
    label extend the parent's path minus its last step, so "E1b1a2a~" fits
    under "E1b1a1~" (a near sibling that ISOGG placed approximately); the
    label may then be at most one step longer than the parent's full path,
    unless `deep` lifts that limit.
    """
    children = _label_token_paths(label)
    for path in _label_token_paths(parent):
        if any(child[: len(path)] == path for child in children):
            return True
        if "~" in parent:
            near = path[:-1]
            if len(path) > 1 and any(
                child[: len(near)] == near and (deep or len(child) <= len(path) + 1)
                for child in children
            ):
                return True
    return False


def _fits_under(label: str, parent: str | None, node_name: str, deep: bool = False) -> bool:
    """
    Whether an ISOGG label can name a YFull node whose parent is labelled `parent`.

    The label must extend the parent's label ("R1b1a" under "R1b"; see
    `label_extends`), or start the node's own clade where the parent's letters
    differ: a name of at most letters plus one level ("R" or "R1" for YFull "R"
    under "K2b2"). A label from another subclade of the parent's clade ("E2b"
    under "E1b1b1a1a1b1a1~") comes from a recurrent SNP or a list error and is
    refused. `deep` lifts the depth limit under a "~" parent. A "*" at the end of a YFull name ("K-M2335*") is ignored.
    """
    letters = clade_letters(label)
    if parent is None:
        return letters == clade_letters(node_name)
    if label_extends(label, parent, deep):
        return True
    starts_clade = len(_label_token_paths(label)[0]) <= 2
    return starts_clade and letters != clade_letters(parent) and letters == clade_letters(node_name)


class ISOGGMapper:
    """
    Maps YFull haplogroup names to ISOGG nomenclature.

    The join between YFull and ISOGG is on SNP name:
    - YFull uses format "X-SNP" (e.g., "R-L21")
    - ISOGG uses hierarchical names but each is defined by a SNP

    Algorithm:
    1. Parse the defining SNP from YFull name
    2. Look up that SNP in ISOGG database
    3. If not found, walk UP the YFull tree trying each ancestor's SNP
    4. Return the first ISOGG match (rollup to nearest ancestor with ISOGG entry)
    """

    def __init__(self, tree: Tree, isogg_db: ISOGGDatabase) -> None:
        """
        Initialize mapper.

        Args:
            tree: YFull phylogenetic tree
            isogg_db: ISOGG SNP database
        """
        self.tree = tree
        self.isogg_db = isogg_db

        # Build mapping from SNP name to ISOGG haplogroup
        # Note: same SNP may appear multiple times with different haplogroups
        # (recurrent mutations or database errors)
        # We keep ALL mappings and choose based on context when looking up
        # An alias label contributes each of its names; the shorter, the
        # letter shortcut, wins when both fit
        self._snp_to_isogg_all: dict[str, list[str]] = {}
        for snp in isogg_db:
            self._snp_to_isogg_all.setdefault(snp.name, []).extend(alias_names(snp.haplogroup))

        # Set of valid ISOGG haplogroup names (for direct name matching)
        self._isogg_hgs = {
            name for label in isogg_db.get_all_haplogroups() for name in alias_names(label)
        }

        # Pre-build YFull to ISOGG mapping
        self._yfull_to_isogg: dict[str, str] = {}
        self._build_mapping()

    def _parse_snps_from_node(self, node_name: str, node_snps: list[str]) -> list[str]:
        """
        Extract all individual SNP names from a node.

        YFull tree has SNPs in multiple formats:
        - In the name: "R-L21" -> extract "L21"
        - In snps list: may be comma-separated like "FGC79428, Z2665"

        Args:
            node_name: The node's haplogroup name
            node_snps: The node's snps list

        Returns:
            List of individual SNP names
        """
        snps: list[str] = []

        # Extract SNP from name (e.g., "R-L21" -> "L21")
        if "-" in node_name:
            snp_from_name = node_name.split("-", 1)[1]
            snps.append(snp_from_name)

        # Parse snps list, splitting on commas
        for snp_entry in node_snps:
            # Split on comma and clean up
            for part in snp_entry.split(","):
                part = part.strip()
                if part:
                    # Also split on "/" (YFull uses this too)
                    for subpart in part.split("/"):
                        subpart = subpart.strip()
                        if subpart:
                            snps.append(subpart)

        return snps

    def _get_isogg_for_snp(
        self, snp: str, accept: Callable[[str], bool] | None = None
    ) -> str | None:
        """
        Get ISOGG haplogroup for a single SNP.

        When a SNP maps to several haplogroups (recurrent mutations, list
        errors), only those `accept` allows are considered and the shortest
        (most ancestral) wins.

        Args:
            snp: SNP name to look up
            accept: Filter on candidate labels (None accepts any)

        Returns:
            ISOGG haplogroup, or None if not found
        """
        candidates = [
            hg for hg in self._snp_to_isogg_all.get(snp, ()) if accept is None or accept(hg)
        ]
        if not candidates:
            return None
        return min(candidates, key=lambda hg: (len(hg), hg))

    def _find_isogg_for_node_snps(
        self,
        snps: list[str],
        accept: Callable[[str], bool] | None = None,
        own_snp: str | None = None,
    ) -> str | None:
        """
        Find ISOGG haplogroup from a list of SNPs.

        The node's own (name-giving) SNP decides when it has a label; otherwise
        the most common label among the SNPs wins, ties going to the shorter.

        Args:
            snps: List of SNP names to check
            accept: Filter on candidate labels (None accepts any)
            own_snp: SNP in the node's name, if any

        Returns:
            ISOGG haplogroup, or None if no match
        """
        if own_snp is not None:
            own = self._get_isogg_for_snp(own_snp, accept)
            if own is not None:
                return own

        labels = Counter(
            hg for snp in snps if (hg := self._get_isogg_for_snp(snp, accept)) is not None
        )
        if not labels:
            return None
        return min(labels, key=lambda hg: (-labels[hg], len(hg), hg))

    def _build_mapping(self) -> None:
        """
        Build YFull to ISOGG haplogroup mapping, top-down.

        Each node takes the label its own SNPs support when that label fits
        under its parent's label (see `_fits_under`); otherwise it inherits the
        parent's label, so nodes without ISOGG SNPs roll up to an ancestor.

        A parent's label is weak when no SNP of its own name decided it and its
        vote was thin or close (see `_vote_is_clear`), or when it was inherited
        from such a node. Under a weak parent, a child whose own
        name decides a label may instead fit under the nearest ancestor label
        that is not weak, so a poor pick does not spread to the children.
        """
        anchor: dict[str, str | None] = {}  # nearest label at or above a node that is not weak
        for node in self.tree.iter_depth_first():
            parent = self._yfull_to_isogg.get(node.parent_name) if node.parent_name else None
            above = anchor.get(node.parent_name) if node.parent_name else None
            base = parent
            label = self._label_for_node(node.name, node.snps, parent)
            if label is not None:
                label = self._prefer_child_extended(node, label, parent)
            if label is None and above is not None and above != parent:
                base = above
                label = self._label_for_node(node.name, node.snps, above)
                if label is not None and not self._decided_by_name(node.name, label):
                    label = None
            solid = label is not None and (
                self._decided_by_name(node.name, label) or self._vote_is_clear(node, label, base)
            )
            label = label or parent
            anchor[node.name] = label if solid else above
            if label:
                self._yfull_to_isogg[node.name] = label

    def _prefer_child_extended(self, node: Node, label: str, parent: str | None) -> str:
        """
        Among the labels of a node's name-giving SNP that fit under its parent,
        prefer one that a child's own label extends, so a child is not refused
        for the shorter label the parent happened to pick.
        """
        if "-" not in node.name or not self._decided_by_name(node.name, label):
            return label
        own = [
            hg
            for hg in self._snp_to_isogg_all.get(node.name.split("-", 1)[1], ())
            if _fits_under(hg, parent, node.name)
        ]
        children = self._child_labels(node.name)

        def extended(candidate: str) -> bool:
            return any(label_extends(hg, candidate) for hg in children)

        if extended(label):
            return label
        return min((hg for hg in own if extended(hg)), key=lambda hg: (len(hg), hg), default=label)

    def _child_labels(self, name: str) -> list[str]:
        """Labels of the name-giving SNPs of a node's children."""
        if name not in self.tree:
            return []
        return [
            hg
            for child in self.tree.get_children(name)
            if "-" in child.name
            for hg in self._snp_to_isogg_all.get(child.name.split("-", 1)[1], ())
        ]

    def _child_confirms(self, name: str, label: str) -> bool:
        """Whether a child's own label lies below `label`, which then fits the subtree."""
        return any(hg != label and label_extends(hg, label) for hg in self._child_labels(name))

    def _vote_is_clear(self, node: Node, label: str, parent: str | None) -> bool:
        """
        Whether `label` won the node's SNP vote clearly enough to stand for its subtree.

        It needs MIN_CLEAR_VOTES votes and CLEAR_MARGIN times the runner-up's.
        On the full tree 1 or 2 votes decide 5,700 nodes and 11 to 10 is typical
        of the picks that spread (A-Y25015); 3 or more at 2:1 leaves the rest.
        """
        counts = Counter(
            hg
            for snp in self._parse_snps_from_node(node.name, node.snps)
            if (hg := self._get_isogg_for_snp(snp, lambda hg: _fits_under(hg, parent, node.name)))
        )
        runner_up = max((n for hg, n in counts.items() if hg != label), default=0)
        return counts[label] >= MIN_CLEAR_VOTES and counts[label] >= CLEAR_MARGIN * runner_up

    def _decided_by_name(self, name: str, label: str) -> bool:
        """Whether `label` is the node's own ISOGG name, or one its name-giving SNP has."""
        own_snp = name.split("-", 1)[1] if "-" in name else None
        return label == name or label in self._snp_to_isogg_all.get(own_snp or "", ())

    def _label_for_node(self, name: str, snps: list[str], parent: str | None) -> str | None:
        """ISOGG label supported by a node's own name or SNPs, if one fits under `parent`."""

        def accept(label: str) -> bool:
            return _fits_under(label, parent, name) or (
                _fits_under(label, parent, name, deep=True) and self._child_confirms(name, label)
            )

        # A clade-named node ("R1b", "NO", "A0-T") may itself be an ISOGG name
        if name in self._isogg_hgs and accept(name):
            return name
        own_snp = name.split("-", 1)[1] if "-" in name else None
        return self._find_isogg_for_node_snps(
            self._parse_snps_from_node(name, snps), accept, own_snp
        )

    def lookup(self, yfull_haplogroup: str) -> ISOGGCall:
        """
        ISOGG name for a YFull haplogroup, with its mapping status.

        A name ending in "~" is ISOGG's own: ISOGG places that clade only
        approximately, and the status is then "approximate".

        Args:
            yfull_haplogroup: YFull haplogroup name (e.g., "R-L21", "I2")

        Returns:
            ISOGGCall with the ISOGG name (e.g., "R1b1a1b1a1a2c1") or None
        """
        label = self._yfull_to_isogg.get(yfull_haplogroup)
        if label is None and yfull_haplogroup not in self.tree:
            # No tree context: accept only labels of the name's own clade letters
            label = self._label_for_node(yfull_haplogroup, [], None)
        if label is None:
            return ISOGGCall(None, UNMAPPED)
        return ISOGGCall(label, APPROXIMATE if label.endswith("~") else MAPPED)

    def to_isogg(self, yfull_haplogroup: str) -> str | None:
        """ISOGG name for a YFull haplogroup, or None if its lineage has none."""
        return self.lookup(yfull_haplogroup).haplogroup

    def to_isogg_from_snps(self, derived_snp_names: list[str]) -> str | None:
        """
        Find the most specific ISOGG haplogroup from a list of derived SNPs.

        This is more accurate than name-based mapping as it uses actual
        observed derived alleles.

        Args:
            derived_snp_names: List of SNP names that are derived

        Returns:
            Most specific ISOGG haplogroup, or None if no matches
        """
        return self._find_isogg_for_node_snps(derived_snp_names)

    def from_isogg(self, isogg_haplogroup: str) -> str | None:
        """
        Find YFull haplogroup for an ISOGG haplogroup.

        Args:
            isogg_haplogroup: ISOGG haplogroup name

        Returns:
            YFull haplogroup name, or None if no mapping exists

        Deprecated in 2.2, removed in 3.0 (Decision 22); there is no replacement.
        """
        warn_deprecated("ISOGGMapper.from_isogg", NO_REPLACEMENT)
        for yfull, isogg in self._yfull_to_isogg.items():
            if isogg == isogg_haplogroup:
                return yfull
        return None
