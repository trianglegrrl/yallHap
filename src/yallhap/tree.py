"""
YFull tree parser and data structures.

Parses the YFull Y-chromosome phylogenetic tree (JSON format)
and provides efficient lookup and traversal operations.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterator
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from yallhap._slotted import SlottedState
from yallhap.errors import InputError


@dataclass(slots=True)
class Node(SlottedState):
    """
    A node in the Y-chromosome phylogenetic tree.

    Attributes:
        name: Haplogroup name (e.g., "R-L21")
        snps: List of defining SNP names
        parent_name: Name of parent node (None for root)
        children_names: Names of child nodes
        depth: Distance from root (0 for root)
        formed: Estimated years before present when haplogroup formed
        tmrca: Time to most recent common ancestor
        mutation_count: Mutation events on the branch above this node (its edge
            length); synonyms of one event count once
    """

    name: str
    snps: list[str] = field(default_factory=list)
    parent_name: str | None = None
    children_names: list[str] = field(default_factory=list)
    depth: int = 0
    formed: int | None = None
    tmrca: int | None = None
    mutation_count: int = 0

    def __hash__(self) -> int:
        return hash(self.name)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Node):
            return NotImplemented
        return self.name == other.name


def release_path(tree_path: Path) -> Path:
    """Where 'yallhap download' records the YFull release of a tree file."""
    return tree_path.with_suffix(".version")


def read_release(tree_path: Path) -> str | None:
    """The YFull release recorded beside a tree file, or None if there is none."""
    try:
        return release_path(tree_path).read_text().strip() or None
    except OSError:
        return None


class Tree:
    """
    Y-chromosome phylogenetic tree based on YFull data.

    Provides efficient lookup by haplogroup name and traversal operations.
    The tree is immutable after construction.
    """

    ROOT_NAME: str = 'ROOT (Y-Chromosome "Adam")'

    def __init__(self) -> None:
        self._nodes: dict[str, Node] = {}
        self._root: Node | None = None
        self._file_hash: str | None = None
        self._sha256: str | None = None
        self._file_date: datetime | None = None
        self._source_path: Path | None = None
        self._release: str | None = None

    @classmethod
    def from_json(cls, path: Path | str) -> Tree:
        """
        Load tree from YFull JSON file.

        Args:
            path: Path to YFull tree JSON file

        Returns:
            Populated Tree instance

        Raises:
            FileNotFoundError: If file doesn't exist
            json.JSONDecodeError: If file is not valid JSON
            ValueError: If JSON structure is invalid
        """
        tree = cls()
        path = Path(path)

        # Read file content for parsing and hashing
        with open(path, "rb") as f:
            content = f.read()

        # Compute SHA256 hash of file content
        tree._sha256 = hashlib.sha256(content).hexdigest()
        tree._file_hash = tree._sha256[:8]
        tree._source_path = path
        tree._release = read_release(path)

        # Get file modification time if available
        try:
            tree._file_date = datetime.fromtimestamp(path.stat().st_mtime)
        except OSError:
            tree._file_date = None

        # Parse JSON and build tree
        data = json.loads(content.decode("utf-8"))
        tree._build_from_dict(data)
        return tree

    @classmethod
    def from_dict(cls, data: dict) -> Tree:
        """
        Build tree from dictionary (for testing or in-memory construction).

        Args:
            data: Dictionary with haplogroup names as keys and child lists as values

        Returns:
            Populated Tree instance
        """
        tree = cls()
        tree._build_from_dict(data)
        return tree

    def _build_from_dict(self, data: dict) -> None:
        """
        Internal method to construct tree from dictionary.

        Handles two formats:
        1. Flat format: {"parent_name": ["child1", "child2", ...], ...}
        2. YFull nested format: {"id": "name", "snps": [...], "children": [...], ...}
        """
        if not data:
            raise InputError("Empty tree data")

        # Detect format: YFull nested format has 'children' key with list of dicts
        if "children" in data and isinstance(data.get("children"), list):
            self._build_from_yfull_nested(data)
        else:
            self._build_from_flat_dict(data)

    def _build_from_yfull_nested(self, data: dict, parent_name: str | None = None) -> None:
        """
        Build tree from YFull's nested JSON format.

        YFull format:
        {
            "id": "A00",
            "snps": ["A00-M91", ...],
            "formed": 235900,
            "tmrca": 212800,
            "children": [{...}, {...}]
        }
        """
        # Get node name - root has empty id
        name = data.get("id", "")
        if not name:
            name = self.ROOT_NAME

        # Parse SNPs: YFull separates mutation events with "," and the
        # synonyms of one event with "/"
        snps_raw = data.get("snps", "")
        if isinstance(snps_raw, str):
            snps = list(filter(None, map(str.strip, snps_raw.split("/"))))
            mutation_count = len(list(filter(None, map(str.strip, snps_raw.split(",")))))
        elif isinstance(snps_raw, list):
            snps = snps_raw
            mutation_count = len(snps_raw)
        else:
            snps = []
            mutation_count = 0

        # Create node
        node = Node(
            name=name,
            snps=snps,
            parent_name=parent_name,
            formed=data.get("formed"),
            tmrca=data.get("tmrca"),
            mutation_count=mutation_count,
        )
        self._nodes[name] = node

        # Set as root if no parent
        if parent_name is None:
            self._root = node

        # Recursively process children
        children = data.get("children", [])
        if isinstance(children, list):
            for child_data in children:
                if isinstance(child_data, dict):
                    child_name = child_data.get("id", "")
                    if child_name:
                        node.children_names.append(child_name)
                        self._build_from_yfull_nested(child_data, parent_name=name)

        # Calculate depths after building (only from root call)
        if parent_name is None and self._root is not None:
            self._calculate_depths(self._root, 0)

    def _build_from_flat_dict(self, data: dict) -> None:
        """
        Build tree from flat format: {"parent_name": ["child1", "child2", ...], ...}

        Used for testing and simpler tree representations.
        """
        # First pass: create all nodes
        all_names: set[str] = set()
        for parent, children in data.items():
            all_names.add(parent)
            if isinstance(children, list):
                all_names.update(children)

        for name in all_names:
            self._nodes[name] = Node(name=name)

        # Second pass: establish relationships
        for parent_name, children_names in data.items():
            if not isinstance(children_names, list):
                continue
            parent_node = self._nodes[parent_name]
            parent_node.children_names = list(children_names)

            for child_name in children_names:
                child_node = self._nodes[child_name]
                child_node.parent_name = parent_name

        # Find root (node with no parent)
        roots = [n for n in self._nodes.values() if n.parent_name is None]
        if len(roots) != 1:
            # YFull tree has ROOT as parent of A00 and A0-T
            # If no explicit root, create one
            if self.ROOT_NAME in self._nodes:
                self._root = self._nodes[self.ROOT_NAME]
            else:
                raise InputError(
                    f"Expected 1 root node, found {len(roots)}: {[r.name for r in roots]}"
                )
        else:
            self._root = roots[0]

        # Third pass: calculate depths
        self._calculate_depths(self._root, 0)

    def _calculate_depths(self, node: Node, depth: int) -> None:
        """Recursively calculate depth for each node."""
        node.depth = depth
        for child_name in node.children_names:
            self._calculate_depths(self._nodes[child_name], depth + 1)

    @property
    def root(self) -> Node:
        """Return the root node of the tree."""
        if self._root is None:
            raise ValueError("Tree not initialized")
        return self._root

    @property
    def nodes(self) -> dict[str, Node]:
        """Return dictionary of all nodes keyed by name."""
        return self._nodes

    @property
    def snp_count(self) -> int:
        """Return total number of SNPs across all nodes."""
        return sum(len(node.snps) for node in self._nodes.values())

    @property
    def version_info(self) -> dict:
        """
        Return version metadata for reproducibility.

        Returns:
            Dictionary with source, release, node_count, snp_count, file_hash, and file_date
        """
        return {
            "source": "YFull",
            "release": self._release,
            "sha256": self._sha256,
            "node_count": len(self._nodes),
            "snp_count": self.snp_count,
            "file_hash": self._file_hash,
            "file_date": self._file_date.isoformat() if self._file_date else None,
        }

    @property
    def release(self) -> str | None:
        """YFull release recorded beside the tree file, if any."""
        return self._release

    @property
    def source_path(self) -> Path | None:
        """File the tree was loaded from, or None for a tree built in memory."""
        return self._source_path

    @property
    def sha256(self) -> str | None:
        """sha256 of the tree file, or None for a tree built in memory."""
        return self._sha256

    def content_sha256(self) -> str:
        """
        sha256 of the nodes as they are now: each one's name, parent and SNPs, in order.

        `sha256` is the file's and stays as it was when a loaded tree is edited; this is
        worked out on each call, so it follows the edit.
        """
        lines = (f"{n.name}\t{n.parent_name}\t{','.join(n.snps)}" for n in self._nodes.values())
        return hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()

    @property
    def version_string(self) -> str:
        """
        Return formatted version string for output.

        Example: "YFull 14.06.0 (185780 SNPs, hash: a1b2c3d4)"
        """
        details = f"{self.snp_count} SNPs"
        if self._file_hash:
            details += f", hash: {self._file_hash}"
        if self._release:
            return f"YFull {self._release} ({details})"
        return f"YFull (release unknown, {details})"

    def snp_names(self) -> set[str]:
        """Every SNP name the tree lists, a node's comma-separated groups split apart."""
        return {
            part.strip()
            for node in self._nodes.values()
            for group in node.snps
            for part in group.split(",")
            if part.strip()
        }

    def get(self, name: str) -> Node:
        """
        Get node by haplogroup name.

        Args:
            name: Haplogroup name (e.g., "R-L21")

        Returns:
            Node with matching name

        Raises:
            KeyError: If haplogroup not found
        """
        return self._nodes[name]

    def __contains__(self, name: str) -> bool:
        """Check if haplogroup exists in tree."""
        return name in self._nodes

    def __len__(self) -> int:
        """Return number of nodes in tree."""
        return len(self._nodes)

    def path_to_root(self, name: str) -> list[str]:
        """
        Get path from node to root.

        Args:
            name: Starting haplogroup name

        Returns:
            List of haplogroup names from node to root (inclusive)

        Raises:
            KeyError: If haplogroup not found
        """
        path: list[str] = []
        node = self.get(name)

        while node is not None:
            path.append(node.name)
            if node.parent_name is None:
                break
            node = self._nodes[node.parent_name]

        return path

    def path_from_root(self, name: str) -> list[str]:
        """
        Get path from root to node.

        Args:
            name: Target haplogroup name

        Returns:
            List of haplogroup names from root to node (inclusive)
        """
        return list(reversed(self.path_to_root(name)))

    def get_parent(self, name: str) -> Node | None:
        """
        Get parent node.

        Args:
            name: Haplogroup name

        Returns:
            Parent Node or None if root
        """
        node = self.get(name)
        if node.parent_name is None:
            return None
        return self._nodes[node.parent_name]

    def get_children(self, name: str) -> list[Node]:
        """
        Get child nodes.

        Args:
            name: Haplogroup name

        Returns:
            List of child Nodes
        """
        node = self.get(name)
        return [self._nodes[child_name] for child_name in node.children_names]

    def iter_depth_first(self, start: str | None = None) -> Iterator[Node]:
        """
        Iterate through tree in depth-first order.

        Args:
            start: Starting node name (defaults to root)

        Yields:
            Nodes in depth-first order
        """
        start_node = self.root if start is None else self.get(start)

        stack = [start_node]
        while stack:
            node = stack.pop()
            yield node
            # Add children in reverse order so leftmost is processed first
            for child_name in reversed(node.children_names):
                stack.append(self._nodes[child_name])

    def iter_breadth_first(self, start: str | None = None) -> Iterator[Node]:
        """
        Iterate through tree in breadth-first order.

        Args:
            start: Starting node name (defaults to root)

        Yields:
            Nodes in breadth-first order
        """
        from collections import deque

        start_node = self.root if start is None else self.get(start)

        queue: deque[Node] = deque([start_node])
        while queue:
            node = queue.popleft()
            yield node
            for child_name in node.children_names:
                queue.append(self._nodes[child_name])

    def common_ancestor(self, name1: str, name2: str) -> str:
        """
        Find most recent common ancestor of two haplogroups.

        Args:
            name1: First haplogroup name
            name2: Second haplogroup name

        Returns:
            Name of most recent common ancestor
        """
        path1 = set(self.path_to_root(name1))
        for ancestor in self.path_to_root(name2):
            if ancestor in path1:
                return ancestor
        return self.root.name  # Should never reach here if tree is valid
