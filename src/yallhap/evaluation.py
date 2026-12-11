"""
Tree-aware scoring of haplogroup calls against reference labels.

A call is scored by where it sits on the tree relative to the labelled node:

- exact: the same node
- ancestor: the call is on the label's path to the root (right, less specific)
- descendant: the label is on the call's path to the root (more specific
  than the label; the label may be the less resolved of the two)
- incompatible: a different lineage
- no_call: no haplogroup was called
- unmapped: the label can't be placed on this tree, so the sample isn't scored

Labels are placed by node name, or for "X-SNP" labels by the SNP: a label
from an older tree release names a SNP that the current tree may have moved
to a renamed node. First-letter matching, used before, scored ROOT as correct
for every R sample.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass

from yallhap.isogg import clade_letters
from yallhap.stats import wilson_interval
from yallhap.tree import Tree

EXACT = "exact"
ANCESTOR = "ancestor"
DESCENDANT = "descendant"
INCOMPATIBLE = "incompatible"
NO_CALL = "no_call"
UNMAPPED = "unmapped"
RELATIONS = (EXACT, ANCESTOR, DESCENDANT, INCOMPATIBLE, NO_CALL)
ON_LINEAGE = (EXACT, ANCESTOR, DESCENDANT)

_NO_LABEL = {"", "..", "n/a", "NA", "na", "-"}


@dataclass(frozen=True)
class Outcome:
    """
    How one call relates to its label.

    Attributes:
        relation: One of RELATIONS, or UNMAPPED
        depth_difference: Depth of the call minus depth of the label's node
            (negative: less specific), None unless both are on the tree
    """

    relation: str
    depth_difference: int | None = None


class LabelResolver:
    """Places reference labels ("R-L21", "CT", "R-S145") on a tree."""

    def __init__(self, tree: Tree) -> None:
        self.tree = tree
        self._by_snp: dict[str, set[str]] = {}
        for node in tree.nodes.values():
            for entry in node.snps:
                for part in entry.replace("/", ",").split(","):
                    if name := part.strip():
                        self._by_snp.setdefault(name, set()).add(node.name)

    def resolve(self, label: str | None) -> str | None:
        """The node a label names, or None if it can't be placed unambiguously."""
        label = (label or "").strip().rstrip("~*")
        if label in _NO_LABEL:
            return None
        if label in self.tree:
            return label
        if "-" not in label:
            return None
        letters, snp = clade_letters(label), label.split("-", 1)[1]
        candidates = [
            node
            for node in self._by_snp.get(snp, ())
            if letters in {clade_letters(name) for name in self.tree.path_to_root(node)}
        ]
        return candidates[0] if len(candidates) == 1 else None


def score(tree: Tree, true_node: str | None, called: str | None) -> Outcome:
    """
    Relation of a call to the labelled node.

    Args:
        tree: The tree the call was made on
        true_node: The label's node (from LabelResolver.resolve), or None
        called: The called haplogroup; "NA" or None for no call
    """
    if true_node is None:
        return Outcome(UNMAPPED)
    if not called or called == "NA" or called not in tree:
        return Outcome(NO_CALL)
    depth = tree.get(called).depth - tree.get(true_node).depth
    if called == true_node:
        return Outcome(EXACT, 0)
    if called in tree.path_to_root(true_node):
        return Outcome(ANCESTOR, depth)
    if true_node in tree.path_to_root(called):
        return Outcome(DESCENDANT, depth)
    return Outcome(INCOMPATIBLE, depth)


def score_against_attainable(
    tree: Tree, true_node: str | None, attainable: str, called: str | None
) -> Outcome:
    """
    Relation of a call to the attainable node, keeping lineage departures.

    The attainable node is an ancestor of the label, so a call on a sister
    branch of the label below it would score as its descendant. Such a call
    has left the label's lineage, and is scored incompatible here.

    Args:
        tree: The tree the call was made on
        true_node: The label's node
        attainable: attainable_node() for this man and label
        called: The called haplogroup; "NA" or None for no call
    """
    against_label = score(tree, true_node, called)
    if against_label.relation in (INCOMPATIBLE, UNMAPPED):
        return against_label
    return score(tree, attainable, called)


def attainable_node(tree: Tree, true_node: str, informative: set[str]) -> str:
    """
    The deepest node on the label's path that the data can show.

    A call can only reach a node whose branch has a site with data. Scoring
    against this node instead of the label separates what the data allows
    from what the label claims (labels are often made from fuller data).

    Args:
        tree: The tree
        true_node: The label's node
        informative: Nodes with at least one site called in this sample
    """
    for name in tree.path_to_root(true_node):
        if name in informative:
            return name
    return tree.root.name


def summarize(outcomes: Iterable[Outcome]) -> dict:
    """
    Counts, rates and 95% Wilson intervals of each relation.

    Unmapped labels are excluded from n and counted separately. "on_lineage"
    is exact + ancestor + descendant: the call is not contradicted by the label.
    """
    outcomes = list(outcomes)
    scored = [o for o in outcomes if o.relation != UNMAPPED]
    counts = Counter(o.relation for o in scored)
    counts_all = {relation: counts.get(relation, 0) for relation in RELATIONS}
    counts_all["on_lineage"] = sum(counts.get(r, 0) for r in ON_LINEAGE)
    n = len(scored)
    ancestors = [
        o.depth_difference
        for o in scored
        if o.relation == ANCESTOR and o.depth_difference is not None
    ]
    return {
        "n": n,
        "excluded_unmapped": len(outcomes) - n,
        "counts": counts_all,
        "rates": {k: (v / n if n else None) for k, v in counts_all.items()},
        "ci95": {k: (wilson_interval(v, n) if n else None) for k, v in counts_all.items()},
        "median_ancestor_depth_deficit": (
            sorted(ancestors)[len(ancestors) // 2] if ancestors else None
        ),
    }
