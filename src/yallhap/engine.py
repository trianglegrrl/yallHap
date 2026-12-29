"""
The array engine: what one classifier makes of samples given as SampleCalls.

The scoring rules stay where they are, in yallhap.heuristic and yallhap.bayesian. This
module asks them about each distinct (call, allele pair) once and adds up the answers over
a sample's sites with numpy, in the order the per-site code adds them, so counts,
likelihoods and posteriors are the same numbers, bit for bit.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator
from dataclasses import dataclass

import numpy as np

from yallhap.calls import CallTable, SampleCalls
from yallhap.site_index import Array, SiteIndex, TreeArrays
from yallhap.vcf import Variant

# What a call says at a site: nothing, derived, ancestral, or set aside as possible damage
# (for good, or until the sample's damage rate is known)
NOTHING, DERIVED, ANCESTRAL, DAMAGE, UNDECIDED = range(5)
# exp() of anything below this is 0.0
_EXP_UNDERFLOW = -746.0


@dataclass(frozen=True)
class SiteOutcome:
    """What one call says at a site with one pair of alleles."""

    kind: int = NOTHING
    damage_trial: bool = False
    log_likelihood: float = 0.0
    derived: int = 0  # evidence for the Bayesian engine, which has its own rules
    ancestral: int = 0


Judge = Callable[[Variant, tuple[str, str]], SiteOutcome]


class BranchScores(dict[str, dict[str, int]]):
    """
    Each branch's derived, ancestral, missing and damage counts, by haplogroup.

    Only branches where the sample has a call are stored, in depth-first order; any other
    branch with sites reads as all missing, and one without sites as absent.
    """

    def __init__(self, touched: dict[str, dict[str, int]], sites: Callable[[str], int]) -> None:
        super().__init__(touched)
        self._sites = sites

    def with_derived(self) -> list[tuple[str, dict[str, int]]]:
        """The branches with a derived call, in order: the only ones a call can be made from."""
        return [(name, counts) for name, counts in self.items() if counts["derived"]]

    @classmethod
    def none(cls) -> BranchScores:
        """No branch has a site."""
        return cls({}, lambda _name: 0)

    def get(self, name: str, default=None):  # type: ignore[no-untyped-def]
        counts = super().get(name)
        if counts is not None:
            return counts
        n = self._sites(name)
        return {"derived": 0, "ancestral": 0, "missing": n, "damage": 0} if n else default

    def __contains__(self, name: object) -> bool:
        return super().__contains__(name) or (isinstance(name, str) and self._sites(name) > 0)

    def __missing__(self, name: str) -> dict[str, int]:
        counts: dict[str, int] | None = self.get(name)
        if counts is None:
            raise KeyError(name)
        return counts


@dataclass(frozen=True)
class SiteHits:
    """A sample's calls joined to the sites they fall on, one entry per site with a call."""

    node: Array
    key: Array  # call number x number of allele pairs + pair


@dataclass(frozen=True)
class BranchEvidence:
    """The Bayesian engine's branch likelihoods by node number."""

    log_likelihood: Array
    derived: Array
    ancestral: Array


class ArrayEngine:
    """Counts and likelihoods of samples on one tree, for one classifier's options."""

    def __init__(self, index: SiteIndex, tree: TreeArrays, table: CallTable, judge: Judge) -> None:
        self.index = index
        self.tree = tree
        self.table = table
        self._judge = judge
        self._known = np.zeros(0, dtype=bool)
        # One per SiteOutcome field, each with its own dtype. Left to infer, mypy joins
        # them to a dtype that numpy 2.6's stubs can neither compare nor weight by
        self._columns: dict[str, Array] = {
            "kind": np.zeros(0, dtype=np.int8),
            "damage_trial": np.zeros(0, dtype=bool),
            "log_likelihood": np.zeros(0, dtype=np.float64),
            "derived": np.zeros(0, dtype=np.int8),
            "ancestral": np.zeros(0, dtype=np.int8),
        }

    def hits(self, calls: SampleCalls) -> SiteHits:
        """The sites a sample has calls at, each distinct call there judged if it is new."""
        number = calls.by_position()[self.index.site_position]
        at = np.nonzero(number >= 0)[0]
        key = number[at] * len(self.index.pairs) + self.index.site_pair[at]
        self._judge_new(key)
        return SiteHits(self.index.site_node[at], key)

    def _judge_new(self, key: Array) -> None:
        n_pairs = len(self.index.pairs)
        size = len(self.table) * n_pairs
        if size > len(self._known):
            grown = max(size, 2 * len(self._known))
            self._known = _grow(self._known, grown)
            self._columns = {name: _grow(c, grown) for name, c in self._columns.items()}
        for k in np.unique(key[~self._known[key]]).tolist():
            number, pair = divmod(k, n_pairs)
            outcome = self._judge(self.table.variants[number], self.index.pairs[pair])
            for name, column in self._columns.items():
                column[k] = getattr(outcome, name)
            self._known[k] = True

    def _count(self, node: Array) -> Array:
        return np.bincount(node, minlength=len(self.tree.names))

    def scores(
        self, hits: SiteHits, damage_is_low: Callable[[int, int], bool] | None
    ) -> BranchScores:
        """
        Each branch's counts (what _HeuristicEngine._score_haplogroups gives).

        damage_is_low decides, from the sample's (hits, trials), whether the calls left
        to the sample count as derived; None when the damage filter is off.
        """
        kind = self._columns["kind"][hits.key]
        derived = self._count(hits.node[kind == DERIVED])
        ancestral = self._count(hits.node[kind == ANCESTRAL])
        undecided = self._count(hits.node[kind == UNDECIDED])
        damage = self._count(hits.node[kind == DAMAGE]) + undecided
        if damage_is_low is not None and undecided.any():
            trials = self._count(hits.node[self._columns["damage_trial"][hits.key]])
            clean = (derived == 0) & (ancestral - trials >= 1)
            n_hits = int(undecided[clean].sum())
            if damage_is_low(n_hits, n_hits + int(trials[clean].sum())):
                derived, damage = derived + undecided, damage - undecided
        touched = np.nonzero(derived + ancestral + damage)[0]
        touched = touched[np.argsort(self.tree.order[touched])]
        return BranchScores(dict(self._rows(touched, derived, ancestral, damage)), self._sites_of)

    def _rows(
        self, touched: Array, derived: Array, ancestral: Array, damage: Array
    ) -> Iterator[tuple[str, dict[str, int]]]:
        missing = self.index.n_sites - derived - ancestral
        columns = (c[touched].tolist() for c in (derived, ancestral, missing, damage))
        for n, der, anc, mis, dam in zip(touched.tolist(), *columns, strict=True):
            yield (
                self.tree.names[n],
                {
                    "derived": der,
                    "ancestral": anc,
                    "missing": mis,
                    "damage": dam,
                },
            )

    def _sites_of(self, name: str) -> int:
        n = self.tree.number.get(name)
        return 0 if n is None else int(self.index.n_sites[n])

    def evidence(self, hits: SiteHits) -> BranchEvidence:
        """Every branch's log-likelihood ratio and counts (compute_branch_likelihood)."""
        n = len(self.tree.names)
        # bincount adds in the order given, which is each branch's own order of sites
        ratio = np.bincount(
            hits.node, weights=self._columns["log_likelihood"][hits.key], minlength=n
        )
        derived = self._count(hits.node[self._columns["derived"][hits.key] > 0])
        ancestral = self._count(hits.node[self._columns["ancestral"][hits.key] > 0])
        return BranchEvidence(ratio, derived, ancestral)

    def posteriors(self, evidence: BranchEvidence, log_prior: Array) -> list[tuple[str, float]]:
        """BayesianClassifier.compute_posteriors from the branches' evidence."""
        path = self._path_sums(evidence.log_likelihood)
        observed = evidence.derived + evidence.ancestral > 0
        region = self.tree.nearest(observed | (self.tree.parent < 0))
        mass = np.bincount(
            region, weights=_exp(path - path.max() + log_prior), minlength=len(region)
        )
        # The regions in the order their first node comes, as the sum adds them
        regions, first = np.unique(region, return_index=True)
        regions = regions[np.argsort(first)]
        total = sum(mass[regions].tolist())
        share = mass[regions] / total if total else np.full(len(regions), 1.0 / len(regions))
        rank = np.lexsort((self.tree.name_rank[regions], self.tree.depth[regions], -share))
        names = self.tree.names
        return [
            (names[n], p) for n, p in zip(regions[rank].tolist(), share[rank].tolist(), strict=True)
        ]

    def contested(self, evidence: BranchEvidence, path: list[str]) -> frozenset[str]:
        """The branches on `path` a call can't end on (BayesianClassifier.contested_branches)."""
        at = [self.tree.number[name] for name in path]
        counts = zip(
            path, evidence.ancestral[at].tolist(), evidence.derived[at].tolist(), strict=True
        )
        return frozenset(name for name, anc, der in counts if 0 < anc >= der)

    def _path_sums(self, log_likelihood: Array) -> Array:
        """Every node's sum of branch log-likelihoods, added from the node up to the root."""
        nonzero = log_likelihood != 0.0
        nearest = self.tree.nearest(nonzero)
        parent = self.tree.parent
        above = np.where(parent >= 0, nearest[parent], -1)  # next nonzero branch strictly above
        sums = np.zeros(len(parent), dtype=np.float64)
        start = np.nonzero(nonzero)[0]
        step = start
        while len(start):
            sums[start] += log_likelihood[step]
            step = above[step]
            going = step >= 0
            start, step = start[going], step[going]
        return np.where(nearest >= 0, sums[nearest], 0.0)


def _grow(array: Array, size: int) -> Array:
    grown = np.zeros(size, dtype=array.dtype)
    grown[: len(array)] = array
    return grown


def _exp(values: Array) -> Array:
    """math.exp of each value (numpy's exp can differ from it in the last bit)."""
    out = np.zeros(len(values), dtype=np.float64)
    at = np.nonzero(values > _EXP_UNDERFLOW)[0]
    distinct, back = np.unique(values[at], return_inverse=True)
    out[at] = np.array([math.exp(v) for v in distinct.tolist()], dtype=np.float64)[back.reshape(-1)]
    return out
