"""
The heuristic engine: branch scores from counts of derived and ancestral calls.

After Yleaf and pathPhynder. HaplogroupClassifier inherits _HeuristicEngine.
"""

from __future__ import annotations

import os
from collections import defaultdict
from collections.abc import Callable

from yallhap.ancient import DamageRescaleMode, apply_damage_rescale
from yallhap.call import QCScores, SNPStats
from yallhap.damage_evidence import (
    COUNT,
    SAMPLE_DECIDES,
    SET_ASIDE,
    Verdict,
    damage_rate_is_low,
    read_support,
    reads_vouch,
)
from yallhap.snps import SNP
from yallhap.tolerance import binomial_tail
from yallhap.tree import Tree
from yallhap.vcf import Variant

# Derived calls a branch needs before it can be called on its own evidence; a
# branch with fewer SNPs needs all of them. Placeholder until the C1 re-run sets it.
BRANCH_SUPPORT_K = 3
# A branch is never called on fewer derived calls than this: one stray call
# (sequencing error, damage) would otherwise move a sample onto any 1-SNP branch
BRANCH_MIN_DERIVED = 2
# Share of called SNPs on the branch that must be derived (so any ancestral call
# rejects a branch with fewer than 10 called SNPs)
BRANCH_MIN_DERIVED_RATIO = 0.9


# The major clades: the single-letter haplogroups B to T, and the A lineages,
# which YFull names A00, A0, A1a and A1b1.
A_MAJOR_CLADES = frozenset({"A00", "A0", "A1a", "A1b1"})


def is_major_clade(name: str) -> bool:
    """
    Whether a tree node is a major clade (B to T, or one of the A lineages).

    Some major clades contain others (F holds G to T, K holds L to T, P holds Q and R),
    so the nearest one on a call's path is the one QC3 stops at: R for an R call, not P
    or K. A backbone node above every major clade (BT, CT, CF, DE, ...) has none.
    """
    return (len(name) == 1 and "B" <= name <= "T") or name in A_MAJOR_CLADES


def _same_clade_ancestors(path: list[str]) -> list[str]:
    """
    The ancestors of path[0] inside its major clade, the clade's own node included.

    path runs from the node up to the root. A node that is a major clade, or that
    sits above every major clade, has none.
    """
    for i, name in enumerate(path):
        if is_major_clade(name):
            return path[1 : i + 1]
    return []


class _HeuristicEngine:
    """
    The heuristic engine's scoring, a base of HaplogroupClassifier.

    It counts each branch's derived and ancestral calls and picks the deepest
    well-supported haplogroup (`_find_best_haplogroup`). HaplogroupClassifier
    sets the attributes below.
    """

    tree: Tree
    ancient_mode: bool
    transversions_only: bool
    damage_rescale: DamageRescaleMode
    min_quality: int
    branch_p_value: float
    branch_error_rate: float
    _node_to_snp_info: dict[str, list[tuple[int, str]]]
    _sites_at_pos: dict[int, list[tuple[str, SNP]]]

    def _score_haplogroups(
        self, variants: dict[int, Variant], damage_filter: bool | None = None
    ) -> dict[str, dict[str, int]]:
        """
        Count each branch's derived, ancestral and missing sites for a sample.

        Every tree site starts as missing; only the positions the sample has
        calls at are visited, each moving its sites to derived or ancestral.
        Sites are matched to SNPs by name, so several SNPs can share a position.

        With damage_filter (by default, in ancient mode), a call deamination
        could have produced stays missing and is counted under "damage", unless
        yallhap.damage_evidence vouches for it: a derived call with unanimous
        reads, or, for calls without read counts, any derived call in a sample
        whose damage is clearly low. The Bayesian engine's counts turn the filter
        off: it models damage in its likelihood.

        Returns {haplogroup: {"derived": n, "ancestral": n, "missing": n, "damage": n}}
        """
        if damage_filter is None:
            damage_filter = self.ancient_mode
        scores, set_aside, exposed = self._count_sites(variants, damage_filter)
        if set_aside and damage_rate_is_low(*self._damage_estimate(scores, set_aside, exposed)):
            return self._count_set_aside(scores, set_aside)
        return scores

    def _count_sites(
        self, variants: dict[int, Variant], damage_filter: bool
    ) -> tuple[dict[str, dict[str, int]], dict[str, int], dict[str, int]]:
        """
        The per-site pass of _score_haplogroups: the scores before the sample's damage
        rate is tested, plus, per branch, the derived calls set aside for the sample to
        decide and the damage trials (_is_damage_trial).
        """
        scores = {
            node_name: {"derived": 0, "ancestral": 0, "missing": len(snp_info), "damage": 0}
            for node_name, snp_info in self._node_to_snp_info.items()
        }
        # Per branch, for calls without read counts: damage-like derived calls set
        # aside, and ancestral calls at sites where damage could fake a derived one
        set_aside: dict[str, int] = {}
        exposed: dict[str, int] = {}

        for pos, variant in variants.items():
            sites = self._sites_at_pos.get(pos)
            called = variant.called_allele
            if sites is None or called is None:
                continue
            for node_name, snp in sites:
                if not self._site_usable(snp, variant):
                    continue
                if called not in (snp.derived, snp.ancestral):
                    # Discordant genotype - neither ancestral nor derived
                    continue
                # Ancient DNA filter: a call that deamination (C>T, G>A) could
                # have produced from the other allele is treated as missing,
                # unless the data vouch for it (H1b, yallhap.damage_evidence)
                is_derived = called == snp.derived
                if damage_filter:
                    verdict = self._damage_verdict(snp, variant, called)
                    if verdict != COUNT:
                        scores[node_name]["damage"] += 1
                        if verdict == SAMPLE_DECIDES:
                            set_aside[node_name] = set_aside.get(node_name, 0) + 1
                        continue
                counts = scores[node_name]
                counts["derived" if is_derived else "ancestral"] += 1
                counts["missing"] -= 1
                if damage_filter and self._is_damage_trial(snp, variant, called):
                    exposed[node_name] = exposed.get(node_name, 0) + 1
        return scores, set_aside, exposed

    def _damage_verdict(self, snp: SNP, variant: Variant, called: str) -> Verdict:
        """
        Under ancient mode's damage filter, whether a call counts (COUNT), is set
        aside (SET_ASIDE), or is set aside unless the sample's damage proves low
        (SAMPLE_DECIDES). A derived call with read counts is decided by its reads alone.
        """
        if not self._is_damage_like(snp, called):
            return COUNT
        if called != snp.derived:
            return SET_ASIDE
        reads = read_support(snp, variant)
        if reads is None:
            return SAMPLE_DECIDES
        return COUNT if reads_vouch(*reads) else SET_ASIDE

    def _is_damage_trial(self, snp: SNP, variant: Variant, called: str) -> bool:
        """An ancestral call, without read counts, at a site where damage could fake a derived one."""
        return (
            called == snp.ancestral
            and self._is_damage_like(snp, snp.derived)
            and read_support(snp, variant) is None
        )

    @staticmethod
    def _damage_estimate(
        scores: dict[str, dict[str, int]], set_aside: dict[str, int], exposed: dict[str, int]
    ) -> tuple[int, int]:
        """
        (hits, trials) for the sample's damage-like rate, taken on branches with no
        counted derived call and an ancestral call that is not itself a trial. Each
        derived call set aside there for the sample to decide is a hit; each damage
        trial (_is_damage_trial) a miss. A branch chosen by a trial would join the
        estimate when that site is undamaged and leave it when the site is damaged,
        biasing the rate low.
        """
        hits = trials = 0
        for node_name, counts in scores.items():
            if counts["derived"] == 0 and counts["ancestral"] - exposed.get(node_name, 0) >= 1:
                hit = set_aside.get(node_name, 0)
                hits += hit
                trials += hit + exposed.get(node_name, 0)
        return hits, trials

    @staticmethod
    def _count_set_aside(
        scores: dict[str, dict[str, int]], set_aside: dict[str, int]
    ) -> dict[str, dict[str, int]]:
        """The scores with each branch's set-aside derived calls counted as derived."""
        counted = {}
        for node_name, counts in scores.items():
            n = set_aside.get(node_name, 0)
            counted[node_name] = {
                **counts,
                "derived": counts["derived"] + n,
                "missing": counts["missing"] - n,
                "damage": counts["damage"] - n,
            }
        return counted

    def _snp_stats(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> SNPStats:
        """Site counts for a called haplogroup's own branch and for its whole path."""
        if haplogroup not in self.tree:
            return SNPStats()
        empty = {"derived": 0, "ancestral": 0, "missing": 0, "damage": 0}
        branch = scores.get(haplogroup, empty)
        on_path = [scores.get(name, empty) for name in self.tree.path_to_root(haplogroup)]
        path = {key: sum(counts[key] for counts in on_path) for key in empty}
        return SNPStats(
            informative_tested=branch["derived"] + branch["ancestral"] + branch["missing"],
            derived=branch["derived"],
            ancestral=branch["ancestral"],
            missing=branch["missing"],
            filtered_damage=path["damage"],
            path_tested=path["derived"] + path["ancestral"] + path["missing"],
            path_derived=path["derived"],
            path_ancestral=path["ancestral"],
            path_missing=path["missing"],
        )

    def _site_usable(self, snp: SNP, variant: Variant) -> bool:
        """
        Decide whether an observed site may be used as evidence, in either engine.

        Applies --transversions-only and --damage-rescale. The ancient-mode
        damage filter stays heuristic-only: the Bayesian engine models damage
        in its likelihood instead.
        """
        from yallhap.ancient import is_transversion

        if self.transversions_only and not is_transversion(snp.ancestral, snp.derived):
            return False
        called = variant.called_allele
        if (
            self.damage_rescale != "none"
            and variant.quality is not None
            and called in (snp.ancestral, snp.derived)
        ):
            # A derived call is penalised by its change from the ancestral allele, as
            # before. An ancestral call is penalised only when it could be damage: a
            # derived C deaminated to an ancestral T (at a T>C site), or G to A
            rescaled: float = variant.quality
            if called == snp.derived:
                rescaled = apply_damage_rescale(
                    variant.quality, snp.ancestral, called, mode=self.damage_rescale
                )
            elif self._is_damage_like(snp, called):
                rescaled = apply_damage_rescale(
                    variant.quality, snp.derived, called, mode=self.damage_rescale
                )
            if rescaled < self.min_quality:
                return False
        return True

    def _is_damage_like(self, snp: SNP, called: str) -> bool:
        """
        Check if a call could be deamination of the site's other allele.

        C>T (G>A on the other strand) can fake a derived T/A at a C>T or G>A
        SNP, and fake an ancestral T/A at a T>C or A>G SNP.
        """
        other = snp.ancestral if called == snp.derived else snp.derived
        return (other, called) in {("C", "T"), ("G", "A")}

    def _find_best_haplogroup(
        self,
        haplogroup_scores: dict[str, dict[str, int]],
    ) -> tuple[str, float, QCScores]:
        """
        Find the best haplogroup assignment (the heuristic engine).

        1. Candidates are the haplogroups with a derived call and a confidence
           above 0, the geometric mean of QC1-QC3. Ancient mode drops those whose
           path is contradicted (`_path_contradicted`).
        2. The first non-empty tier is kept: fully supported branches, then
           looser backbone and derived-count thresholds, then confidence >= 0.5,
           then every candidate.
        3. Of those, the call has the most ancestors with 3 or more derived
           calls, then the greatest depth, then the most derived calls.

        Returns (haplogroup, confidence, qc_scores); "NA" when no candidate is left.
        """
        # Find all candidate haplogroups with derived calls
        candidates: list[tuple[str, float, QCScores, SNPStats]] = []

        for hg, scores in haplogroup_scores.items():
            if hg not in self.tree:
                continue

            # Must have at least some derived calls
            if scores["derived"] == 0:
                continue

            total = scores["derived"] + scores["ancestral"]
            if total == 0:
                continue

            # Calculate QC2: terminal marker consistency (derived ratio)
            qc2 = scores["derived"] / total

            # Calculate QC3: path consistency
            qc3 = self._calculate_path_score(hg, haplogroup_scores)

            # Calculate QC1: backbone consistency
            qc1 = self._calculate_backbone_score(hg, haplogroup_scores)

            # Combined confidence (geometric mean)
            confidence = (qc1 * qc2 * qc3) ** (1 / 3) if qc1 > 0 and qc2 > 0 and qc3 > 0 else 0

            if confidence > 0:
                qc = QCScores(qc1_backbone=qc1, qc2_terminal=qc2, qc3_path=qc3)
                stats = SNPStats(
                    informative_tested=total + scores["missing"],
                    derived=scores["derived"],
                    ancestral=scores["ancestral"],
                    missing=scores["missing"],
                )
                candidates.append((hg, confidence, qc, stats))

        # Ancient mode tolerates the ancestral calls that errors produce: a branch
        # is contradicted only when its ancestral calls are improbable at the error
        # rate. A count would grow with a branch's length, so backbone branches with
        # hundreds of sites would drop every candidate below them.
        if self.ancient_mode:
            candidates = [
                c for c in candidates if not self._path_contradicted(c[0], haplogroup_scores)
            ]

        if not candidates:
            return "NA", 0.0, QCScores()

        # Step 2: progressively looser thresholds on the backbone score (path
        # consistency, which filters out wrong lineages) and the derived count
        def filter_candidates(cands: list, min_backbone: float, min_derived: int) -> list:
            return [
                c
                for c in cands
                if (c[2].qc1_backbone or 0.0) >= min_backbone and c[3].derived >= min_derived
            ]

        # A branch is fully supported when it has as many derived calls as it can
        # offer (up to BRANCH_SUPPORT_K) and is consistent; short branches therefore
        # need every called SNP derived. Fall back to the count tiers when none is.
        def branch_supported(c: tuple[str, float, QCScores, SNPStats]) -> bool:
            n_positions = len(self._node_to_snp_info.get(c[0], ()))
            needed = max(BRANCH_MIN_DERIVED, min(BRANCH_SUPPORT_K, n_positions))
            return (
                (c[2].qc1_backbone or 0.0) >= 0.9
                and c[3].derived >= needed
                and (c[2].qc2_terminal or 0.0) >= BRANCH_MIN_DERIVED_RATIO
            )

        # Try strict thresholds first, then relax
        selected = (
            [c for c in candidates if branch_supported(c)]
            or filter_candidates(candidates, 0.9, 5)
            or filter_candidates(candidates, 0.9, 3)
            or filter_candidates(candidates, 0.8, 3)
            or filter_candidates(candidates, 0.8, 2)
            or filter_candidates(candidates, 0.7, 2)
            or [c for c in candidates if c[1] >= 0.5]
            or candidates
        )

        # Step 3: a deep haplogroup with no evidence in its ancestors is likely a
        # false positive, so lineage support ranks before depth
        def score_lineage_support(hg: str) -> int:
            """Count how many ancestors have derived calls."""
            path = list(self.tree.path_to_root(hg))
            support = 0
            for ancestor in path[1:]:  # Skip the haplogroup itself
                if ancestor in haplogroup_scores and haplogroup_scores[ancestor]["derived"] >= 3:
                    support += 1
            return support

        # Add lineage support to selection criteria
        selected.sort(
            key=lambda c: (
                score_lineage_support(c[0]),  # lineage support - PRIMARY
                self.tree.get(c[0]).depth,  # depth - SECONDARY
                c[3].derived,  # derived count - TERTIARY
            ),
            reverse=True,
        )

        # G11 prototype: the rule that may move the call below selected[0]
        best = _g11_rule(self, selected[0], candidates, haplogroup_scores, branch_supported)
        best_hg, best_confidence, best_qc, _ = best
        return best_hg, best_confidence, best_qc

    def _path_contradicted(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> bool:
        """Whether some branch from the root down to a haplogroup has too many ancestral calls."""
        for name in self.tree.path_to_root(haplogroup):
            counts = scores.get(name)
            if not counts or not counts["ancestral"]:
                continue
            called = counts["derived"] + counts["ancestral"]
            if (
                binomial_tail(counts["ancestral"], called, self.branch_error_rate)
                < self.branch_p_value
            ):
                return True
        return False

    def _calculate_path_score(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> float:
        """
        QC3: share of called ancestors inside the call's major clade that are
        mostly derived.

        The major clade is found on the tree (the nearest node at or above the
        call that is a major clade), not by a letter in the name, so IJK and
        HIJK do not count for an I call, nor DE for an E call.
        """
        matching = 0
        total = 0
        for ancestor in _same_clade_ancestors(self.tree.path_to_root(haplogroup)):
            counts = scores.get(ancestor)
            if not counts or counts["derived"] + counts["ancestral"] == 0:
                continue
            total += 1
            if counts["derived"] >= counts["ancestral"]:
                matching += 1
        return matching / total if total > 0 else 1.0

    def _calculate_backbone_score(
        self, haplogroup: str, scores: dict[str, dict[str, int]]
    ) -> float:
        """
        QC1: share of called branches on the path, the call's own included,
        whose derived calls are at least their ancestral ones.
        """
        matching = 0
        total = 0
        for node_name in self.tree.path_to_root(haplogroup):
            counts = scores.get(node_name)
            if not counts or counts["derived"] + counts["ancestral"] == 0:
                continue
            total += 1
            if counts["derived"] >= counts["ancestral"]:
                matching += 1
        return matching / total if total > 0 else 0.5

    def _get_alternatives(
        self, scores: dict[str, dict[str, int]], best_hg: str
    ) -> list[tuple[str, float]]:
        """
        Other branches most of whose called sites are derived, with that share.

        The call's own ancestors are left out: they are part of the call, not
        alternatives to it.
        """
        on_path = set(self.tree.path_to_root(best_hg)) if best_hg in self.tree else {best_hg}
        alternatives: list[tuple[str, float]] = []

        for hg, hg_scores in scores.items():
            if hg in on_path:
                continue

            total = hg_scores["derived"] + hg_scores["ancestral"]
            if total == 0:
                continue

            derived_ratio = hg_scores["derived"] / total
            if derived_ratio > 0.5:  # Only include reasonable alternatives
                alternatives.append((hg, round(derived_ratio, 3)))

        alternatives.sort(key=lambda x: x[1], reverse=True)

        return alternatives[:5]  # Return top 5 alternatives


# --- G11 prototype: candidate rules, chosen by $YALLHAP_G11_RULE (not for release) ---

_Candidate = tuple[str, float, QCScores, SNPStats]
G11_TIERS = ((0.9, 5), (0.9, 3), (0.8, 3), (0.8, 2), (0.7, 2))


def _g11_rule(
    engine: _HeuristicEngine,
    anchor: _Candidate,
    candidates: list[_Candidate],
    scores: dict[str, dict[str, int]],
    supported: Callable[[_Candidate], bool],
) -> _Candidate:
    rule = os.environ.get("YALLHAP_G11_RULE", "current")
    if rule == "current":
        return anchor
    if rule.startswith("descend:"):
        return _g11_descend(engine, anchor, candidates, scores, int(rule.split(":")[1]))
    if rule.startswith("walk:"):
        spec = rule.split(":")[1]
        return _g11_walk(engine, anchor, candidates, scores, int(spec[0]), spec.endswith("u"))
    if rule == "lineage_tiers":
        return _g11_lineage_tiers(engine, anchor, candidates, scores, supported)
    if rule == "inherit":
        return _g11_inherit(engine, anchor, candidates, scores, supported)
    raise ValueError(f"unknown YALLHAP_G11_RULE {rule!r}")


def _g11_below(
    engine: _HeuristicEngine, anchor: str, name: str, scores: dict[str, dict[str, int]]
) -> list[str] | None:
    """The branches strictly below anchor down to name, or None when name is not below it
    or one of them has more ancestral calls than derived."""
    if name == anchor:
        return None
    path = engine.tree.path_to_root(name)
    if anchor not in path:
        return None
    below = path[: path.index(anchor)]
    for node in below:
        counts = scores.get(node)
        if counts and counts["ancestral"] > counts["derived"]:
            return None
    return below


def _g11_consistent(c: _Candidate) -> bool:
    return (c[2].qc1_backbone or 0.0) >= 0.9 and (
        c[2].qc2_terminal or 0.0
    ) >= BRANCH_MIN_DERIVED_RATIO


def _g11_descend(
    engine: _HeuristicEngine,
    anchor: _Candidate,
    candidates: list[_Candidate],
    scores: dict[str, dict[str, int]],
    min_below: int,
) -> _Candidate:
    """Descend from the anchor to the consistent descendant with the most derived calls
    below the anchor (at least min_below), then the deepest; when another lineage below the
    anchor has as many, back off to the deepest candidate above both."""
    qualifying: list[tuple[int, int, _Candidate]] = []
    for c in candidates:
        below = _g11_below(engine, anchor[0], c[0], scores)
        if below is None or not _g11_consistent(c):
            continue
        derived = sum(scores[n]["derived"] for n in below if n in scores)
        if derived >= min_below:
            qualifying.append((derived, engine.tree.get(c[0]).depth, c))
    if not qualifying:
        return anchor
    qualifying.sort(key=lambda q: (q[0], q[1]), reverse=True)
    top_derived, _, top = qualifying[0]
    meet = top[0]
    for derived, _, c in qualifying[1:]:
        if derived < top_derived:
            break
        meet = engine.tree.common_ancestor(meet, c[0])
    if meet == top[0]:
        return top
    by_name = {c[0]: c for c in candidates}
    for name in engine.tree.path_to_root(meet):
        if name == anchor[0]:
            break
        if name in by_name:
            return by_name[name]
    return anchor


def _g11_lineage_tiers(
    engine: _HeuristicEngine,
    anchor: _Candidate,
    candidates: list[_Candidate],
    scores: dict[str, dict[str, int]],
    supported: Callable[[_Candidate], bool],
) -> _Candidate:
    """Rank the tiers again among the consistent descendants of the anchor, and repeat
    from the one chosen, leaving out the two catch-all tiers."""
    current = anchor
    while True:
        below = [c for c in candidates if _g11_below(engine, current[0], c[0], scores) is not None]
        selected = [c for c in below if supported(c)]
        for min_backbone, min_derived in G11_TIERS:
            if selected:
                break
            selected = [
                c
                for c in below
                if (c[2].qc1_backbone or 0.0) >= min_backbone and c[3].derived >= min_derived
            ]
        if not selected:
            return current
        selected.sort(key=lambda c: (engine.tree.get(c[0]).depth, c[3].derived), reverse=True)
        current = selected[0]


def _g11_inherit(
    engine: _HeuristicEngine,
    anchor: _Candidate,
    candidates: list[_Candidate],
    scores: dict[str, dict[str, int]],
    supported: Callable[[_Candidate], bool],
) -> _Candidate:
    """A consistent descendant of a fully supported branch joins the fully supported
    tier; the deepest wins, as in the tier sort."""
    names = {c[0] for c in candidates if supported(c)}
    if not names:
        return anchor
    joined = [
        c
        for c in candidates
        if c[0] in names
        or (_g11_consistent(c) and any(a in names for a in engine.tree.path_to_root(c[0])[1:]))
    ]

    def lineage_support(name: str) -> int:
        return sum(
            1
            for a in engine.tree.path_to_root(name)[1:]
            if a in scores and scores[a]["derived"] >= 3
        )

    joined.sort(
        key=lambda c: (lineage_support(c[0]), engine.tree.get(c[0]).depth, c[3].derived),
        reverse=True,
    )
    return joined[0]


def _g11_walk(
    engine: _HeuristicEngine,
    anchor: _Candidate,
    candidates: list[_Candidate],
    scores: dict[str, dict[str, int]],
    min_subtree: int,
    unique: bool,
) -> _Candidate:
    """Walk down from the anchor into the one child whose subtree holds at least min_subtree
    derived calls reachable without crossing a branch with more ancestral calls than
    derived; stop when no child or more than one does. With unique, a child holding the
    only reachable derived calls below the node may be entered on one. The call is the
    deepest candidate on the walk."""
    tree = engine.tree
    held: dict[str, int] = defaultdict(int)
    for c in candidates:
        below = _g11_below(engine, anchor[0], c[0], scores)
        if below is None or not _g11_consistent(c):
            continue
        for node in below:
            held[node] += c[3].derived
    by_name = {c[0]: c for c in candidates}
    best, node = anchor, anchor[0]
    while True:
        children = [ch for ch in tree.get(node).children_names if held.get(ch, 0) > 0]
        strong = [ch for ch in children if held[ch] >= min_subtree]
        if len(strong) == 1:
            node = strong[0]
        elif unique and not strong and len(children) == 1:
            node = children[0]
        else:
            return best
        if node in by_name:
            best = by_name[node]
