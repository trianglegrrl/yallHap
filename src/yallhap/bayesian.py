"""
Bayesian haplogroup classification.

Provides true probabilistic classification with:
- Branch likelihood calculation
- Path likelihood accumulation
- Posterior probability computation
- 95% credible set calculation
"""

from __future__ import annotations

import math
from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass
from functools import cached_property
from typing import Literal

from yallhap.config import DEFAULTS, check_min_posterior
from yallhap.errors import InputError
from yallhap.scoring import DAMAGE_TRANSITIONS, score_variant_with_ad
from yallhap.snps import SNP, ReferenceGenome, SNPDatabase, consistent_sites, snps_by_name
from yallhap.tree import Tree
from yallhap.vcf import Variant

# Type alias for prior types ("coalescent" is the old name of "edge-length")
PriorType = Literal["uniform", "edge-length", "coalescent"]

# Decides whether an observed site may be used as evidence (e.g. transversions only)
SiteFilter = Callable[[SNP, Variant], bool]

# Edge-length weight for a branch with no mutations (e.g. a YFull "X*" paragroup),
# so it stays possible but loses a tie with its parent
ZERO_LENGTH_WEIGHT = 0.5

# The call backs off from the most probable region to the nearest ancestor with a region
# of its own (observed, or the root) with at least this share of the posterior on its
# lineage (its subtree and its ancestors). A region (a node and
# its unobserved descendants) takes the prior of every node in it, so at low coverage
# a large sibling clade reached by one damaged or erroneous call can be the most
# probable region. On the K6b simulation (non-UDG, 10% of sites) that put 4.0-4.8% of
# men off lineage with --ancient; 0.8 left 0.8-2.8%, 0.9 leaves 0-1.6% (M3).
MIN_LINEAGE_POSTERIOR = 0.9

# --ancient assumes at least this error rate, which caps each site's evidence at
# ln(0.99 / 0.01). On the K6b simulation 0.05 left --ancient 2-7 exact calls in 100 behind
# plain mode at full coverage; 0.005 put 5 of 100 men off lineage on grch37 at a true
# error of 5% (0.01: 3, 0.05: 2).
ANCIENT_MIN_ERROR_RATE = 0.01


def compute_coalescent_prior(
    tree: Tree,
    prior_type: PriorType = "uniform",
) -> dict[str, float]:
    """
    Compute prior probabilities for all haplogroups in tree.

    Based on pathPhynder's calculate.prior function. The edge-length prior
    weights each haplogroup by the number of mutation events on the branch
    above it, so longer branches, which collect more samples under a
    coalescent, are a priori more likely.

    Args:
        tree: Y-chromosome phylogenetic tree
        prior_type: Type of prior to compute:
            - "uniform": Equal weight to all haplogroups
            - "edge-length" (or its old name "coalescent"): weight proportional
              to branch length, ZERO_LENGTH_WEIGHT for branches without mutations

    Returns:
        Dict of haplogroup -> prior probability (sums to 1.0)
    """
    nodes = list(tree.nodes.values())
    if not nodes:
        return {}

    if prior_type == "uniform":
        return dict.fromkeys((node.name for node in nodes), 1.0 / len(nodes))

    weights = {node.name: float(node.mutation_count) or ZERO_LENGTH_WEIGHT for node in nodes}
    total = sum(weights.values())
    return {name: weight / total for name, weight in weights.items()}


@dataclass
class BranchLikelihood:
    """
    Likelihood contribution from a single branch.

    Attributes:
        branch_id: Haplogroup name for this branch
        log_likelihood: Log-likelihood contribution
        derived_count: Number of derived calls on this branch
        ancestral_count: Number of ancestral calls on this branch
    """

    branch_id: str
    log_likelihood: float
    derived_count: int
    ancestral_count: int


def compute_branch_likelihood(
    branch_id: str,
    snps: list[SNP],
    variants: dict[int, Variant],
    error_rate: float = 0.001,
    damage_rate: float = 0.1,
    is_ancient: bool = False,
    reference: ReferenceGenome = "grch38",
    site_filter: SiteFilter | None = None,
) -> BranchLikelihood:
    """
    Compute log-likelihood RATIO for a single branch.

    Uses a Bayes factor approach comparing:
    - P(data | descended through this branch) vs
    - P(data | NOT descended through this branch)

    The log-likelihood ratio:
    - Derived match: log((1-e)/e) ≈ +7 (strong support for being on branch)
    - Ancestral mismatch: log(e/(1-e)) ≈ -7 (strong evidence against)

    This ensures that derived matches ADD positive evidence,
    allowing deep haplogroups to outscore shallow ones.

    Args:
        branch_id: Haplogroup name
        snps: List of SNPs defining this branch
        variants: Dict of position -> Variant for observed data
        error_rate: Expected sequencing error rate
        damage_rate: Expected ancient DNA damage rate
        is_ancient: Whether to apply damage modeling
        reference: Reference genome for position lookup
        site_filter: Optional predicate; sites it rejects contribute nothing

    Returns:
        BranchLikelihood with log-likelihood ratio and counts
    """
    if not snps:
        # No SNPs for this branch = neutral contribution
        return BranchLikelihood(
            branch_id=branch_id,
            log_likelihood=0.0,
            derived_count=0,
            ancestral_count=0,
        )

    total_log_lik = 0.0
    derived_count = 0
    ancestral_count = 0

    # For ancient samples, use higher error rate to account for damage
    effective_error_rate = error_rate
    if is_ancient:
        # Ancient samples have higher error rate due to damage
        # Be more lenient with mismatches
        effective_error_rate = max(error_rate, ANCIENT_MIN_ERROR_RATE)

    # Precompute log-likelihood ratios
    # On branch: expect derived with prob (1-e), ancestral with prob e
    # Off branch: expect ancestral with prob (1-e), derived with prob e
    # Log-ratio for derived: log((1-e)/e)
    # Log-ratio for ancestral: log(e/(1-e)) = -log((1-e)/e)
    log_ratio_derived = math.log((1.0 - effective_error_rate) / effective_error_rate)
    log_ratio_ancestral = -log_ratio_derived

    seen_positions: set[int] = set()

    for snp in snps:
        position = snp.get_position(reference)
        if position is None or position in seen_positions:
            # Synonymous SNP names share a site: one observation, not several
            continue
        seen_positions.add(position)

        variant = variants.get(position)
        if variant is None:
            # No data at this position - neutral (ratio = 1, log = 0)
            continue

        called = variant.called_allele
        if called is None or called not in (snp.ancestral, snp.derived):
            # No-call or third allele: no evidence for or against the branch
            continue
        if site_filter is not None and not site_filter(snp, variant):
            continue

        # GQ sets the site's error, never above what a call without GQ counts for:
        # the weight is a GQ-less call's (from AD alone), the error at least
        # --error-rate (M4). GQ 3 or below (an error of 0.5 or worse) counts as no evidence.
        site_error = effective_error_rate
        if variant.quality is not None:
            # A negative GQ counts as GQ 0 (10^(-GQ/10) would overflow far below 0)
            site_error = max(site_error, math.pow(10, -max(variant.quality, 0) / 10.0))
            if site_error >= 0.5:
                continue
        score = score_variant_with_ad(
            variant=variant, snp=snp, error_rate=error_rate, use_quality=False
        )
        weight = max(0.1, score.weight)

        if is_ancient:
            ratios = _damage_log_ratios(snp, site_error, damage_rate)
            if ratios is None:
                continue
            ratio_derived, ratio_ancestral = ratios
        elif site_error > effective_error_rate:
            ratio_derived = math.log((1.0 - site_error) / site_error)
            ratio_ancestral = -ratio_derived
        else:
            ratio_derived, ratio_ancestral = log_ratio_derived, log_ratio_ancestral

        if score.is_derived:
            derived_count += 1
            # Derived call SUPPORTS being on this branch
            total_log_lik += ratio_derived * weight
        else:
            ancestral_count += 1
            # Ancestral call CONTRADICTS being on this branch
            total_log_lik += ratio_ancestral * weight

    return BranchLikelihood(
        branch_id=branch_id,
        log_likelihood=total_log_lik,
        derived_count=derived_count,
        ancestral_count=ancestral_count,
    )


def _damage_log_ratios(
    snp: SNP, error_rate: float, damage_rate: float
) -> tuple[float, float] | None:
    """
    Log-likelihood ratios (derived call, ancestral call) for on vs off a branch,
    with deamination (C->T, G->A) able to change the true allele.

    If damage can turn the ancestral allele into the derived one (a C>T or G>A
    SNP), a derived call is weaker evidence: off the branch it appears with
    probability e + d. If damage can turn the derived allele into the ancestral
    one (a T>C or A>G SNP), an ancestral call is weaker evidence: on the branch
    it appears with probability e + d. Transversions are unaffected.

    Returns None (the site is no evidence) at a damage-type site where e + d
    reaches 1 - e: from there every ratio has the wrong sign, and where 1 - e - d
    reaches 0 the logarithm is undefined.
    """
    e, d = error_rate, damage_rate
    damage_type = (snp.ancestral, snp.derived) in DAMAGE_TRANSITIONS or (
        snp.derived,
        snp.ancestral,
    ) in DAMAGE_TRANSITIONS
    if damage_type and 1 - e <= e + d:
        return None
    if (snp.ancestral, snp.derived) in DAMAGE_TRANSITIONS:
        return math.log((1 - e) / (e + d)), math.log(e / (1 - e - d))
    if (snp.derived, snp.ancestral) in DAMAGE_TRANSITIONS:
        return math.log((1 - e - d) / e), math.log((e + d) / (1 - e))
    ratio = math.log((1 - e) / e)
    return ratio, -ratio


def compute_path_likelihood(
    tree: Tree,
    haplogroup: str,
    branch_likelihoods: dict[str, BranchLikelihood],
) -> float:
    """
    Compute total log-likelihood for a path from root to haplogroup.

    The path likelihood is the sum of branch log-likelihoods along
    the path from root to the target haplogroup.

    Args:
        tree: The phylogenetic tree
        haplogroup: Target haplogroup name
        branch_likelihoods: Pre-computed branch likelihoods

    Returns:
        Total log-likelihood for the path
    """
    path = tree.path_to_root(haplogroup)
    total_log_lik = 0.0

    for node_name in path:
        if node_name in branch_likelihoods:
            total_log_lik += branch_likelihoods[node_name].log_likelihood

    return total_log_lik


class BayesianClassifier:
    """
    Bayesian haplogroup classifier using tree-aware likelihood calculation.

    Computes true posterior probabilities for haplogroup assignments
    by evaluating path likelihoods through the phylogenetic tree.
    """

    def __init__(
        self,
        tree: Tree,
        snp_db: SNPDatabase,
        error_rate: float = 0.001,
        damage_rate: float = 0.1,
        reference: ReferenceGenome = "grch38",
        use_haplogroup_prior: bool = False,
        prior_type: PriorType = "uniform",
        site_filter: SiteFilter | None = None,
        snp_names: Callable[[], Mapping[str, SNP]] | None = None,
        min_posterior: float = DEFAULTS.min_posterior,
    ):
        """
        Initialize Bayesian classifier.

        Args:
            tree: Y-chromosome phylogenetic tree
            snp_db: SNP database with haplogroup markers
            error_rate: Expected sequencing error rate
            damage_rate: Expected ancient DNA damage rate (for is_ancient mode)
            reference: Reference genome for position lookup
            use_haplogroup_prior: Whether to use population-based priors (deprecated)
            prior_type: Type of prior to use ("uniform" or "coalescent")
            site_filter: Optional predicate deciding which observed sites count
            snp_names: Gives the tree's names -> SNPs (yallhap.snps.snps_by_name) on
                `reference`; HaplogroupClassifier passes its own so the database is
                read once. Built here when not given.
            min_posterior: Least clade posterior a call may have (see lineage_call)
        """
        if not 0.0 < error_rate < 0.5:
            raise InputError(f"error_rate must be between 0 and 0.5, got {error_rate}")
        if not 0.0 <= damage_rate < 0.5:
            raise InputError(f"damage_rate must be at least 0 and below 0.5, got {damage_rate}")
        check_min_posterior(min_posterior)
        self.min_posterior = min_posterior
        self.tree = tree
        self.snp_db = snp_db
        self.error_rate = error_rate
        self.damage_rate = damage_rate
        self.reference = reference
        self.use_haplogroup_prior = use_haplogroup_prior
        self.prior_type = prior_type
        self.site_filter = site_filter

        # Compute prior based on prior_type
        self._prior = compute_coalescent_prior(tree, prior_type)
        self._snp_names = snp_names

    @cached_property
    def _haplogroup_snps(self) -> dict[str, list[SNP]]:
        """
        Each haplogroup's SNPs, one per site: the tree's own, or, for a tree that names
        none (test fixtures), those the database gives that haplogroup.
        """
        tree, snp_db, reference = self.tree, self.snp_db, self.reference
        found: dict[str, list[SNP]] = {}
        snp_name_to_snp = (
            snps_by_name(snp_db, tree.snp_names(), reference)
            if self._snp_names is None
            else self._snp_names()
        )

        # Map each tree node's SNPs to SNP objects, one per site; sites whose
        # synonyms disagree on polarity are left out (see consistent_sites)
        tree_has_snps = False
        for node in tree.iter_depth_first():
            named: list[tuple[str, SNP]] = []
            for snp_name in node.snps:
                tree_has_snps = True
                # Handle comma-separated SNP names (e.g., "MF48436, PF6419")
                for name_part in snp_name.split(","):
                    name_part = name_part.strip()
                    if name_part in snp_name_to_snp:
                        named.append((name_part, snp_name_to_snp[name_part]))
            sites, _ = consistent_sites(named, reference)
            if sites:
                found[node.name] = [snp for _, _, snp in sites]

        # Fallback: if tree has no SNPs defined, use SNP database haplogroup field
        # This supports test fixtures and simple databases
        if not tree_has_snps:
            for snp in snp_db:
                hg = snp.haplogroup
                if hg and hg in tree:
                    found.setdefault(hg, []).append(snp)
        return found

    @cached_property
    def _haplogroups_at_pos(self) -> dict[int, list[str]]:
        """
        Position -> haplogroups with a SNP there, so a sample's likelihoods are computed
        only for branches its calls can reach.
        """
        at: dict[int, list[str]] = {}
        for hg, snps in self._haplogroup_snps.items():
            for pos in {snp.get_position(self.reference) for snp in snps} - {None}:
                at.setdefault(pos, []).append(hg)  # type: ignore[arg-type]
        return at

    def database_sites(self) -> dict[str, list[tuple[int, tuple[str, str]]]]:
        """Each haplogroup's sites as (position, alleles), the first SNP at each position."""
        sites: dict[str, list[tuple[int, tuple[str, str]]]] = {}
        for hg, snps in self._haplogroup_snps.items():
            first: dict[int, tuple[str, str]] = {}
            for snp in snps:
                position = snp.get_position(self.reference)
                if position is not None:
                    first.setdefault(position, (snp.ancestral, snp.derived))
            sites[hg] = list(first.items())
        return sites

    def log_prior(self) -> list[float]:
        """The log of each node's prior, in the tree's order."""
        even = 1.0 / len(self.tree.nodes)
        priors = (self._prior.get(name, even) for name in self.tree.nodes)
        return [math.log(p) if p > 0 else -100.0 for p in priors]

    def site_evidence(self, snp: SNP, variant: Variant, is_ancient: bool) -> BranchLikelihood:
        """What one call says at one site, as a branch with only that site."""
        return self._likelihood("", [snp], {variant.position: variant}, is_ancient)

    def _compute_all_branch_likelihoods(
        self,
        variants: dict[int, Variant],
        is_ancient: bool = False,
    ) -> dict[str, BranchLikelihood]:
        """
        Compute branch likelihoods for all haplogroups.

        Args:
            variants: Dict of position -> Variant
            is_ancient: Whether to apply damage modeling

        Returns:
            Dict of haplogroup -> BranchLikelihood
        """
        # A branch with no call at any of its sites contributes nothing
        reached = {
            hg
            for pos, variant in variants.items()
            if variant.called_allele is not None
            for hg in self._haplogroups_at_pos.get(pos, ())
        }
        branch_likelihoods: dict[str, BranchLikelihood] = {}

        for haplogroup in self.tree.nodes:
            if haplogroup not in reached:
                branch_likelihoods[haplogroup] = BranchLikelihood(haplogroup, 0.0, 0, 0)
                continue
            branch_likelihoods[haplogroup] = self._branch_likelihood(
                haplogroup, variants, is_ancient
            )

        return branch_likelihoods

    def _branch_likelihood(
        self, haplogroup: str, variants: dict[int, Variant], is_ancient: bool
    ) -> BranchLikelihood:
        """One branch's likelihood ratio and counts, with this classifier's options."""
        snps = self._haplogroup_snps.get(haplogroup, [])
        return self._likelihood(haplogroup, snps, variants, is_ancient)

    def _likelihood(
        self, haplogroup: str, snps: list[SNP], variants: dict[int, Variant], is_ancient: bool
    ) -> BranchLikelihood:
        return compute_branch_likelihood(
            branch_id=haplogroup,
            snps=snps,
            variants=variants,
            error_rate=self.error_rate,
            damage_rate=self.damage_rate if is_ancient else 0.0,
            is_ancient=is_ancient,
            reference=self.reference,
            site_filter=self.site_filter,
        )

    def contested_branches(
        self,
        posteriors: list[tuple[str, float]],
        variants: dict[int, Variant],
        is_ancient: bool = False,
    ) -> frozenset[str]:
        """
        The branches from the most probable node to the root that a call can't end on.

        A branch is contested when a call that counts as evidence is ancestral there and
        the derived ones don't outnumber such calls. The branch's likelihoods then cancel
        and the prior, which grows with the size of the subtree, would decide.
        """
        path = self.tree.path_to_root(posteriors[0][0]) if posteriors else []
        counts = ((name, self._branch_likelihood(name, variants, is_ancient)) for name in path)
        return frozenset(name for name, bl in counts if 0 < bl.ancestral_count >= bl.derived_count)

    def compute_posteriors(
        self,
        variants: dict[int, Variant],
        is_ancient: bool = False,
    ) -> list[tuple[str, float]]:
        """
        Compute posterior probabilities for all haplogroups.

        Args:
            variants: Dict of position -> Variant for observed data
            is_ancient: Whether to apply ancient DNA damage modeling

        Returns:
            List of (haplogroup, posterior) tuples, sorted by posterior descending
        """
        # Compute all branch likelihoods
        branch_likelihoods = self._compute_all_branch_likelihoods(variants, is_ancient)

        # Compute path likelihoods for all haplogroups
        path_log_likelihoods = self._path_log_likelihoods(branch_likelihoods)

        # Convert log-likelihoods to posteriors using log-sum-exp trick
        # for numerical stability
        if not path_log_likelihoods:
            return []
        max_log_lik = max(path_log_likelihoods.values())

        # A node whose branch has no observed call has its parent's likelihood
        # (an X* paragroup, a SNP-less node, an unobserved subtree), so the data
        # can't tell them apart: its mass goes to the nearest observed ancestor.
        representative = self._observed_representatives(branch_likelihoods)

        unnormalized: dict[str, float] = {}
        for hg, log_lik in path_log_likelihoods.items():
            prior = self._prior.get(hg, 1.0 / len(path_log_likelihoods))
            log_prior = math.log(prior) if prior > 0 else -100.0
            rep = representative[hg]
            unnormalized[rep] = unnormalized.get(rep, 0.0) + math.exp(
                log_lik - max_log_lik + log_prior
            )

        total = sum(unnormalized.values())
        if total == 0:
            posteriors = [(hg, 1.0 / len(unnormalized)) for hg in unnormalized]
        else:
            posteriors = [(hg, prob / total) for hg, prob in unnormalized.items()]

        # Highest posterior first; ties go to the shallower node, then by name
        posteriors.sort(key=lambda x: (-x[1], self.tree.get(x[0]).depth, x[0]))

        return posteriors

    def _path_log_likelihoods(
        self, branch_likelihoods: dict[str, BranchLikelihood]
    ) -> dict[str, float]:
        """
        Every node's compute_path_likelihood, in tree order, without walking each path.

        compute_path_likelihood adds the branch log-likelihoods from the node up to the
        root. Adding a branch's 0.0 leaves a float sum unchanged, so only the branches
        with a nonzero log-likelihood are added here, in the same order: the result is
        identical, bit for bit. Every node below the same nonzero branch, with none in
        between, has that branch's sum, so each sum is computed once.
        """
        # Per node in depth-first order: the nearest node at or above it with a
        # nonzero branch, and for each such node its sum, from the one above it
        nearest: dict[str, str | None] = {}
        sums: dict[str, float] = {}
        above: dict[str, str | None] = {}
        for node in self.tree.iter_depth_first():
            parent = None if node.parent_name is None else nearest.get(node.parent_name)
            bl = branch_likelihoods.get(node.name)
            if bl is not None and bl.log_likelihood != 0.0:
                nearest[node.name] = node.name
                above[node.name] = parent
                total = 0.0
                step: str | None = node.name
                while step is not None:
                    total += branch_likelihoods[step].log_likelihood
                    step = above[step]
                sums[node.name] = total
            else:
                nearest[node.name] = parent

        path_log_likelihoods: dict[str, float] = {}
        for haplogroup in self.tree.nodes:
            if haplogroup not in nearest:  # not under the root: sum its path directly
                path_log_likelihoods[haplogroup] = compute_path_likelihood(
                    self.tree, haplogroup, branch_likelihoods
                )
                continue
            top = nearest[haplogroup]
            path_log_likelihoods[haplogroup] = 0.0 if top is None else sums[top]
        return path_log_likelihoods

    def _observed_representatives(
        self, branch_likelihoods: dict[str, BranchLikelihood]
    ) -> dict[str, str]:
        """Map each node to itself if its branch has a call, else to its parent's representative."""
        representative: dict[str, str] = {}
        for node in self.tree.iter_depth_first():
            bl = branch_likelihoods.get(node.name)
            observed = bl is not None and bl.derived_count + bl.ancestral_count > 0
            if observed or node.parent_name is None:
                representative[node.name] = node.name
            else:
                representative[node.name] = representative[node.parent_name]
        return representative

    def _mass_by_ancestor(
        self, path: list[str], posteriors: list[tuple[str, float]]
    ) -> list[float]:
        """The posterior each node of a path to the root adds to its clade.

        Each region counts once, at the deepest node of the path at or above it.
        """
        attach = {name: k for k, name in enumerate(path)}
        mass = [0.0] * len(path)
        for hg, prob in posteriors:
            if not prob:  # most of a large tree's; it adds nothing
                continue
            chain = []
            node = hg
            while node not in attach:
                chain.append(node)
                node = self.tree.get(node).parent_name  # type: ignore[assignment]
            k = attach[node]
            attach.update(dict.fromkeys(chain, k))
            mass[k] += prob
        return mass

    def lineage_call(
        self,
        posteriors: list[tuple[str, float]],
        min_lineage: float = MIN_LINEAGE_POSTERIOR,
        contested: Collection[str] = (),
    ) -> tuple[str, float]:
        """
        The call and its clade posterior: the most probable node, or the nearest
        ancestor with a region of its own (an observed node, or the root) that has
        at least min_lineage of the posterior on its lineage. If that node's clade
        posterior is under self.min_posterior, the call steps up to the nearest
        ancestor whose clade posterior reaches it. A call that would end on a contested
        branch (see contested_branches) goes on up to the nearest observed node that isn't
        contested, or the root.

        A node's lineage mass is its clade (the posterior of every region in its
        subtree) plus its ancestors' own regions: the chance the call is the true
        node, an ancestor or a descendant of it. An unobserved intermediate is not a
        candidate for the lineage rule: on the K6b simulation (seed 7, the batch,
        harsh cells and the grch38 grid) allowing it only moved calls from an ancestor
        of the true node to another lineage, and raised the on-lineage calibration
        error. The floor may stop at one, since its clade alone must hold min_posterior,
        but not above a contested branch, which would be all that favours it.

        Args:
            posteriors: compute_posteriors' output, highest first
            min_lineage: Lineage mass the call must reach
            contested: Branches the call can't end on

        Returns:
            (haplogroup, posterior that the man is at it or below it)
        """
        best = posteriors[0][0]
        path = self.tree.path_to_root(best)  # best first, the root last
        in_subtree = self._mass_by_ancestor(path, posteriors)

        own = dict(posteriors)
        clade = 0.0
        above = sum(own.get(name, 0.0) for name in path)
        on_lineage = False
        passed_contested = False
        for k, name in enumerate(path):
            clade += in_subtree[k]
            above -= own.get(name, 0.0)
            on_lineage = on_lineage or (name in own and clade + above >= min_lineage - 1e-12)
            passed_contested = passed_contested or name in contested
            allowed = not passed_contested or (name in own and name not in contested)
            if allowed and on_lineage and clade >= self.min_posterior - 1e-12:
                return name, min(clade, 1.0)
        return path[-1], 1.0

    def get_credible_set(
        self,
        posteriors: list[tuple[str, float]],
        threshold: float = 0.95,
    ) -> list[str]:
        """
        Get the smallest set of haplogroups containing given probability mass.

        Args:
            posteriors: List of (haplogroup, posterior) tuples, sorted descending
            threshold: Cumulative probability threshold (default 0.95)

        Returns:
            List of haplogroup names in the credible set
        """
        credible_set: list[str] = []
        cumulative = 0.0

        for hg, prob in posteriors:
            credible_set.append(hg)
            cumulative += prob
            if cumulative >= threshold:
                break

        return credible_set

    def classify(
        self,
        variants: dict[int, Variant],
        is_ancient: bool = False,
    ) -> tuple[str, float, list[str]]:
        """
        Classify sample to best haplogroup with posterior and credible set.

        Args:
            variants: Dict of position -> Variant
            is_ancient: Whether to apply ancient DNA damage modeling

        Returns:
            Tuple of (haplogroup, clade posterior, credible_set_95); the haplogroup
            is lineage_call's
        """
        posteriors = self.compute_posteriors(variants, is_ancient)

        if not posteriors:
            return (self.tree.root.name, 0.0, [self.tree.root.name])

        contested = self.contested_branches(posteriors, variants, is_ancient)
        best_hg, best_prob = self.lineage_call(posteriors, contested=contested)
        credible_set = self.get_credible_set(posteriors, threshold=0.95)

        return (best_hg, best_prob, credible_set)
