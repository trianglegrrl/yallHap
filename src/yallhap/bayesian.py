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
from collections.abc import Callable
from dataclasses import dataclass
from typing import Literal

from yallhap.scoring import DAMAGE_TRANSITIONS, score_variant_with_ad
from yallhap.snps import SNP, ReferenceGenome, SNPDatabase, consistent_sites
from yallhap.tree import Tree
from yallhap.vcf import Variant

# Type alias for prior types ("coalescent" is the old name of "edge-length")
PriorType = Literal["uniform", "edge-length", "coalescent"]

# Decides whether an observed site may be used as evidence (e.g. transversions only)
SiteFilter = Callable[[SNP, Variant], bool]

# Edge-length weight for a branch with no mutations (e.g. a YFull "X*" paragroup),
# so it stays possible but loses a tie with its parent
ZERO_LENGTH_WEIGHT = 0.5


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
        effective_error_rate = max(error_rate, 0.05)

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

        # Weight the evidence by call quality; damage enters the ratios below
        score = score_variant_with_ad(variant=variant, snp=snp, error_rate=error_rate)
        weight = max(0.1, score.weight)

        if is_ancient:
            ratio_derived, ratio_ancestral = _damage_log_ratios(
                snp, effective_error_rate, damage_rate
            )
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


def _damage_log_ratios(snp: SNP, error_rate: float, damage_rate: float) -> tuple[float, float]:
    """
    Log-likelihood ratios (derived call, ancestral call) for on vs off a branch,
    with deamination (C->T, G->A) able to change the true allele.

    If damage can turn the ancestral allele into the derived one (a C>T or G>A
    SNP), a derived call is weaker evidence: off the branch it appears with
    probability e + d. If damage can turn the derived allele into the ancestral
    one (a T>C or A>G SNP), an ancestral call is weaker evidence: on the branch
    it appears with probability e + d. Transversions are unaffected.
    """
    e, d = error_rate, damage_rate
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
        """
        if not 0.0 < error_rate < 0.5:
            raise ValueError(f"error_rate must be between 0 and 0.5, got {error_rate}")
        if not 0.0 <= damage_rate < 0.5:
            raise ValueError(f"damage_rate must be at least 0 and below 0.5, got {damage_rate}")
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

        # Build mapping from haplogroup -> SNPs
        # Strategy:
        # 1. First try tree's SNP assignments (node.snps) - this is authoritative
        # 2. Fall back to SNP database haplogroup field for test fixtures
        self._haplogroup_snps: dict[str, list[SNP]] = {}

        # Build SNP name to SNP lookup from database
        snp_name_to_snp: dict[str, SNP] = {}
        for snp in snp_db:
            snp_name_to_snp[snp.name] = snp
            # Handle comma-separated aliases
            for alias in snp.aliases:
                snp_name_to_snp[alias] = snp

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
                self._haplogroup_snps[node.name] = [snp for _, _, snp in sites]

        # Fallback: if tree has no SNPs defined, use SNP database haplogroup field
        # This supports test fixtures and simple databases
        if not tree_has_snps:
            for snp in snp_db:
                hg = snp.haplogroup
                if hg and hg in tree:
                    if hg not in self._haplogroup_snps:
                        self._haplogroup_snps[hg] = []
                    self._haplogroup_snps[hg].append(snp)

        # Position -> haplogroups with a SNP there, so a sample's likelihoods
        # are computed only for branches its calls can reach
        self._haplogroups_at_pos: dict[int, list[str]] = {}
        for hg, snps in self._haplogroup_snps.items():
            for pos in {snp.get_position(reference) for snp in snps} - {None}:
                self._haplogroups_at_pos.setdefault(pos, []).append(hg)  # type: ignore[arg-type]

    def _get_leaf_haplogroups(self) -> list[str]:
        """Get all leaf haplogroups (terminal nodes) in the tree."""
        leaves = []
        for node in self.tree.iter_depth_first():
            if not node.children_names:
                leaves.append(node.name)
        return leaves

    def _get_all_haplogroups(self) -> list[str]:
        """Get all haplogroups in the tree."""
        return list(self.tree.nodes.keys())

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
            snps = self._haplogroup_snps.get(haplogroup, [])
            bl = compute_branch_likelihood(
                branch_id=haplogroup,
                snps=snps,
                variants=variants,
                error_rate=self.error_rate,
                damage_rate=self.damage_rate if is_ancient else 0.0,
                is_ancient=is_ancient,
                reference=self.reference,
                site_filter=self.site_filter,
            )
            branch_likelihoods[haplogroup] = bl

        return branch_likelihoods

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
        path_log_likelihoods: dict[str, float] = {}

        for haplogroup in self.tree.nodes:
            path_ll = compute_path_likelihood(self.tree, haplogroup, branch_likelihoods)
            path_log_likelihoods[haplogroup] = path_ll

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
            Tuple of (best_haplogroup, posterior_probability, credible_set_95)
        """
        posteriors = self.compute_posteriors(variants, is_ancient)

        if not posteriors:
            return (self.tree.root.name, 0.0, [self.tree.root.name])

        best_hg, best_prob = posteriors[0]
        credible_set = self.get_credible_set(posteriors, threshold=0.95)

        return (best_hg, best_prob, credible_set)
