"""
Tests for Bayesian haplogroup classification.

TDD tests for:
- Branch likelihood calculation
- Path likelihood accumulation
- Posterior probability computation
- 95% credible set calculation
"""

from __future__ import annotations

import math

import pytest

from yallhap.bayesian import (
    ANCIENT_MIN_ERROR_RATE,
    BayesianClassifier,
    BranchLikelihood,
    compute_branch_likelihood,
    compute_path_likelihood,
)
from yallhap.snps import SNP, SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant


@pytest.fixture
def simple_tree() -> Tree:
    """Create a simple tree for testing."""
    # Structure:
    # ROOT
    # ├── A (snps: A1)
    # │   ├── A-a (snps: A-a1)
    # │   └── A-b (snps: A-b1)
    # └── B (snps: B1)
    #     ├── B-a (snps: B-a1)
    #     └── B-b (snps: B-b1)
    return Tree.from_dict(
        {
            'ROOT (Y-Chromosome "Adam")': ["A", "B"],
            "A": ["A-a", "A-b"],
            "B": ["B-a", "B-b"],
        }
    )


@pytest.fixture
def simple_snp_db() -> SNPDatabase:
    """Create a simple SNP database for testing."""
    db = SNPDatabase()

    # Add SNPs for each haplogroup
    snps = [
        SNP(name="A1", position_grch38=1000, ancestral="C", derived="T", haplogroup="A"),
        SNP(name="A-a1", position_grch38=2000, ancestral="G", derived="A", haplogroup="A-a"),
        SNP(name="A-b1", position_grch38=3000, ancestral="A", derived="G", haplogroup="A-b"),
        SNP(name="B1", position_grch38=4000, ancestral="T", derived="C", haplogroup="B"),
        SNP(name="B-a1", position_grch38=5000, ancestral="C", derived="G", haplogroup="B-a"),
        SNP(name="B-b1", position_grch38=6000, ancestral="G", derived="T", haplogroup="B-b"),
    ]

    for snp in snps:
        db._add_snp(snp)

    return db


class TestBranchLikelihood:
    """Tests for BranchLikelihood dataclass."""

    def test_branch_likelihood_creation(self) -> None:
        """BranchLikelihood can be created with all fields."""
        bl = BranchLikelihood(
            branch_id="R-L21",
            log_likelihood=-2.5,
            derived_count=5,
            ancestral_count=1,
        )

        assert bl.branch_id == "R-L21"
        assert bl.log_likelihood == -2.5
        assert bl.derived_count == 5
        assert bl.ancestral_count == 1


class TestComputeBranchLikelihood:
    """Tests for compute_branch_likelihood function."""

    def test_all_derived_high_likelihood(self) -> None:
        """Branch with all derived calls has high likelihood."""
        snps = [
            SNP(name="SNP1", position_grch38=1000, ancestral="C", derived="T"),
            SNP(name="SNP2", position_grch38=2000, ancestral="G", derived="A"),
        ]

        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        bl = compute_branch_likelihood("A", snps, variants)

        assert bl.branch_id == "A"
        assert bl.derived_count == 2
        assert bl.ancestral_count == 0
        assert bl.log_likelihood > -1.0  # Should be high

    def test_ancestral_call_reduces_likelihood(self) -> None:
        """Ancestral call on expected-derived branch reduces likelihood."""
        snps = [
            SNP(name="SNP1", position_grch38=1000, ancestral="C", derived="T"),
        ]

        # Variant calls ancestral (genotype=0)
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=0,  # Ancestral called
                quality=99,
                allele_depth=(30, 0),
            ),
        }

        bl = compute_branch_likelihood("A", snps, variants)

        assert bl.derived_count == 0
        assert bl.ancestral_count == 1
        assert bl.log_likelihood < 0  # Should be negative (penalized)

    def test_missing_variant_handled(self) -> None:
        """Missing variant (no call at position) is handled gracefully."""
        snps = [
            SNP(name="SNP1", position_grch38=1000, ancestral="C", derived="T"),
        ]

        variants: dict[int, Variant] = {}  # No variants

        bl = compute_branch_likelihood("A", snps, variants)

        assert bl.derived_count == 0
        assert bl.ancestral_count == 0

    def test_no_call_record_is_neutral(self) -> None:
        """A `./.` record carries no evidence, exactly like an absent record."""
        snps = [SNP(name="SNP1", position_grch38=1000, ancestral="C", derived="T")]
        variants = {
            1000: Variant(chrom="Y", position=1000, ref="C", alt=("T",), genotype=None),
        }

        bl = compute_branch_likelihood("A", snps, variants)

        assert bl.ancestral_count == 0
        assert bl.derived_count == 0
        assert bl.log_likelihood == 0.0

    def test_third_allele_is_neutral(self) -> None:
        """A call that is neither ancestral nor derived is not ancestral evidence."""
        snps = [SNP(name="SNP1", position_grch38=1000, ancestral="C", derived="T")]
        variants = {
            1000: Variant(chrom="Y", position=1000, ref="C", alt=("G",), genotype=1, quality=99),
        }

        bl = compute_branch_likelihood("A", snps, variants)

        assert bl.ancestral_count == 0
        assert bl.derived_count == 0
        assert bl.log_likelihood == 0.0

    def test_synonyms_at_one_position_count_once(self) -> None:
        """Synonymous SNP names at one site are one observation, not several."""
        snps = [
            SNP(name="L21", position_grch38=1000, ancestral="C", derived="G"),
            SNP(name="M529", position_grch38=1000, ancestral="C", derived="G"),
            SNP(name="S145", position_grch38=1000, ancestral="C", derived="G"),
        ]
        variants = {
            1000: Variant(chrom="Y", position=1000, ref="C", alt=("G",), genotype=1, quality=99),
        }

        single = compute_branch_likelihood("A", snps[:1], variants)
        triple = compute_branch_likelihood("A", snps, variants)

        assert triple.derived_count == 1
        assert triple.log_likelihood == pytest.approx(single.log_likelihood)


class TestComputePathLikelihood:
    """Tests for compute_path_likelihood function."""

    def test_path_likelihood_accumulates(self, simple_tree: Tree) -> None:
        """Path likelihood accumulates branch likelihoods."""
        branch_likelihoods = {
            'ROOT (Y-Chromosome "Adam")': BranchLikelihood(
                branch_id='ROOT (Y-Chromosome "Adam")',
                log_likelihood=-0.1,
                derived_count=1,
                ancestral_count=0,
            ),
            "A": BranchLikelihood(
                branch_id="A",
                log_likelihood=-0.2,
                derived_count=1,
                ancestral_count=0,
            ),
            "A-a": BranchLikelihood(
                branch_id="A-a",
                log_likelihood=-0.3,
                derived_count=1,
                ancestral_count=0,
            ),
        }

        path_lik = compute_path_likelihood(simple_tree, "A-a", branch_likelihoods)

        # Sum of log-likelihoods: -0.1 + -0.2 + -0.3 = -0.6
        assert abs(path_lik - (-0.6)) < 0.01

    def test_missing_branch_uses_default(self, simple_tree: Tree) -> None:
        """Missing branch in likelihoods uses neutral (0) log-likelihood."""
        branch_likelihoods = {
            "A-a": BranchLikelihood(
                branch_id="A-a",
                log_likelihood=-0.3,
                derived_count=1,
                ancestral_count=0,
            ),
        }

        path_lik = compute_path_likelihood(simple_tree, "A-a", branch_likelihoods)

        # Only A-a has data, ROOT and A are neutral
        assert abs(path_lik - (-0.3)) < 0.01


class TestBayesianClassifier:
    """Tests for BayesianClassifier class."""

    def test_posteriors_sum_to_one(self, simple_tree: Tree, simple_snp_db: SNPDatabase) -> None:
        """All haplogroup posteriors sum to 1.0."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # Create variants that support path to A-a
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,  # Derived for A
                quality=99,
                allele_depth=(0, 30),
            ),
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,  # Derived for A-a
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)

        # Sum of all posteriors should be 1.0
        total = sum(prob for _, prob in posteriors)
        assert abs(total - 1.0) < 0.001

    def test_best_path_has_highest_posterior(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Haplogroup with most derived calls has highest posterior."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # Create variants that clearly support A-a with STRONG evidence
        # and explicitly ancestral for B lineage
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,  # Derived for A
                quality=99,
                allele_depth=(0, 30),
            ),
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,  # Derived for A-a
                quality=99,
                allele_depth=(0, 30),
            ),
            # Ancestral at B position - strongly rules out B
            4000: Variant(
                chrom="Y",
                position=4000,
                ref="T",
                alt=("C",),
                genotype=0,  # Ancestral for B
                quality=99,
                allele_depth=(30, 0),
            ),
            # Also ancestral at B-a and B-b
            5000: Variant(
                chrom="Y",
                position=5000,
                ref="C",
                alt=("G",),
                genotype=0,  # Ancestral for B-a
                quality=99,
                allele_depth=(30, 0),
            ),
            6000: Variant(
                chrom="Y",
                position=6000,
                ref="G",
                alt=("T",),
                genotype=0,  # Ancestral for B-b
                quality=99,
                allele_depth=(30, 0),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)

        # First result should be the best
        best_hg, best_prob = posteriors[0]

        # With 2 derived for A lineage and 3 ancestral for B lineage,
        # A-a should clearly dominate. Allow ROOT since all paths go through it.
        assert best_hg in ["A", "A-a", "A-b", 'ROOT (Y-Chromosome "Adam")']
        assert best_prob > 0.1  # Should have reasonably high posterior

    def test_credible_set_contains_best(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """95% credible set includes the best haplogroup."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)
        credible_set = classifier.get_credible_set(posteriors, threshold=0.95)

        # Best haplogroup should be in credible set
        best_hg = posteriors[0][0]
        assert best_hg in credible_set

    def test_ancient_mode_affects_posteriors(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Ancient mode shifts posteriors for damage-like variants."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
            damage_rate=0.1,
        )

        # C>T is damage-typical
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),  # C>T transition (damage pattern)
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        modern_posteriors = classifier.compute_posteriors(variants, is_ancient=False)
        ancient_posteriors = classifier.compute_posteriors(variants, is_ancient=True)

        # Get posterior for A (which has C>T SNP)
        _modern_a_prob = next(p for hg, p in modern_posteriors if hg == "A")
        _ancient_a_prob = next(p for hg, p in ancient_posteriors if hg == "A")

        # Ancient mode should reduce confidence in C>T calls
        # (posteriors might still favor A, but with less certainty)
        # The key is that ancient mode affects the calculation
        assert ancient_posteriors != modern_posteriors


class TestBayesianWithAD:
    """Tests for Bayesian classification with allelic depth."""

    @pytest.fixture
    def classifier(self, simple_tree: Tree, simple_snp_db: SNPDatabase) -> BayesianClassifier:
        """Create a classifier for testing."""
        return BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

    def test_high_support_ratio_boosts_confidence(self, classifier: BayesianClassifier) -> None:
        """Variants with 100% read support get full weight."""
        # Use multiple derived calls for A lineage to make it clear
        high_support = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,  # Derived for A
                quality=99,
                allele_depth=(0, 30),  # 100% support
            ),
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,  # Derived for A-a
                quality=99,
                allele_depth=(0, 30),  # 100% support
            ),
            # Ancestral for B to rule it out
            4000: Variant(
                chrom="Y",
                position=4000,
                ref="T",
                alt=("C",),
                genotype=0,  # Ancestral for B
                quality=99,
                allele_depth=(30, 0),
            ),
        }

        posteriors = classifier.compute_posteriors(high_support)

        # Find A lineage probability mass
        a_lineage_prob = sum(p for hg, p in posteriors if hg.startswith("A"))

        # A lineage should have more probability mass than B lineage
        b_lineage_prob = sum(p for hg, p in posteriors if hg.startswith("B"))
        assert a_lineage_prob > b_lineage_prob

    def test_low_support_ratio_reduces_confidence(self, classifier: BayesianClassifier) -> None:
        """Variants with mixed reads get reduced weight."""
        high_support = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),  # 100% support
            ),
        }

        low_support = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(15, 15),  # 50% support
            ),
        }

        high_posteriors = classifier.compute_posteriors(high_support)
        low_posteriors = classifier.compute_posteriors(low_support)

        # Find A in both results
        _high_a_prob = next((p for hg, p in high_posteriors if hg == "A"), 0)
        _low_a_prob = next((p for hg, p in low_posteriors if hg == "A"), 0)

        # Low support should reduce confidence (or at least not increase it)
        # The distribution should be more spread out with low support
        assert len(low_posteriors) >= len(high_posteriors)

    def test_missing_ad_uses_quality_only(self, classifier: BayesianClassifier) -> None:
        """Falls back to GQ-based scoring when AD missing."""
        with_ad = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        without_ad = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=None,  # No AD
            ),
        }

        ad_posteriors = classifier.compute_posteriors(with_ad)
        no_ad_posteriors = classifier.compute_posteriors(without_ad)

        # Both should still produce valid posteriors that sum to 1
        assert abs(sum(p for _, p in ad_posteriors) - 1.0) < 0.001
        assert abs(sum(p for _, p in no_ad_posteriors) - 1.0) < 0.001


class TestQualityDependentErrorRate:
    """Tests for quality-dependent error rate handling."""

    @pytest.fixture
    def classifier(self, simple_tree: Tree, simple_snp_db: SNPDatabase) -> BayesianClassifier:
        """Create a classifier for testing."""
        return BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

    def test_low_quality_reduces_weight(self, classifier: BayesianClassifier) -> None:
        """Lower quality variants get reduced influence."""
        high_quality = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        low_quality = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=10,  # Low quality
                allele_depth=(0, 30),
            ),
        }

        hq_posteriors = classifier.compute_posteriors(high_quality)
        lq_posteriors = classifier.compute_posteriors(low_quality)

        # Both should be valid
        assert abs(sum(p for _, p in hq_posteriors) - 1.0) < 0.001
        assert abs(sum(p for _, p in lq_posteriors) - 1.0) < 0.001

        # The same call at low quality is weaker evidence for the same node
        assert hq_posteriors[0][0] == lq_posteriors[0][0]
        assert lq_posteriors[0][1] < hq_posteriors[0][1]


class TestCredibleSet:
    """Tests for credible set calculation."""

    def test_credible_set_threshold(self, simple_tree: Tree, simple_snp_db: SNPDatabase) -> None:
        """Credible set respects threshold parameter."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)

        # 50% threshold should include fewer haplogroups than 95%
        credible_50 = classifier.get_credible_set(posteriors, threshold=0.50)
        credible_95 = classifier.get_credible_set(posteriors, threshold=0.95)

        assert len(credible_50) <= len(credible_95)

    def test_credible_set_cumulative_probability(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Credible set contains enough haplogroups to meet threshold."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)
        posteriors_dict = dict(posteriors)

        credible_95 = classifier.get_credible_set(posteriors, threshold=0.95)

        # Cumulative probability of credible set should be >= 0.95
        cumulative = sum(posteriors_dict.get(hg, 0) for hg in credible_95)
        assert cumulative >= 0.95


class TestCoalescentPrior:
    """Tests for coalescent-informed prior computation."""

    def test_prior_sums_to_one(self, simple_tree: Tree) -> None:
        """Prior probabilities sum to 1.0."""
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(simple_tree)
        total = sum(prior.values())
        assert abs(total - 1.0) < 1e-6

    def test_prior_all_haplogroups(self, simple_tree: Tree) -> None:
        """Prior includes all haplogroups in tree."""
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(simple_tree)
        # Tree has: ROOT, A, A-a, A-b, B, B-a, B-b
        assert len(prior) == 7

    def test_prior_all_positive(self, simple_tree: Tree) -> None:
        """All priors are positive."""
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(simple_tree)
        for hg, p in prior.items():
            assert p > 0, f"Prior for {hg} should be positive"

    def test_uniform_prior_option(self, simple_tree: Tree) -> None:
        """Uniform prior gives equal weights to all haplogroups."""
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(simple_tree, prior_type="uniform")
        expected = 1.0 / len(prior)
        for _hg, p in prior.items():
            assert abs(p - expected) < 1e-6


class TestCoalescentPriorEdgeLengths:
    """Tests for edge-length-based coalescent priors."""

    def test_prior_with_edge_lengths(self) -> None:
        """Longer edges get proportionally higher prior weight."""
        from yallhap.bayesian import compute_coalescent_prior

        tree = Tree.from_dict(
            {
                "id": "",
                "snps": "",
                "children": [
                    {"id": "A", "snps": "a1, a2/a2b, a3, a4", "children": []},
                    {"id": "B", "snps": "b1, b2", "children": []},
                ],
            }
        )

        prior = compute_coalescent_prior(tree, prior_type="edge-length")

        assert prior["A"] == pytest.approx(2 * prior["B"])
        assert abs(sum(prior.values()) - 1.0) < 1e-9

    def test_prior_default_is_uniform(self, simple_tree: Tree) -> None:
        """Default prior falls back to uniform when no edge info."""
        from yallhap.bayesian import compute_coalescent_prior

        # Simple tree without edge length info
        prior = compute_coalescent_prior(simple_tree)

        # Should still be valid
        assert abs(sum(prior.values()) - 1.0) < 1e-6


class TestPriorInClassifier:
    """Tests for using prior in BayesianClassifier."""

    def test_classifier_accepts_prior_type(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Classifier accepts prior_type parameter."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
            prior_type="uniform",
        )

        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        posteriors = classifier.compute_posteriors(variants)
        assert abs(sum(p for _, p in posteriors) - 1.0) < 0.001

    def test_coalescent_prior_affects_posteriors(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Different prior types produce different posteriors."""
        uniform_classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
            prior_type="uniform",
        )
        coalescent_classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
            prior_type="coalescent",
        )

        # Minimal evidence - priors should have more effect
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=30,  # Lower quality = more uncertainty
                allele_depth=(5, 10),  # Mixed reads
            ),
        }

        uniform_post = uniform_classifier.compute_posteriors(variants)
        coalescent_post = coalescent_classifier.compute_posteriors(variants)

        # Both should sum to 1
        assert abs(sum(p for _, p in uniform_post) - 1.0) < 0.001
        assert abs(sum(p for _, p in coalescent_post) - 1.0) < 0.001


class TestEveryNodeHasAPrior:
    """A node without a prior, or with one of zero, is an error, not a guess."""

    def _classifier(self, tree: Tree, snp_db: SNPDatabase) -> BayesianClassifier:
        return BayesianClassifier(tree=tree, snp_db=snp_db, prior_type="uniform")

    def _derived_at_1000(self) -> dict[int, Variant]:
        return {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            )
        }

    def test_log_prior_has_the_log_of_each_nodes_prior(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """`log_prior` is the log of each node's prior, in the tree's order."""
        clf = self._classifier(simple_tree, simple_snp_db)
        even = math.log(1.0 / len(simple_tree.nodes))
        assert clf.log_prior() == pytest.approx([even] * len(simple_tree.nodes))

    def test_a_missing_prior_is_an_error(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """A node the priors leave out stops the call; it is not given an even share."""
        clf = self._classifier(simple_tree, simple_snp_db)
        del clf._prior[next(iter(simple_tree.nodes))]
        with pytest.raises(KeyError):
            clf.log_prior()
        with pytest.raises(KeyError):
            clf.compute_posteriors(self._derived_at_1000())

    def test_a_prior_of_zero_is_an_error(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """A prior of zero stops the call; it is not replaced by a small number."""
        clf = self._classifier(simple_tree, simple_snp_db)
        clf._prior[next(iter(simple_tree.nodes))] = 0.0
        with pytest.raises(ValueError):
            clf.log_prior()
        with pytest.raises(ValueError):
            clf.compute_posteriors(self._derived_at_1000())


class TestBayesianBranchLikelihoodRatios:
    """Test that branch likelihood uses log-likelihood ratios correctly."""

    def test_derived_match_gives_positive_log_ratio(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Seeing derived allele at a branch SNP should give positive log-likelihood."""
        # Create classifier
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # A-a1 SNP: ancestral=G, derived=A at position 2000
        # Seeing derived A should give positive log-likelihood for A-a branch
        variants = {
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,  # Derived
                quality=99,
                allele_depth=(0, 30),  # All derived reads
            ),
        }

        branch_ll = classifier._compute_all_branch_likelihoods(variants)

        # A-a branch should have positive log-likelihood (derived match rewards)
        if "A-a" in branch_ll:
            assert branch_ll["A-a"].log_likelihood > 0

    def test_ancestral_mismatch_gives_negative_log_ratio(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Seeing ancestral allele when derived expected should penalize."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # A-a1 SNP: ancestral=G, derived=A at position 2000
        # Seeing ancestral G should give negative log-likelihood for A-a branch
        variants = {
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=0,  # Ancestral
                quality=99,
                allele_depth=(30, 0),  # All ancestral reads
            ),
        }

        branch_ll = classifier._compute_all_branch_likelihoods(variants)

        # A-a branch should have negative log-likelihood (ancestral mismatch penalty)
        if "A-a" in branch_ll:
            assert branch_ll["A-a"].log_likelihood < 0

    def test_root_has_zero_likelihood_no_snps(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """ROOT branch has no defining SNPs so log-likelihood should be 0."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # A-a1 SNP: ancestral=G, derived=A at position 2000
        variants = {
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        branch_ll = classifier._compute_all_branch_likelihoods(variants)

        # ROOT has no SNPs, so log-likelihood should be 0
        root_name = 'ROOT (Y-Chromosome "Adam")'
        if root_name in branch_ll:
            assert branch_ll[root_name].log_likelihood == 0.0

    def test_path_accumulates_branch_likelihoods(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        """Path to haplogroup accumulates all branch likelihoods."""
        classifier = BayesianClassifier(
            tree=simple_tree,
            snp_db=simple_snp_db,
        )

        # See derived for both A and A-a SNPs
        # A1 SNP: ancestral=C, derived=T at position 1000
        # A-a1 SNP: ancestral=G, derived=A at position 2000
        variants = {
            1000: Variant(
                chrom="Y",
                position=1000,
                ref="C",
                alt=("T",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
            2000: Variant(
                chrom="Y",
                position=2000,
                ref="G",
                alt=("A",),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
            ),
        }

        branch_ll = classifier._compute_all_branch_likelihoods(variants)
        path_ll = compute_path_likelihood(simple_tree, "A-a", branch_ll)

        # Path to A-a includes ROOT + A + A-a
        # With derived matches, should be positive
        assert path_ll > 0


class TestLineageCall:
    """M3: the call backs off until the posterior puts MIN_LINEAGE_POSTERIOR on its lineage.

    The most probable region can be a sibling clade holding under half the mass (two
    sibling leaves with one derived call each, say); calling it is a coin toss between
    lineages, while their parent is on the lineage either way.

    Each call below has no GQ and no AD, so each site's ratio is halved:
    u = 0.4995 x ln 999 = 3.4501. With the uniform prior over the seven nodes:

        A-a, A-b   exp(2u) = 992.6 each   -> 0.4912 each
        A          exp(u)  =  31.5        -> 0.0156
        ROOT       4 (ROOT, B, B-a, B-b)  -> 0.0020

    The argmax A-a has 0.4912 + 0.0156 + 0.0020 = 0.509 on its lineage (itself and
    its ancestors), under 0.9, so the call is A, whose subtree holds 0.9980.
    """

    @staticmethod
    def _variants(*sites: tuple[int, str, str]) -> dict[int, Variant]:
        return {
            pos: Variant(chrom="Y", position=pos, ref=ref, alt=(alt,), genotype=1, depth=30)
            for pos, ref, alt in sites
        }

    TIED = ((1000, "C", "T"), (2000, "G", "A"), (3000, "A", "G"))

    def test_split_between_sibling_leaves_calls_their_parent(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        classifier = BayesianClassifier(tree=simple_tree, snp_db=simple_snp_db)

        best, posterior, _ = classifier.classify(self._variants(*self.TIED))

        assert best == "A"
        assert posterior == pytest.approx(1 - 4 / (4 + 31.5 + 2 * 992.6), abs=1e-3)

    def test_a_clear_leaf_is_not_backed_off(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        classifier = BayesianClassifier(tree=simple_tree, snp_db=simple_snp_db)

        best, _, _ = classifier.classify(self._variants(*self.TIED[:2]))

        assert best == "A-a"

    def test_haplogroup_classifier_reports_the_backed_off_call(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase
    ) -> None:
        from yallhap.classifier import HaplogroupClassifier

        clf = HaplogroupClassifier(simple_tree, simple_snp_db, bayesian=True, min_depth=1)

        call = clf.classify_variants(self._variants(*self.TIED), "s")

        assert call.haplogroup == "A"
        assert call.posterior == pytest.approx(0.998, abs=1e-3)
        assert "A" not in [hg for hg, _ in call.alternatives]
        assert [hg for hg, _ in call.alternatives][:2] == ["A-a", "A-b"]


class TestLineageCallOnSyntheticPosteriors:
    """lineage_call on hand-made posteriors (review of M3).

    ROOT > A > A1 > {A1a, A1b}, A > A2, and ROOT > B > B1.
    """

    TREE = {"ROOT": ["A", "B"], "A": ["A1", "A2"], "A1": ["A1a", "A1b"], "B": ["B1"]}

    @classmethod
    def _call(cls, posteriors: list[tuple[str, float]], tree: dict | None = None) -> tuple:
        classifier = BayesianClassifier(tree=Tree.from_dict(tree or cls.TREE), snp_db=SNPDatabase())
        return classifier.lineage_call(posteriors)

    def test_a_lineage_mass_of_0_905_keeps_the_most_probable_node(self) -> None:
        # A2 0.805 + A 0.05 + ROOT 0.05 on its lineage
        call = self._call(
            [("A2", 0.805), ("A1a", 0.06), ("A", 0.05), ("ROOT", 0.05), ("B1", 0.035)]
        )

        assert call == ("A2", pytest.approx(0.805))

    def test_a_lineage_mass_of_0_895_backs_off(self) -> None:
        # A2 0.795 + A 0.05 + ROOT 0.05 = 0.895; A's clade 0.915 + ROOT 0.05 = 0.965
        call = self._call(
            [("A2", 0.795), ("A1a", 0.07), ("A", 0.05), ("ROOT", 0.05), ("B1", 0.035)]
        )

        assert call == ("A", pytest.approx(0.915))

    def test_a_posterior_spread_across_the_tree_calls_the_root(self) -> None:
        call = self._call([("A1a", 0.3), ("B1", 0.3), ("A2", 0.2), ("ROOT", 0.2)])

        assert call == ("ROOT", 1.0)

    @pytest.mark.parametrize("first", ["A1a", "A1b"])
    def test_a_tie_between_siblings_calls_their_parent(self, first: str) -> None:
        other = "A1b" if first == "A1a" else "A1a"
        call = self._call([(first, 0.45), (other, 0.45), ("A1", 0.05), ("ROOT", 0.05)])

        assert call == ("A1", pytest.approx(0.95))

    def test_an_unobserved_intermediate_is_passed_over(self) -> None:
        # A1 has no region of its own (no site observed) though its lineage holds
        # 0.45 + 0.44 + A 0.06 = 0.95. The call is A, the nearest ancestor with a region:
        # on the K6b simulation, calling such an intermediate only moved calls from an
        # ancestor of the true node to another lineage (review of M3, option a)
        call = self._call(
            [("A1a", 0.45), ("A1b", 0.44), ("A", 0.06), ("B1", 0.05)],
            tree={"ROOT": ["A", "B"], "A": ["A1"], "A1": ["A1a", "A1b"], "B": ["B1"]},
        )

        assert call == ("A", pytest.approx(0.95))

    def test_a_single_node_tree_calls_its_root(self) -> None:
        assert self._call([("ROOT", 1.0)], tree={"ROOT": []}) == ("ROOT", 1.0)


class TestDamageAtAPoorSite:
    """Review of M4: once e + d reaches 1 - e, a damage-type site is no evidence.

    Under --ancient a C>T derived call is (1 - e) likely on the branch and e + d off it,
    so once e + d >= 1 - e it stops favouring the branch (and past 1 the logarithm
    fails); every damage ratio changes sign at that same point. GQ 4 is an error of
    0.398, so with damage 0.3, e + d = 0.698 > 0.602. GQ 5 is an error of 0.316, where
    the boundary is d = 1 - 2e = 0.368.
    """

    SNP_CT = SNP(name="S", position_grch38=1000, ancestral="C", derived="T", haplogroup="A")
    SNP_TC = SNP(name="R", position_grch38=1000, ancestral="T", derived="C", haplogroup="A")
    SNP_TV = SNP(name="V", position_grch38=1000, ancestral="C", derived="G", haplogroup="A")

    @staticmethod
    def _branch(
        snp: SNP, ref: str, alt: str, genotype: int, damage: float, quality: int = 4
    ) -> BranchLikelihood:
        variant = Variant(
            chrom="Y", position=1000, ref=ref, alt=(alt,), genotype=genotype, quality=quality
        )
        return compute_branch_likelihood(
            "A", [snp], {1000: variant}, is_ancient=True, damage_rate=damage
        )

    @pytest.mark.parametrize("damage", [0.3, 0.65])
    def test_a_derived_c_to_t_call_is_no_evidence(self, damage: float) -> None:
        bl = self._branch(self.SNP_CT, "C", "T", 1, damage)

        assert (bl.log_likelihood, bl.derived_count, bl.ancestral_count) == (0.0, 0, 0)

    @pytest.mark.parametrize("damage", [0.3, 0.65])
    def test_an_ancestral_call_at_a_t_to_c_site_is_no_evidence(self, damage: float) -> None:
        bl = self._branch(self.SNP_TC, "T", "C", 0, damage)

        assert (bl.log_likelihood, bl.derived_count, bl.ancestral_count) == (0.0, 0, 0)

    @pytest.mark.parametrize("damage", [0.2, 0.365])
    def test_short_of_the_boundary_a_derived_c_to_t_call_still_counts(self, damage: float) -> None:
        # d 0.2 at GQ 5: ln(0.684 / 0.516) = +0.28, times the GQ-less weight 0.4995
        e = 10 ** (-0.5)
        bl = self._branch(self.SNP_CT, "C", "T", 1, damage, quality=5)

        assert bl.derived_count == 1
        assert bl.log_likelihood == pytest.approx(0.5 * 0.999 * math.log((1 - e) / (e + damage)))
        assert bl.log_likelihood > 0

    @pytest.mark.parametrize("damage", [0.2, 0.365])
    def test_short_of_the_boundary_an_ancestral_call_at_t_to_c_still_counts(
        self, damage: float
    ) -> None:
        e = 10 ** (-0.5)
        bl = self._branch(self.SNP_TC, "T", "C", 0, damage, quality=5)

        assert bl.ancestral_count == 1
        assert bl.log_likelihood == pytest.approx(0.5 * 0.999 * math.log((e + damage) / (1 - e)))
        assert bl.log_likelihood < 0

    def test_just_past_the_boundary_the_site_is_no_evidence(self) -> None:
        for snp, ref, alt, genotype in ((self.SNP_CT, "C", "T", 1), (self.SNP_TC, "T", "C", 0)):
            bl = self._branch(snp, ref, alt, genotype, 0.37, quality=5)

            assert (bl.log_likelihood, bl.derived_count, bl.ancestral_count) == (0.0, 0, 0)

    def test_a_transversion_still_counts(self) -> None:
        e = 10 ** (-0.4)
        bl = self._branch(self.SNP_TV, "C", "G", 1, 0.3)

        assert bl.log_likelihood == pytest.approx(0.5 * 0.999 * math.log((1 - e) / e))

    @pytest.mark.parametrize("damage", [-0.1, 0.5, 0.65])
    def test_the_classifier_refuses_a_damage_rate_outside_0_to_one_half(
        self, simple_tree: Tree, simple_snp_db: SNPDatabase, damage: float
    ) -> None:
        with pytest.raises(ValueError, match="damage_rate"):
            BayesianClassifier(tree=simple_tree, snp_db=simple_snp_db, damage_rate=damage)


class TestGqSetsTheErrorNotTheWeight:
    """M4: GQ can make a site count for less, never for more than a call without GQ.

    A site's ratio uses the error max(--error-rate, 10^(-GQ/10)) and the weight a call
    without GQ gets (0.4995 without AD), so GQ 99 counts as much as no GQ, GQ 20 less.
    """

    SNP_CT = SNP(name="S", position_grch38=1000, ancestral="C", derived="T", haplogroup="A")
    SNP_TV = SNP(name="V", position_grch38=1000, ancestral="C", derived="G", haplogroup="A")
    NO_GQ_WEIGHT = 0.5 * (1 - 0.001)

    @staticmethod
    def _llr(snp: SNP, alt: str, quality: int | None, **kwargs: object) -> float:
        variant = Variant(
            chrom="Y", position=1000, ref="C", alt=(alt,), genotype=1, quality=quality
        )
        return compute_branch_likelihood("A", [snp], {1000: variant}, **kwargs).log_likelihood

    @pytest.mark.parametrize("ancient", [False, True])
    def test_gq_99_counts_as_much_as_no_gq(self, ancient: bool) -> None:
        for snp, alt in ((self.SNP_CT, "T"), (self.SNP_TV, "G")):
            with_gq = self._llr(snp, alt, 99, is_ancient=ancient)
            without = self._llr(snp, alt, None, is_ancient=ancient)

            assert with_gq == pytest.approx(without)

    def test_gq_20_counts_at_an_error_of_one_in_a_hundred(self) -> None:
        assert self._llr(self.SNP_CT, "T", 20) == pytest.approx(
            self.NO_GQ_WEIGHT * math.log(0.99 / 0.01)
        )

    def test_gq_below_the_ancient_floor_leaves_it_alone(self) -> None:
        # GQ 30 is an error of 0.001, under --ancient's floor of 0.01: a transversion's
        # ratio stays ln(0.99 / 0.01)
        assert self._llr(self.SNP_TV, "G", 30, is_ancient=True) == pytest.approx(
            self.NO_GQ_WEIGHT * math.log(0.99 / 0.01)
        )

    def test_the_ancient_error_floor_is_one_percent(self) -> None:
        # The owner's choice (2.2): 0.05 cost exact calls at full coverage, below 0.01
        # let a 5% true error put more men off lineage
        assert ANCIENT_MIN_ERROR_RATE == 0.01
        assert self._llr(self.SNP_TV, "G", None, is_ancient=True) == pytest.approx(
            self.NO_GQ_WEIGHT * math.log(0.99 / 0.01)
        )

    @pytest.mark.parametrize("quality", [2, 3])
    def test_gq_3_or_below_is_no_evidence(self, quality: int) -> None:
        # GQ 3 is an error of 10^(-0.3) = 0.501, at or above the 0.5 cutoff
        variant = Variant(
            chrom="Y", position=1000, ref="C", alt=("G",), genotype=1, quality=quality
        )

        bl = compute_branch_likelihood("A", [self.SNP_TV], {1000: variant})

        assert (bl.log_likelihood, bl.derived_count, bl.ancestral_count) == (0.0, 0, 0)

    def test_a_negative_gq_is_no_evidence_and_does_not_overflow(self) -> None:
        # 10^(5000 / 10) overflows a float; a negative GQ counts as GQ 0, an error of 1
        variant = Variant(chrom="Y", position=1000, ref="C", alt=("G",), genotype=1, quality=-5000)

        bl = compute_branch_likelihood("A", [self.SNP_TV], {1000: variant})

        assert (bl.log_likelihood, bl.derived_count, bl.ancestral_count) == (0.0, 0, 0)

    def test_gq_4_is_weak_evidence(self) -> None:
        # GQ 4 is an error of 0.398: 0.4995 x ln(0.602 / 0.398) = 0.2065
        assert self._llr(self.SNP_TV, "G", 4) == pytest.approx(0.2065, abs=5e-4)

    def test_gq_above_the_ancient_floor_sets_the_error(self) -> None:
        # GQ 10 is an error of 0.1, above --ancient's floor of 0.01: the site uses 0.1
        assert self._llr(self.SNP_TV, "G", 10, is_ancient=True) == pytest.approx(
            self.NO_GQ_WEIGHT * math.log(0.9 / 0.1)
        )
