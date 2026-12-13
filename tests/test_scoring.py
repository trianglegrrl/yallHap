"""
Tests for variant scoring with allelic depth support.

TDD tests for:
- AD-aware variant scoring
- Quality-dependent error modeling
- Damage probability adjustments for ancient DNA
"""

from __future__ import annotations

import math

import pytest

from yallhap.scoring import (
    VariantScore,
    compute_damage_probability,
    compute_variant_weight,
    score_variant_with_ad,
)
from yallhap.snps import SNP
from yallhap.vcf import Variant


class TestVariantScore:
    """Tests for VariantScore dataclass."""

    def test_variant_score_creation(self) -> None:
        """VariantScore can be created with all fields."""
        score = VariantScore(
            log_likelihood=-0.5,
            weight=0.95,
            is_derived=True,
            support_ratio=0.9,
            quality_factor=0.99,
            damage_probability=0.0,
        )

        assert score.log_likelihood == -0.5
        assert score.weight == 0.95
        assert score.is_derived is True
        assert score.support_ratio == 0.9

    def test_variant_score_defaults(self) -> None:
        """VariantScore has sensible defaults."""
        score = VariantScore(
            log_likelihood=0.0,
            weight=1.0,
            is_derived=False,
        )

        assert score.support_ratio is None
        assert score.quality_factor == 1.0
        assert score.damage_probability == 0.0


class TestScoreVariantWithAD:
    """Tests for score_variant_with_ad function."""

    @pytest.fixture
    def sample_snp(self) -> SNP:
        """A sample SNP for testing."""
        return SNP(
            name="M269",
            position_grch38=22749853,
            ancestral="C",
            derived="T",
            haplogroup="R1b",
        )

    def test_derived_high_support(self, sample_snp: SNP) -> None:
        """Derived call with high support gets high weight."""
        variant = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,  # Derived (alt) called
            quality=99,
            allele_depth=(0, 30),  # 100% support
        )

        score = score_variant_with_ad(variant, sample_snp)

        assert score.is_derived is True
        assert score.weight > 0.9
        assert score.support_ratio == 1.0

    def test_ancestral_high_support(self, sample_snp: SNP) -> None:
        """Ancestral call with high support gets high weight."""
        variant = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=0,  # Ancestral (ref) called
            quality=99,
            allele_depth=(30, 0),  # 100% support
        )

        score = score_variant_with_ad(variant, sample_snp)

        assert score.is_derived is False
        assert score.weight > 0.9
        assert score.support_ratio == 1.0

    def test_low_support_reduces_weight(self, sample_snp: SNP) -> None:
        """Low read support reduces variant weight."""
        # High support variant
        high_support = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(0, 30),
        )

        # Low support variant (50/50 reads)
        low_support = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(15, 15),
        )

        high_score = score_variant_with_ad(high_support, sample_snp)
        low_score = score_variant_with_ad(low_support, sample_snp)

        assert high_score.weight > low_score.weight

    def test_missing_ad_uses_quality(self, sample_snp: SNP) -> None:
        """Missing AD falls back to quality-based scoring."""
        variant = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=None,
        )

        score = score_variant_with_ad(variant, sample_snp)

        assert score.is_derived is True
        assert score.support_ratio is None
        assert score.weight > 0  # Still has some weight from quality

    def test_low_quality_reduces_weight(self, sample_snp: SNP) -> None:
        """Low genotype quality reduces weight."""
        high_quality = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(0, 30),
        )

        low_quality = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=10,
            allele_depth=(0, 30),
        )

        high_score = score_variant_with_ad(high_quality, sample_snp)
        low_score = score_variant_with_ad(low_quality, sample_snp)

        assert high_score.weight > low_score.weight
        assert low_score.quality_factor < high_score.quality_factor


class TestComputeVariantWeight:
    """Tests for compute_variant_weight function."""

    def test_perfect_quality_and_support(self) -> None:
        """Perfect quality and support gives weight near 1.0."""
        weight = compute_variant_weight(
            quality=99,
            support_ratio=1.0,
            error_rate=0.001,
        )

        assert weight > 0.95

    def test_no_support_data(self) -> None:
        """Missing support data uses quality only."""
        weight = compute_variant_weight(
            quality=99,
            support_ratio=None,
            error_rate=0.001,
        )

        assert 0.5 < weight < 1.0

    def test_low_support_ratio(self) -> None:
        """Low support ratio significantly reduces weight."""
        weight = compute_variant_weight(
            quality=99,
            support_ratio=0.5,  # 50% support
            error_rate=0.001,
        )

        # 50% support should give reduced weight compared to 100%
        assert weight < 0.75

    def test_missing_quality(self) -> None:
        """Missing quality uses support ratio only."""
        weight = compute_variant_weight(
            quality=None,
            support_ratio=0.9,
            error_rate=0.001,
        )

        assert 0.5 < weight < 1.0

    def test_error_rate_effect(self) -> None:
        """Higher error rate reduces weight."""
        low_error = compute_variant_weight(
            quality=99,
            support_ratio=0.95,
            error_rate=0.001,
        )

        high_error = compute_variant_weight(
            quality=99,
            support_ratio=0.95,
            error_rate=0.05,
        )

        assert low_error > high_error


class TestDamageProbability:
    """Tests for ancient DNA damage probability."""

    def test_ct_transition_high_damage(self) -> None:
        """C>T transition has high damage probability."""
        prob = compute_damage_probability(
            ref="C",
            alt="T",
            damage_rate=0.1,
        )

        assert prob > 0.05

    def test_ga_transition_high_damage(self) -> None:
        """G>A transition has high damage probability."""
        prob = compute_damage_probability(
            ref="G",
            alt="A",
            damage_rate=0.1,
        )

        assert prob > 0.05

    def test_transversion_no_damage(self) -> None:
        """Transversions have no damage probability."""
        prob = compute_damage_probability(
            ref="C",
            alt="A",
            damage_rate=0.1,
        )

        assert prob == 0.0

    def test_tc_transition_lower_damage(self) -> None:
        """T>C transition (not typical damage) has lower probability."""
        ct_prob = compute_damage_probability(ref="C", alt="T", damage_rate=0.1)
        tc_prob = compute_damage_probability(ref="T", alt="C", damage_rate=0.1)

        # C>T is typical damage, T>C is reverse complement damage (less common)
        assert ct_prob >= tc_prob

    def test_damage_rate_scaling(self) -> None:
        """Damage probability scales with damage rate."""
        low_rate = compute_damage_probability(ref="C", alt="T", damage_rate=0.05)
        high_rate = compute_damage_probability(ref="C", alt="T", damage_rate=0.2)

        assert high_rate > low_rate


class TestScoreWithDamageAdjustment:
    """Tests for scoring with ancient DNA damage adjustments."""

    @pytest.fixture
    def damage_snp(self) -> SNP:
        """SNP with C>T mutation (typical damage pattern)."""
        return SNP(
            name="L2",
            position_grch38=2850442,
            ancestral="C",
            derived="T",  # C>T is typical damage
            haplogroup="A",
        )

    @pytest.fixture
    def non_damage_snp(self) -> SNP:
        """SNP with C>A mutation (transversion, not damage)."""
        return SNP(
            name="M168",
            position_grch38=12866459,
            ancestral="C",
            derived="A",  # Transversion
            haplogroup="CT",
        )

    def test_damage_transition_penalized_in_ancient_mode(self, damage_snp: SNP) -> None:
        """C>T derived call is penalized in ancient mode."""
        variant = Variant(
            chrom="Y",
            position=2850442,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(0, 30),
        )

        # D10: is_ancient and damage_rate are deprecated
        with pytest.deprecated_call():
            modern_score = score_variant_with_ad(
                variant, damage_snp, is_ancient=False, damage_rate=0.0
            )
        with pytest.deprecated_call():
            ancient_score = score_variant_with_ad(
                variant, damage_snp, is_ancient=True, damage_rate=0.1
            )

        # Ancient mode should reduce confidence in C>T calls
        assert modern_score.weight > ancient_score.weight
        assert ancient_score.damage_probability > 0

    def test_transversion_not_penalized(self, non_damage_snp: SNP) -> None:
        """Transversion calls are not penalized in ancient mode."""
        variant = Variant(
            chrom="Y",
            position=12866459,
            ref="C",
            alt=("A",),
            genotype=1,
            quality=99,
            allele_depth=(0, 30),
        )

        with pytest.deprecated_call():  # D10: any value passed warns
            modern_score = score_variant_with_ad(variant, non_damage_snp, is_ancient=False)
        with pytest.deprecated_call():  # D10
            ancient_score = score_variant_with_ad(
                variant, non_damage_snp, is_ancient=True, damage_rate=0.1
            )

        # Weights should be equal (no damage penalty for transversions)
        assert abs(modern_score.weight - ancient_score.weight) < 0.01
        assert ancient_score.damage_probability == 0.0


class TestMinSupportThreshold:
    """Tests for minimum support threshold handling."""

    @pytest.fixture
    def snp(self) -> SNP:
        """A sample SNP."""
        return SNP(
            name="M269",
            position_grch38=22749853,
            ancestral="C",
            derived="T",
            haplogroup="R1b",
        )

    def test_below_min_support_very_low_weight(self, snp: SNP) -> None:
        """Support below min_support threshold gets very low weight."""
        variant = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(25, 5),  # Only ~17% support for called allele
        )

        score = score_variant_with_ad(variant, snp, min_support=0.7)

        assert score.weight < 0.3
        assert score.support_ratio is not None
        assert score.support_ratio < 0.7

    def test_above_min_support_normal_weight(self, snp: SNP) -> None:
        """Support above min_support gets normal weight."""
        variant = Variant(
            chrom="Y",
            position=22749853,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=99,
            allele_depth=(5, 25),  # ~83% support
        )

        score = score_variant_with_ad(variant, snp, min_support=0.7)

        assert score.weight > 0.7
        assert score.support_ratio is not None
        assert score.support_ratio > 0.7


class TestGqAbsentWeights:
    """G9: the weights the docs describe for a site's log-likelihood ratio."""

    ERROR = 0.001

    def test_no_gq_and_no_ad_halves_the_ratio(self) -> None:
        weight = compute_variant_weight(None, None, self.ERROR)

        assert weight == pytest.approx(0.5 * (1 - self.ERROR))

    def test_no_gq_with_full_ad_support_scales_it_by_about_0_7(self) -> None:
        weight = compute_variant_weight(None, 1.0, self.ERROR)

        assert weight == pytest.approx((0.5 * 1.0 * (1 - self.ERROR)) ** 0.5)
        assert 0.70 < weight < 0.71

    def test_gq_99_leaves_the_ratio_nearly_whole(self) -> None:
        assert compute_variant_weight(99, None, self.ERROR) == pytest.approx(0.999, abs=1e-3)


class TestScoreVariantWithAdFields:
    """K12: each field score_variant_with_ad returns, at the values the code sets."""

    SNP_CT = SNP(name="CT1", position_grch38=100, ancestral="C", derived="T")

    @staticmethod
    def _derived(quality: int | None = None, ad: tuple[int, int] | None = None) -> Variant:
        return Variant(
            chrom="Y",
            position=100,
            ref="C",
            alt=("T",),
            genotype=1,
            quality=quality,
            allele_depth=ad,
        )

    def test_a_call_without_gq_has_a_quality_factor_of_one_half(self) -> None:
        assert score_variant_with_ad(self._derived(), self.SNP_CT).quality_factor == 0.5

    def test_gq_20_gives_a_quality_factor_of_0_99(self) -> None:
        score = score_variant_with_ad(self._derived(quality=20), self.SNP_CT)

        assert score.quality_factor == pytest.approx(0.99, rel=1e-12)

    def test_ancient_damage_probability_defaults_to_a_damage_rate_of_0_1(self) -> None:
        with pytest.deprecated_call():  # D10
            score = score_variant_with_ad(self._derived(), self.SNP_CT, is_ancient=True)

        assert score.damage_probability == compute_damage_probability("C", "T", 0.1)

    def test_ancient_damage_probability_uses_the_damage_rate_given(self) -> None:
        with pytest.deprecated_call():  # D10
            score = score_variant_with_ad(
                self._derived(), self.SNP_CT, damage_rate=0.3, is_ancient=True
            )

        assert score.damage_probability == compute_damage_probability("C", "T", 0.3)
        assert score.damage_probability != compute_damage_probability("C", "T", 0.1)

    def test_the_weight_uses_the_error_rate_given(self) -> None:
        score = score_variant_with_ad(self._derived(), self.SNP_CT, error_rate=0.05)

        assert score.weight == pytest.approx(0.5 * 0.95, rel=1e-12)

    def test_support_below_the_minimum_scales_the_weight_by_its_square(self) -> None:
        # 7 of 20 reads, 0.35: half the 0.7 minimum, so a quarter of the weight
        score = score_variant_with_ad(self._derived(ad=(13, 7)), self.SNP_CT, min_support=0.7)

        base = compute_variant_weight(None, 0.35, 0.001)
        assert score.weight == pytest.approx(base * 0.25, rel=1e-12)

    def test_the_log_likelihood_is_the_log_of_the_weight(self) -> None:
        score = score_variant_with_ad(self._derived(quality=30), self.SNP_CT)

        assert 0 < score.weight < 1
        assert score.log_likelihood == pytest.approx(math.log(score.weight), rel=1e-12)

    def test_a_weight_of_zero_has_a_log_likelihood_of_minus_100(self) -> None:
        # No read supports the derived call: a support factor, and so a weight, of 0
        score = score_variant_with_ad(self._derived(ad=(5, 0)), self.SNP_CT)

        assert score.weight == 0.0
        assert score.log_likelihood == -100.0
