"""compute_branch_likelihood: exact ratios, and every site of a branch is read (K12).

A branch's sites are read in turn; a site that gives no evidence (a synonym of a
site already read, no data, GQ 3 or below, a damage-type site past the damage
rate's limit) must not stop the sites after it from being read.
"""

from __future__ import annotations

import math

import pytest

from yallhap.bayesian import compute_branch_likelihood
from yallhap.snps import SNP
from yallhap.vcf import Variant


def _snp(name: str, pos: int | None, ancestral: str = "C", derived: str = "T") -> SNP:
    return SNP(name=name, position_grch38=pos, ancestral=ancestral, derived=derived)


def _call(pos: int, ref: str, alt: str, genotype: int = 1, quality: int | None = None) -> Variant:
    return Variant(chrom="Y", position=pos, ref=ref, alt=(alt,), genotype=genotype, quality=quality)


class TestExactRatios:
    def test_a_derived_call_without_gq_adds_half_the_log_odds_at_the_error_rate(self) -> None:
        # The weight without GQ or AD is 0.5 x (1 - e); the ratio log((1 - e) / e)
        result = compute_branch_likelihood(
            "B", [_snp("S1", 100)], {100: _call(100, "C", "T")}, error_rate=0.05
        )

        assert result.log_likelihood == pytest.approx(0.5 * 0.95 * math.log(0.95 / 0.05), rel=1e-12)

    def test_ancient_damage_rate_defaults_to_0_1(self) -> None:
        args = ("B", [_snp("S1", 100)], {100: _call(100, "C", "T")})

        default = compute_branch_likelihood(*args, is_ancient=True)

        assert default == compute_branch_likelihood(*args, is_ancient=True, damage_rate=0.1)
        assert default != compute_branch_likelihood(*args, is_ancient=True, damage_rate=0.3)

    def test_an_error_rate_of_one_half_is_no_evidence(self) -> None:
        # A GQ-99 call's site error is the error rate, 0.5: no evidence either way
        result = compute_branch_likelihood(
            "B", [_snp("S1", 100)], {100: _call(100, "C", "T", quality=99)}, error_rate=0.5
        )

        assert (result.derived_count, result.ancestral_count) == (0, 0)

    def test_every_ancestral_call_is_counted(self) -> None:
        snps = [_snp("S1", 100), _snp("S2", 200)]
        calls = {100: _call(100, "C", "T", genotype=0), 200: _call(200, "C", "T", genotype=0)}

        result = compute_branch_likelihood("B", snps, calls)

        assert (result.derived_count, result.ancestral_count) == (0, 2)


class TestSitesAfterANonEvidenceSite:
    """The site at 200 is read whatever the site before it was."""

    LATER = _snp("LATER", 200, ancestral="A", derived="C")

    def _derived_count(self, first: list[SNP], calls: dict[int, Variant], **kwargs) -> int:
        calls = {**calls, 200: _call(200, "A", "C", quality=99)}
        return compute_branch_likelihood("B", [*first, self.LATER], calls, **kwargs).derived_count

    def test_after_a_synonym_of_a_site_already_read(self) -> None:
        first = [_snp("S1", 100), _snp("S1-synonym", 100)]

        assert self._derived_count(first, {100: _call(100, "C", "T")}) == 2

    def test_after_a_site_with_no_position(self) -> None:
        assert self._derived_count([_snp("UNPLACED", None)], {}) == 1

    def test_after_a_site_with_no_data(self) -> None:
        assert self._derived_count([_snp("S1", 100)], {}) == 1

    @pytest.mark.parametrize(
        "genotype, alt", [(None, "T"), (1, "G")], ids=["no-call", "third allele"]
    )
    def test_after_a_site_with_no_usable_call(self, genotype: int | None, alt: str) -> None:
        calls = {100: _call(100, "C", alt, genotype=genotype)}

        assert self._derived_count([_snp("S1", 100)], calls) == 1

    def test_after_a_site_with_gq_3_or_below(self) -> None:
        assert self._derived_count([_snp("S1", 100)], {100: _call(100, "C", "T", quality=2)}) == 1

    def test_after_an_ancient_damage_site_past_the_damage_limit(self) -> None:
        # e + d = 0.01 + 0.99 reaches 1 - e at the C>T site; the A>C site is a transversion
        count = self._derived_count(
            [_snp("S1", 100)], {100: _call(100, "C", "T")}, is_ancient=True, damage_rate=0.99
        )

        assert count == 1
