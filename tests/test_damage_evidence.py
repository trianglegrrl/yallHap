"""
H1b: when heuristic --ancient counts a derived call that deamination could have produced.

Three rules, in order. Where the call carries read counts, it counts when at least
ANCIENT_MIN_UNANIMOUS_READS reads show the derived allele and none the ancestral (D2).
Otherwise it counts when the sample's damage-like rate, measured on branches with no
other derived call, is clearly below ANCIENT_LOW_DAMAGE_RATE (B). Otherwise it is set
aside, as before.
"""

from __future__ import annotations

import random

import pytest
from minitree import (
    as_variants,
    damaged_calls,
    load_snp_db,
    load_tree,
    noisy_calls,
    site_alleles,
    true_calls,
)

from yallhap.classifier import HaplogroupClassifier
from yallhap.damage_evidence import (
    ANCIENT_LOW_DAMAGE_P,
    ANCIENT_LOW_DAMAGE_RATE,
    ANCIENT_MIN_UNANIMOUS_READS,
    damage_rate_is_low,
    read_support,
    reads_vouch,
)
from yallhap.snps import SNP
from yallhap.vcf import Variant

TARGET = "R-L21"


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(
        load_tree(), load_snp_db("grch38"), reference="grch38", min_depth=1, ancient_mode=True
    )


def _snp(anc: str = "C", der: str = "T") -> SNP:
    return SNP(name="S", position_grch38=100, ancestral=anc, derived=der)


def _variant(
    anc: str, der: str, call: int, ad: tuple[int, ...] | None = None, pos: int = 100
) -> Variant:
    return Variant(chrom="Y", position=pos, ref=anc, alt=(der,), genotype=call, allele_depth=ad)


class TestReadSupport:
    def test_counts_derived_and_ancestral_reads(self) -> None:
        assert read_support(_snp(), _variant("C", "T", 1, (1, 4))) == (4, 1)

    def test_ref_may_be_the_derived_allele(self) -> None:
        assert read_support(_snp(), _variant("T", "C", 0, (3, 0))) == (3, 0)

    @pytest.mark.parametrize(
        "variant",
        [
            _variant("C", "T", 1, None),  # no AD
            _variant("C", "T", 1, (2,)),  # a scalar AD can't be split by allele
            _variant("C", "T", 1, (0, 0)),  # AD present but empty
            Variant(chrom="Y", position=100, ref="T", alt=("G",), genotype=0, allele_depth=(5, 0)),
        ],
        ids=["no-ad", "scalar-ad", "zero-ad", "ancestral-not-listed"],
    )
    def test_none_without_usable_counts(self, variant: Variant) -> None:
        assert read_support(_snp(), variant) is None


class TestReadsVouch:
    def test_minimum_is_two(self) -> None:
        assert ANCIENT_MIN_UNANIMOUS_READS == 2

    def test_two_unanimous_reads_vouch(self) -> None:
        assert reads_vouch(2, 0)

    def test_one_read_does_not(self) -> None:
        assert not reads_vouch(1, 0)

    def test_any_ancestral_read_does_not(self) -> None:
        assert not reads_vouch(30, 1)


class TestDamageRateIsLow:
    def test_constants(self) -> None:
        assert (ANCIENT_LOW_DAMAGE_RATE, ANCIENT_LOW_DAMAGE_P) == (0.03, 0.01)

    def test_p_threshold_boundary(self) -> None:
        # With no damage-like call, P(X <= 0) = 0.97 ** n: 0.00975 at n = 152, 0.01005 at 151
        assert damage_rate_is_low(0, 152)
        assert not damage_rate_is_low(0, 151)

    def test_a_rate_near_the_limit_is_not_low(self) -> None:
        assert not damage_rate_is_low(6, 200)  # 3% observed

    def test_a_high_rate_is_not_low(self) -> None:
        assert not damage_rate_is_low(20, 200)

    def test_no_exposed_sites_is_not_low(self) -> None:
        assert not damage_rate_is_low(0, 0)


def _damage_like_derived_sites(clf: HaplogroupClassifier, on_path: bool) -> list[tuple[str, int]]:
    """(node, position) for the C>T and G>A sites on, or off, the target's path."""
    path = set(clf.tree.path_to_root(TARGET))
    sites = []
    for node, info in clf._node_to_snp_info.items():
        if (node in path) != on_path:
            continue
        for pos, name in info:
            snp = clf._snp_name_to_snp[name]
            if (snp.ancestral, snp.derived) in {("C", "T"), ("G", "A")}:
                sites.append((node, pos))
    return sites


def _sample(
    clf: HaplogroupClassifier,
    ad: dict[int, tuple[int, int]] | None = None,
    damaged: frozenset[int] = frozenset(),
) -> dict[int, Variant]:
    """
    A TARGET sample whose calls carry no read counts, except the (ancestral,
    derived) reads given in `ad`. Sites in `damaged` read derived, as deamination
    of an ancestral C or G would.
    """
    ad = ad or {}
    alleles = site_alleles(clf)
    return {
        pos: _variant(*alleles[pos], 1 if pos in damaged else call, ad.get(pos), pos)
        for pos, call in true_calls(clf, TARGET).items()
    }


def _path_damage(clf: HaplogroupClassifier, scores) -> int:
    return sum(scores[n]["damage"] for n in clf.tree.path_to_root(TARGET) if n in scores)


class TestD2:
    """Rule 1: read counts decide, whatever the sample's damage rate."""

    def _one_site(self, clf, ad):
        node, pos = _damage_like_derived_sites(clf, on_path=True)[0]
        snp = clf._snp_name_to_snp[next(n for p, n in clf._node_to_snp_info[node] if p == pos)]
        scores = clf._score_haplogroups({pos: _variant(snp.ancestral, snp.derived, 1, ad, pos)})
        return scores[node]

    def test_two_unanimous_reads_count(self, clf) -> None:
        counts = self._one_site(clf, (0, 2))
        assert (counts["derived"], counts["damage"]) == (1, 0)

    def test_one_read_is_set_aside(self, clf) -> None:
        counts = self._one_site(clf, (0, 1))
        assert (counts["derived"], counts["damage"]) == (0, 1)

    def test_an_ancestral_read_sets_it_aside(self, clf) -> None:
        counts = self._one_site(clf, (1, 4))
        assert (counts["derived"], counts["damage"]) == (0, 1)

    def test_without_read_counts_one_call_alone_is_set_aside(self, clf) -> None:
        # No AD: rule B decides, and one call gives it no damage estimate
        counts = self._one_site(clf, None)
        assert (counts["derived"], counts["damage"]) == (0, 1)


class TestB:
    """Rule 2: calls without read counts count when the sample's damage is clearly low."""

    def test_an_undamaged_sample_counts_its_damage_like_derived_calls(self, clf) -> None:
        on_path = _damage_like_derived_sites(clf, on_path=True)
        assert on_path, "fixture: the path needs C>T/G>A sites"

        scores = clf._score_haplogroups(_sample(clf))

        assert _path_damage(clf, scores) == 0
        for node, _ in on_path:
            assert scores[node]["derived"] >= 1

    def test_an_undamaged_samples_result_counts_them(self, clf) -> None:
        """The result of classifying an undamaged sample without read counts has every
        path site derived and none set aside as damage."""
        call = clf.classify_variants(_sample(clf), "S1")

        path_sites = sum(
            len(clf._node_to_snp_info.get(node, ())) for node in clf.tree.path_to_root(TARGET)
        )
        assert call.haplogroup == TARGET
        assert call.snp_stats.filtered_damage == 0
        assert call.snp_stats.path_derived == path_sites

    def test_a_damaged_sample_keeps_them_set_aside(self, clf) -> None:
        off = [pos for _, pos in _damage_like_derived_sites(clf, on_path=False)]
        damaged = frozenset(off[::5])  # a fifth of off-lineage C>T/G>A sites read derived

        scores = clf._score_haplogroups(_sample(clf, damaged=damaged))

        assert _path_damage(clf, scores) == len(_damage_like_derived_sites(clf, on_path=True))

    def test_the_bayesian_counts_are_unchanged(self, clf) -> None:
        # The Bayesian engine scores with the filter off; B must not touch it
        scores = clf._score_haplogroups(_sample(clf), damage_filter=False)
        assert all(c["damage"] == 0 for c in scores.values())


class TestPrecedence:
    def test_read_counts_override_a_low_damage_sample(self, clf) -> None:
        (node, pos), *_ = _damage_like_derived_sites(clf, on_path=True)
        # B fires for the sample, but this call's one read is not enough
        scores = clf._score_haplogroups(_sample(clf, ad={pos: (0, 1)}))
        assert scores[node]["damage"] == 1

    def test_read_counts_override_a_damaged_sample(self, clf) -> None:
        off = [pos for _, pos in _damage_like_derived_sites(clf, on_path=False)]
        (node, pos), *_ = _damage_like_derived_sites(clf, on_path=True)
        damaged = frozenset(off[::5])
        without = clf._score_haplogroups(_sample(clf, damaged=damaged))

        scores = clf._score_haplogroups(_sample(clf, ad={pos: (0, 5)}, damaged=damaged))

        assert scores[node]["derived"] == without[node]["derived"] + 1
        # the rest of the path stays set aside
        assert _path_damage(clf, scores) == _path_damage(clf, without) - 1

    def test_damage_like_ancestral_calls_stay_set_aside(self, clf) -> None:
        # Neither rule touches an ancestral T at a T>C site (or A at A>G): it stays set aside
        scores = clf._score_haplogroups(_sample(clf))
        off_damage = sum(
            c["damage"] for n, c in scores.items() if n not in clf.tree.path_to_root(TARGET)
        )
        assert off_damage > 0


class TestDamageEstimateIsUnbiased:
    """
    A branch chosen for the estimate must have an ancestral call that is not itself a
    trial. Otherwise a branch whose only call is an undamaged C at a C>T site joins the
    estimate as a miss, while the same branch with that site damaged has no ancestral
    call and drops out: the estimate runs low, most at low coverage.
    """

    REPS = 40
    DAMAGE = 0.05

    @pytest.mark.parametrize("density", [1.0, 0.3, 0.1])
    def test_damaged_sample_is_estimated_near_its_rate_and_b_stays_off(
        self, clf, density: float
    ) -> None:
        alleles = site_alleles(clf)
        truth = true_calls(clf, TARGET)
        hits = trials = fired = 0
        for rep in range(self.REPS):
            rng = random.Random(rep)
            calls = damaged_calls(
                alleles, noisy_calls(clf, TARGET, density, 0.0, rng, truth), self.DAMAGE, rng
            )
            scores, set_aside, exposed = clf._count_sites(as_variants(alleles, calls), True)
            h, t = clf._damage_estimate(scores, set_aside, exposed)
            hits, trials = hits + h, trials + t
            fired += damage_rate_is_low(h, t)

        assert fired == 0
        # within three standard errors of the true rate
        standard_error = (self.DAMAGE * (1 - self.DAMAGE) / trials) ** 0.5
        assert abs(hits / trials - self.DAMAGE) < 3 * standard_error
