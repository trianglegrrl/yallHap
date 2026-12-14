"""
More derived calls on a backbone branch must not make the heuristic's call shallower (G11).

A sparse sample of a man on J-P58 has one derived call on each of J1, J-Z2215, J-L620 and
J-P58, and some derived calls on CT, a backbone branch with 14 sites. Until G11, 3 or more
on CT made CT a "fully supported" branch, and that tier shut out every candidate below it
with fewer derived calls, so the man was called CT; with 2 on CT he was NA (CT won the
2-derived tier, then failed G2's floor of 3, although his path has 6 derived calls). C5 saw
it on real men: at 1,000 sites 62% of heuristic calls stopped on the backbone, against 43%
at 300.

Since G11 the heuristic walks down from the tier's choice into the one child whose subtree
holds 2 or more derived calls. Here J-L620's subtree is the deepest that does (J-L620 and
J-P58, one each), so for every count on CT the call is J-L620 or below it: never CT, never
NA. J-P58 itself has one derived call, which the walk does not step on alone.

Only transversion sites are used, so the ancient-mode damage filter keeps them all.
"""

from __future__ import annotations

import pytest
from minitree import Call, as_variants, load_snp_db, load_tree, site_alleles, true_calls

from yallhap.ancient import is_transversion
from yallhap.classifier import HaplogroupClassifier

BACKBONE = "CT"
# One derived call on each of these branches between CT and J-P58
DEEPER = ("J1", "J-Z2215", "J-L620", "J-P58")
# The deepest node whose subtree holds 2 or more derived calls
SUPPORTED = "J-L620"
# CT has 8 transversion sites on the minitree
BACKBONE_COUNTS = range(1, 9)
MODES = {"plain": {}, "ancient": {"ancient_mode": True}}


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module", params=list(MODES))
def classifier(request, tree):
    return HaplogroupClassifier(
        tree, load_snp_db(), reference="grch38", min_depth=1, min_quality=0, **MODES[request.param]
    )


def _transversions(clf: HaplogroupClassifier, node: str) -> list[int]:
    alleles = site_alleles(clf)
    return [pos for pos, _ in clf._node_to_snp_info[node] if is_transversion(*alleles[pos])]


def _sample(clf: HaplogroupClassifier, backbone_derived: int) -> dict[int, Call]:
    """Derived calls only: `backbone_derived` on CT and one on each branch below it."""
    backbone = _transversions(clf, BACKBONE)
    assert len(backbone) >= backbone_derived, "the minitree has too few CT transversions"
    calls: dict[int, Call] = dict.fromkeys(backbone[:backbone_derived], 1)
    for node in DEEPER:
        calls[_transversions(clf, node)[0]] = 1
    return calls


def _call(clf: HaplogroupClassifier, backbone_derived: int) -> str:
    calls = _sample(clf, backbone_derived)
    return clf.classify_variants(as_variants(site_alleles(clf), calls), "man").haplogroup


def test_the_minitree_has_every_backbone_count(classifier):
    assert len(_transversions(classifier, BACKBONE)) == max(BACKBONE_COUNTS)


@pytest.mark.parametrize("backbone_derived", BACKBONE_COUNTS)
def test_no_backbone_count_makes_the_call_shallower_than_the_supported_subtree(
    classifier, tree, backbone_derived
):
    called = _call(classifier, backbone_derived)
    message = f"{backbone_derived} derived on {BACKBONE} gave {called}, not {SUPPORTED} or below"
    assert called in tree and SUPPORTED in tree.path_to_root(called), message


def test_the_walk_keeps_the_single_site_floor_at_full_coverage(tree):
    """
    G10's floor holds through the walk: it may pass through a single-site branch, but
    never stops on one. At full coverage with no error, a man on a chain of single-site
    branches is called above the chain, and stopped_above names where he is.
    """
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", min_depth=1, min_quality=0)
    alleles = site_alleles(clf)
    single_site = [
        (target, called.haplogroup)
        for target in clf._node_to_snp_info
        for called in [clf.classify_variants(as_variants(alleles, true_calls(clf, target)), "s")]
        if len(clf._node_to_snp_info.get(called.haplogroup, ())) == 1
    ]
    assert single_site == []


def test_the_walk_stops_on_a_branch_with_two_sites(tree):
    """
    CT fully supported (3 derived calls) is the tiers' choice. J-Y9274 has 2 sites, one
    derived, and its single-site child J-Y8975 the other derived call, so J-Y9274's subtree
    holds 2: the walk enters it and stops there, a branch with exactly BRANCH_MIN_DERIVED
    sites, and stopped_above names the single-site child.
    """
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", min_depth=1, min_quality=0)
    assert len(clf._node_to_snp_info["J-Y9274"]) == 2
    assert len(clf._node_to_snp_info["J-Y8975"]) == 1
    calls: dict[int, Call] = {pos: 1 for pos, _ in clf._node_to_snp_info[BACKBONE][:3]}
    calls[clf._node_to_snp_info["J-Y9274"][0][0]] = 1
    calls[clf._node_to_snp_info["J-Y8975"][0][0]] = 1
    called = clf.classify_variants(as_variants(site_alleles(clf), calls), "man")
    assert (called.haplogroup, called.stopped_above) == ("J-Y9274", "J-Y8975")


@pytest.mark.parametrize(
    ("backbone", "terminal", "consistent"),
    [
        (0.9, 1.0, True),
        (1.0, 0.9, True),
        (0.89, 1.0, False),
        (1.0, 0.89, False),
        (None, 1.0, False),
        (1.0, None, False),
    ],
)
def test_a_consistent_candidate_needs_both_scores_at_least_0_9(backbone, terminal, consistent):
    from yallhap.call import QCScores, SNPStats
    from yallhap.heuristic import _consistent

    qc = QCScores(qc1_backbone=backbone, qc2_terminal=terminal, qc3_path=1.0)
    assert _consistent(("X", 1.0, qc, SNPStats())) is consistent


def test_only_the_fallback_for_a_very_sparse_sample_calls_a_single_site_branch(tree):
    """
    docs/output.md's exception to the single-site floor: when no candidate has 2 derived
    calls on a consistent path (backbone 0.7 or more, the last count tier), the fallback
    tiers decide, and they can call a branch with one site. One derived call on each of
    CT, J1, J-Z2215 and J-Z2324 (one site) is called J-Z2324; G2's floor counts 4 derived
    calls on its path, so the call stands. Two derived calls on R-L21 do not change that
    when ancestral calls on its ancestors leave it a backbone of 0.22 (the ancestral call
    on R also takes its path score to 0, so it is no candidate). Without the call on R,
    R-L21 is a candidate in the fallback tiers, still below the count tiers, and wins on
    depth.
    """
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", min_depth=1, min_quality=0)
    assert len(clf._node_to_snp_info["J-Z2324"]) == 1
    calls: dict[int, Call] = {
        clf._node_to_snp_info[node][0][0]: 1 for node in ("CT", "J1", "J-Z2215", "J-Z2324")
    }
    called = clf.classify_variants(as_variants(site_alleles(clf), calls), "man")
    assert (called.haplogroup, called.call_status) == ("J-Z2324", "ok")

    against = ("K", "K2", "K2b", "P", "P-V1651", "P-M1254", "R")
    calls |= {pos: 0 for node in against for pos, _ in clf._node_to_snp_info[node]}
    calls |= {pos: 1 for pos, _ in clf._node_to_snp_info["R-L21"]}
    variants = as_variants(site_alleles(clf), calls)
    scores = clf._score_haplogroups(variants)
    assert scores["R-L21"]["derived"] == 2
    assert clf._calculate_backbone_score("R-L21", scores) == pytest.approx(2 / 9)
    called = clf.classify_variants(variants, "man")
    assert (called.haplogroup, called.call_status) == ("J-Z2324", "ok")

    calls |= {pos: None for pos, _ in clf._node_to_snp_info["R"]}
    variants = as_variants(site_alleles(clf), calls)
    scores = clf._score_haplogroups(variants)
    assert clf._calculate_backbone_score("R-L21", scores) == pytest.approx(2 / 8)
    assert clf._calculate_path_score("R-L21", scores) == 1.0
    called = clf.classify_variants(variants, "man")
    assert (called.haplogroup, called.call_status) == ("R-L21", "ok")
