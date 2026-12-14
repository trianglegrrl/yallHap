"""
More derived calls on a backbone branch must not make the heuristic's call shallower (G11).

A sparse sample of a man on J-P58 has one derived call on each of J1, J-Z2215, J-L620 and
J-P58, and some derived calls on CT, a backbone branch with 14 sites. With one derived call
on CT the heuristic calls J-P58. With 3 or more, CT becomes a "fully supported" branch, and
until G11 that tier shut out every candidate below it with fewer derived calls, so the same
man was called CT: more evidence, a shallower call. C5 saw it on real men: at 1,000 sites
62% of heuristic calls stopped on the backbone, against 43% at 300.

Only transversion sites are used, so the ancient-mode damage filter keeps them all.
"""

from __future__ import annotations

import pytest
from minitree import Call, as_variants, load_snp_db, load_tree, site_alleles

from yallhap.ancient import is_transversion
from yallhap.classifier import HaplogroupClassifier

TARGET = "J-P58"
BACKBONE = "CT"
# One derived call on each of these branches between CT and the target
DEEPER = ("J1", "J-Z2215", "J-L620", "J-P58")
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


def test_one_derived_call_on_the_backbone_reaches_the_target(classifier):
    assert _call(classifier, 1) == TARGET


@pytest.mark.parametrize("backbone_derived", [2, 3, 5])
def test_more_derived_calls_on_the_backbone_do_not_make_the_call_shallower(
    classifier, tree, backbone_derived
):
    called = _call(classifier, backbone_derived)
    message = f"{backbone_derived} derived on {BACKBONE} gave {called}, where 1 gives {TARGET}"
    assert called in tree and TARGET in tree.path_to_root(called), message
