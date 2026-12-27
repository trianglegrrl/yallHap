"""The Bayesian engine doesn't end a call on a branch its own markers don't favour.

With as many ancestral as derived calls at a branch's markers the likelihoods cancel,
and the prior, which grows with the size of the subtree, would decide.

ROOT > A > A1 > A1a, with the markers in MARKERS.
"""

from __future__ import annotations

import pytest

from yallhap.bayesian import BayesianClassifier
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNP, SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

# A1's many unobserved children give its region most of the prior
TREE = {
    "ROOT": ["A", "B"],
    "A": ["A1"],
    "A1": ["A1a", *(f"A1x{i}" for i in range(20))],
}
MARKERS = {"A": (100, 101), "A1": (200, 201, 202, 203), "A1a": (300, 301)}


# G > P > Q > X, where X holds most of the prior and a sample may have no call at P and Q
CHAIN = {"ROOT": ["G"], "G": ["P"], "P": ["Q"], "Q": ["X"], "X": [f"x{i}" for i in range(20)]}
CHAIN_MARKERS = {"G": (1, 2, 3), "P": (11,), "Q": (21,), "X": (31, 32)}


def _build(
    children: dict[str, list[str]], markers: dict[str, tuple[int, ...]]
) -> tuple[Tree, SNPDatabase]:
    db = SNPDatabase()
    snps: dict[str, list[str]] = {}
    for haplogroup, positions in markers.items():
        for position in positions:
            name = f"M{position}"
            snps.setdefault(haplogroup, []).append(name)
            db._add_snp(
                SNP(
                    name=name,
                    position_grch38=position,
                    ancestral="A",
                    derived="C",
                    haplogroup=haplogroup,
                )
            )
    tree = Tree.from_dict(children)
    for haplogroup, names in snps.items():
        tree.get(haplogroup).snps.extend(names)
    return tree, db


@pytest.fixture
def tree_and_db() -> tuple[Tree, SNPDatabase]:
    return _build(TREE, MARKERS)


@pytest.fixture
def chain() -> tuple[Tree, SNPDatabase]:
    return _build(CHAIN, CHAIN_MARKERS)


def _variants(
    derived: tuple[int, ...] = (), ancestral: tuple[int, ...] = (), quality: int | None = 99
) -> dict[int, Variant]:
    calls = {**dict.fromkeys(derived, 1), **dict.fromkeys(ancestral, 0)}
    return {
        p: Variant("Y", p, "A", ("C",), genotype=g, depth=20, quality=quality)
        for p, g in calls.items()
    }


def _call(
    tree_and_db: tuple[Tree, SNPDatabase], variants: dict[int, Variant], ancient: bool = False
) -> str:
    tree, db = tree_and_db
    best, _, _ = BayesianClassifier(tree, db).classify(variants, is_ancient=ancient)
    return best


@pytest.mark.parametrize("ancient", [False, True])
@pytest.mark.parametrize(("derived", "ancestral"), [((200,), (201,)), ((200, 201), (202, 203))])
def test_an_even_split_stops_above_the_branch(
    tree_and_db: tuple[Tree, SNPDatabase],
    derived: tuple[int, ...],
    ancestral: tuple[int, ...],
    ancient: bool,
) -> None:
    variants = _variants(derived=(100, 101, *derived), ancestral=ancestral)

    assert _call(tree_and_db, variants, ancient) == "A"


def test_more_derived_than_ancestral_enters_the_branch(
    tree_and_db: tuple[Tree, SNPDatabase],
) -> None:
    variants = _variants(derived=(100, 101, 200, 201), ancestral=(202,))

    assert _call(tree_and_db, variants) == "A1"


def test_a_weak_ancestral_call_still_counts_as_one(
    tree_and_db: tuple[Tree, SNPDatabase],
) -> None:
    variants = {**_variants(derived=(100, 101, 200)), **_variants(ancestral=(201,), quality=15)}

    assert _call(tree_and_db, variants) == "A"


def test_a_call_with_no_information_is_not_counted(
    tree_and_db: tuple[Tree, SNPDatabase],
) -> None:
    # GQ 3 is an error of 0.5: no evidence, so the branch has one derived call and none against
    variants = {**_variants(derived=(100, 101, 200)), **_variants(ancestral=(201,), quality=3)}

    assert _call(tree_and_db, variants) == "A1"


def test_a_split_branch_above_a_well_supported_one_does_not_stop_the_call(
    tree_and_db: tuple[Tree, SNPDatabase],
) -> None:
    variants = _variants(derived=(100, 101, 200, 300, 301), ancestral=(201,))

    assert _call(tree_and_db, variants) == "A1a"


def test_the_call_steps_past_branches_with_no_evidence_of_their_own(
    chain: tuple[Tree, SNPDatabase],
) -> None:
    # Only the split branch X favours P and Q over G
    assert _call(chain, _variants(derived=(1, 2, 3, 31), ancestral=(32,))) == "G"


def test_with_only_split_branches_there_is_no_call(chain: tuple[Tree, SNPDatabase]) -> None:
    clf = HaplogroupClassifier(*chain, reference="grch38", bayesian=True)

    call = clf.classify_variants(_variants(derived=(1, 31), ancestral=(2, 32)), "s")

    assert (call.haplogroup, call.call_status) == ("NA", "low_evidence")


def test_haplogroup_classifier_applies_it_and_reports_the_posterior_of_its_call(
    tree_and_db: tuple[Tree, SNPDatabase],
) -> None:
    clf = HaplogroupClassifier(*tree_and_db, reference="grch38", bayesian=True)

    call = clf.classify_variants(_variants(derived=(100, 101, 200), ancestral=(201,)), "s")

    assert call.haplogroup == "A"
    assert call.posterior is not None and call.posterior > 0.99
