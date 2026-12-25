"""The posterior floor: a Bayesian call steps up until its own clade posterior reaches it.

ROOT > A > A1 > {A1a, A1b}, A > A2, and ROOT > B > B1, as in test_lineage_call.
"""

from __future__ import annotations

import pytest

from yallhap.bayesian import BayesianClassifier
from yallhap.classifier import HaplogroupClassifier
from yallhap.config import DEFAULTS
from yallhap.errors import InputError
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

TREE = {"ROOT": ["A", "B"], "A": ["A1", "A2"], "A1": ["A1a", "A1b"], "B": ["B1"]}
# A2's lineage holds 0.95, enough for the lineage rule, and A2 itself 0.6
UNSURE = [("A2", 0.6), ("A", 0.35), ("B1", 0.05)]


def _call(posteriors: list[tuple[str, float]], **options: float) -> tuple[str, float]:
    classifier = BayesianClassifier(tree=Tree.from_dict(TREE), snp_db=SNPDatabase(), **options)
    return classifier.lineage_call(posteriors)


def test_the_default_is_0_7() -> None:
    assert DEFAULTS.min_posterior == 0.7


def test_an_unsure_call_steps_up_to_the_first_ancestor_that_reaches_the_floor() -> None:
    name, posterior = _call(UNSURE)

    assert name == "A"
    assert posterior == pytest.approx(0.95)


def test_a_floor_of_0_leaves_the_call_to_the_lineage_rule() -> None:
    assert _call(UNSURE, min_posterior=0.0) == ("A2", 0.6)


@pytest.mark.parametrize("held", [0.7, 0.7 - 1e-13])
def test_a_posterior_at_the_floor_less_rounding_is_enough(held: float) -> None:
    assert _call([("A2", held), ("A", 1 - held)]) == ("A2", held)


def test_a_posterior_just_under_the_floor_is_not_enough() -> None:
    assert _call([("A2", 0.699), ("A", 0.301)])[0] == "A"


def test_it_can_stop_at_an_ancestor_no_tested_site_sets_apart() -> None:
    # A1 has no region of its own; its two children hold 0.73 between them
    name, posterior = _call([("A1a", 0.65), ("ROOT", 0.27), ("A1b", 0.08)])

    assert name == "A1"
    assert posterior == pytest.approx(0.73)


def test_a_floor_of_1_calls_the_root_when_any_of_the_posterior_is_elsewhere() -> None:
    assert _call(UNSURE, min_posterior=1.0) == ("ROOT", 1.0)


def test_the_floor_never_makes_a_call_deeper() -> None:
    # Under 0.9 on A1a's lineage, so the lineage rule already stops at A1
    posteriors = [("A1a", 0.8), ("A1b", 0.15), ("A1", 0.05)]

    assert _call(posteriors) == _call(posteriors, min_posterior=0.0)


@pytest.mark.parametrize("floor", [-0.1, 1.1, float("nan")])
@pytest.mark.parametrize("bayesian", [True, False])
def test_a_floor_outside_0_to_1_is_refused(floor: float, bayesian: bool) -> None:
    with pytest.raises(InputError, match="min_posterior"):
        HaplogroupClassifier(
            Tree.from_dict(TREE), SNPDatabase(), bayesian=bayesian, min_posterior=floor
        )
