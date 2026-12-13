"""lineage_call at its edges: the threshold itself, the cap at 1, the fallback (K12).

ROOT > A > A1 > {A1a, A1b}, A > A2, and ROOT > B > B1, as in test_bayesian's
TestLineageCallOnSyntheticPosteriors.
"""

from __future__ import annotations

from yallhap.bayesian import MIN_LINEAGE_POSTERIOR, BayesianClassifier
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

TREE = {"ROOT": ["A", "B"], "A": ["A1", "A2"], "A1": ["A1a", "A1b"], "B": ["B1"]}


def _call(posteriors: list[tuple[str, float]]) -> tuple[str, float]:
    classifier = BayesianClassifier(tree=Tree.from_dict(TREE), snp_db=SNPDatabase())
    return classifier.lineage_call(posteriors)


def test_a_lineage_mass_at_the_threshold_less_its_tolerance_is_enough() -> None:
    at = MIN_LINEAGE_POSTERIOR - 1e-12

    assert _call([("A2", at), ("B1", 1 - at)]) == ("A2", at)


def test_a_lineage_mass_of_exactly_the_threshold_is_enough() -> None:
    assert _call([("A2", MIN_LINEAGE_POSTERIOR), ("B1", 1 - MIN_LINEAGE_POSTERIOR)]) == (
        "A2",
        MIN_LINEAGE_POSTERIOR,
    )


def test_a_clade_mass_that_rounds_past_1_is_reported_as_1() -> None:
    # 0.54 + 0.34 + (0.02 + 0.1) sums to 1.0000000000000002 in floating point
    posteriors = [("A2", 0.54), ("A1a", 0.34), ("B1", 0.02), ("ROOT", 0.1)]
    assert sum(p for _, p in posteriors[:2]) + (0.02 + 0.1) > 1

    assert _call(posteriors) == ("ROOT", 1.0)


def test_with_no_candidate_on_the_lineage_the_call_is_the_root_at_1() -> None:
    # Neither A nor ROOT has a region of its own, and A2 has only half the mass
    assert _call([("A2", 0.5), ("B1", 0.5)]) == ("ROOT", 1.0)
