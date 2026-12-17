"""
K13: the Bayesian engine's path likelihoods, exactly as summed node by node, at a cost
that follows the branches a sample's calls reach rather than every node's depth.
"""

from __future__ import annotations

import math
import random

import pytest
from minitree import as_variants, load_snp_db, load_tree, noisy_calls, site_alleles, true_calls

from yallhap.bayesian import BayesianClassifier, compute_path_likelihood
from yallhap.classifier import HaplogroupClassifier
from yallhap.tree import Tree

MODES = [
    {},
    {"prior_type": "edge-length"},
    {"ancient_mode": True},
    {"ancient_mode": True, "transversions_only": True},
]


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


def _reference_posteriors(
    bayes: BayesianClassifier, variants: dict, is_ancient: bool
) -> list[tuple[str, float]]:
    """compute_posteriors as it was before K13: every node's path summed from scratch."""
    branch_likelihoods = bayes._compute_all_branch_likelihoods(variants, is_ancient)
    path = {
        hg: compute_path_likelihood(bayes.tree, hg, branch_likelihoods) for hg in bayes.tree.nodes
    }
    max_log_lik = max(path.values())
    representative = bayes._observed_representatives(branch_likelihoods)
    unnormalized: dict[str, float] = {}
    for hg, log_lik in path.items():
        prior = bayes._prior.get(hg, 1.0 / len(path))
        log_prior = math.log(prior) if prior > 0 else -100.0
        rep = representative[hg]
        unnormalized[rep] = unnormalized.get(rep, 0.0) + math.exp(log_lik - max_log_lik + log_prior)
    total = sum(unnormalized.values())
    posteriors = [(hg, prob / total) for hg, prob in unnormalized.items()]
    posteriors.sort(key=lambda x: (-x[1], bayes.tree.get(x[0]).depth, x[0]))
    return posteriors


def _samples(clf: HaplogroupClassifier) -> list[dict]:
    rng = random.Random(5)
    alleles = site_alleles(clf)
    out = []
    for target in ("R-L21", "E-M2", "I-FTB22815", "J-Y8975"):
        truth = true_calls(clf, target)
        for density, error in ((1.0, 0.0), (0.3, 0.02), (0.05, 0.05)):
            calls = noisy_calls(clf, target, density, error, rng, truth)
            out.append(as_variants(alleles, calls))
    out.append({})
    return out


@pytest.mark.parametrize("mode", MODES)
def test_posteriors_equal_node_by_node_sums_exactly(tree, snp_db, mode) -> None:
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38", bayesian=True, **mode)  # type: ignore[arg-type]
    bayes = clf._bayesian_classifier
    assert bayes is not None
    for variants in _samples(clf):
        got = bayes.compute_posteriors(variants, is_ancient=clf.ancient_mode)
        assert got == _reference_posteriors(bayes, variants, clf.ancient_mode)


def test_posteriors_walk_no_path_per_node(tree, snp_db, monkeypatch) -> None:
    """The path sums don't walk each node's path to the root (69,700 nodes x ~37 deep in YFull)."""
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38", bayesian=True)
    bayes = clf._bayesian_classifier
    assert bayes is not None
    variants = as_variants(site_alleles(clf), true_calls(clf, "R-L21"))
    walks = []
    real = Tree.path_to_root
    monkeypatch.setattr(Tree, "path_to_root", lambda self, n: walks.append(n) or real(self, n))

    bayes.compute_posteriors(variants)

    assert len(walks) < len(tree.nodes) // 10
