"""
K13: the Bayesian engine's path sums, checked against compute_path_likelihood directly,
over branch likelihoods of every kind a run can hand it, and over nodes off the root.
"""

from __future__ import annotations

import pytest
from minitree import load_snp_db, load_tree

from yallhap.bayesian import BayesianClassifier, BranchLikelihood, compute_path_likelihood
from yallhap.tree import Node


def _branch(name: str, log_likelihood: float) -> BranchLikelihood:
    return BranchLikelihood(name, log_likelihood, 1, 0)


@pytest.fixture
def tree():
    """A fresh minitree with two nodes that hang off no root, one under the other."""
    tree = load_tree()
    tree.nodes["OFF1"] = Node(name="OFF1", parent_name=None, children_names=["OFF2"])
    tree.nodes["OFF2"] = Node(name="OFF2", parent_name="OFF1")
    return tree


@pytest.mark.parametrize("offset", [0, 1, 2], ids=["root scored", "root zero", "root unscored"])
def test_path_sums_equal_compute_path_likelihood_for_every_node(tree, offset) -> None:
    bayes = BayesianClassifier(tree, load_snp_db("grch38"))
    # Nonzero, exactly 1.0, zero and absent branches, down every path of the tree
    values = [-2.5, 0.0, None, -0.125, 1.0, None, 0.0, -7.0]
    branches = {}
    for i, node in enumerate(tree.iter_depth_first()):
        value = values[(i + offset) % len(values)]
        if value is not None:
            branches[node.name] = _branch(node.name, value)
    branches["OFF1"] = _branch("OFF1", -3.0)
    branches["OFF2"] = _branch("OFF2", -4.0)

    sums = bayes._path_log_likelihoods(branches)

    assert sums == {hg: compute_path_likelihood(tree, hg, branches) for hg in tree.nodes}
    assert sums["OFF1"] == -3.0
    assert sums["OFF2"] == -7.0
    assert len(set(sums.values())) > 4  # the fixture does separate the paths
