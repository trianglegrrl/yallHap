"""
Tests for tree-aware scoring of calls against reference labels (task C4).

A call is scored by where it sits relative to the true node on the tree:
the same node, an ancestor (less specific, still right), a descendant (more
specific than the label), on another lineage, or no call at all. First-letter
matching scored ROOT as correct for every R sample.
"""

from __future__ import annotations

import pytest
from minitree import load_tree

from yallhap.evaluation import (
    ANCESTOR,
    DESCENDANT,
    EXACT,
    INCOMPATIBLE,
    NO_CALL,
    UNMAPPED,
    LabelResolver,
    score,
    summarize,
)

ROOT = 'ROOT (Y-Chromosome "Adam")'


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def resolver(tree):
    return LabelResolver(tree)


class TestResolve:
    def test_node_names_resolve_to_themselves(self, resolver) -> None:
        assert resolver.resolve("R-L21") == "R-L21"
        assert resolver.resolve("CT") == "CT"

    def test_snp_label_resolves_through_a_synonym(self, resolver) -> None:
        # R-L21 lists "S145, L459" among its SNPs
        assert resolver.resolve("R-S145") == "R-L21"
        assert resolver.resolve("R-M529") == "R-L21"

    def test_unknown_or_missing_labels_are_unmapped(self, resolver) -> None:
        assert resolver.resolve("R-NOSUCHSNP") is None
        assert resolver.resolve("..") is None
        assert resolver.resolve("") is None

    def test_snp_from_another_clade_letter_is_not_trusted(self, resolver) -> None:
        # the SNP exists, but under R; a label claiming it for I can't be placed
        assert resolver.resolve("I-L21") is None


class TestScore:
    def test_relations(self, tree) -> None:
        assert score(tree, "R-L21", "R-L21").relation == EXACT
        assert score(tree, "R-L21", "R").relation == ANCESTOR
        assert score(tree, "R", "R-L21").relation == DESCENDANT
        assert score(tree, "R-L21", "J-Y8975").relation == INCOMPATIBLE
        assert score(tree, "R-L21", "NA").relation == NO_CALL
        assert score(tree, None, "R").relation == UNMAPPED

    def test_root_is_an_ancestor_not_a_match(self, tree) -> None:
        outcome = score(tree, "R-L21", ROOT)

        assert outcome.relation == ANCESTOR
        assert outcome.depth_difference == -tree.get("R-L21").depth

    def test_depth_difference_is_called_minus_true(self, tree) -> None:
        outcome = score(tree, "R-L21", "R")

        assert outcome.depth_difference == tree.get("R").depth - tree.get("R-L21").depth


class TestSummarize:
    def test_counts_rates_and_wilson_intervals(self, tree) -> None:
        outcomes = [score(tree, "R-L21", "R-L21")] * 8 + [score(tree, "R-L21", "R")] * 2

        summary = summarize(outcomes)

        assert summary["n"] == 10
        assert summary["counts"][EXACT] == 8
        assert summary["rates"][EXACT] == pytest.approx(0.8)
        low, high = summary["ci95"][EXACT]
        assert low < 0.8 < high
        # on the right lineage = exact, ancestor or descendant
        assert summary["rates"]["on_lineage"] == pytest.approx(1.0)

    def test_unmapped_labels_are_excluded_from_n(self, tree) -> None:
        outcomes = [score(tree, "R-L21", "R-L21"), score(tree, None, "R")]

        summary = summarize(outcomes)

        assert summary["n"] == 1
        assert summary["excluded_unmapped"] == 1


class TestAttainable:
    """The deepest node on the label's path that the man's data can show at all."""

    def test_deepest_informative_node_on_the_path(self, tree) -> None:
        from yallhap.evaluation import attainable_node

        # sites called only up to R: the data can't show R-L21
        assert attainable_node(tree, "R-L21", {"R", "CT"}) == "R"
        assert attainable_node(tree, "R-L21", {"R-L21", "R"}) == "R-L21"

    def test_nothing_informative_leaves_the_root(self, tree) -> None:
        from yallhap.evaluation import attainable_node

        assert attainable_node(tree, "R-L21", set()) == ROOT


class TestScoreAgainstAttainable:
    """A call off the label's lineage stays off it when scored against the attainable node."""

    def test_sister_of_the_label_below_the_attainable_node_is_incompatible(self, tree) -> None:
        from yallhap.evaluation import score_against_attainable

        # R1a sits under R but not on R-L21's lineage
        outcome = score_against_attainable(tree, "R-L21", "R", "R1a")

        assert outcome.relation == INCOMPATIBLE

    def test_call_on_the_lineage_is_scored_against_the_attainable_node(self, tree) -> None:
        from yallhap.evaluation import score_against_attainable

        assert score_against_attainable(tree, "R-L21", "R", "R").relation == EXACT
        assert score_against_attainable(tree, "R-L21", "R", "R-L21").relation == DESCENDANT
        assert score_against_attainable(tree, "R-L21", "R", ROOT).relation == ANCESTOR
        assert score_against_attainable(tree, "R-L21", "R", "NA").relation == NO_CALL

    def test_unmapped_label_stays_unmapped(self, tree) -> None:
        from yallhap.evaluation import score_against_attainable

        assert score_against_attainable(tree, None, "R", "R").relation == UNMAPPED

    def test_below_the_label_is_a_descendant_of_the_attainable_node(self, tree) -> None:
        from yallhap.evaluation import score_against_attainable

        below = next(n for n in tree.nodes if n != "R-L21" and "R-L21" in tree.path_to_root(n))
        assert score_against_attainable(tree, "R-L21", "R", below).relation == DESCENDANT

    def test_off_the_attainable_node_is_incompatible(self, tree) -> None:
        from yallhap.evaluation import score_against_attainable

        assert score_against_attainable(tree, "R-L21", "R", "J-Y8975").relation == INCOMPATIBLE
