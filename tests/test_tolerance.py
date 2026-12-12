"""B6c: heuristic --ancient tests each branch's ancestral calls against the error rate."""

from __future__ import annotations

import math

import pytest
from minitree import load_snp_db, load_tree

from yallhap.classifier import HaplogroupClassifier
from yallhap.tolerance import BRANCH_ERROR_RATE, binomial_tail


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(
        load_tree(), load_snp_db("grch38"), reference="grch38", min_depth=1, ancient_mode=True
    )


def _scores(branches: dict[str, tuple[int, int]]) -> dict[str, dict[str, int]]:
    """Counts for the path of R-L21, as (derived, ancestral) per named branch."""
    return {
        name: {"derived": d, "ancestral": a, "missing": 0, "damage": 0}
        for name, (d, a) in branches.items()
    }


class TestBinomialTail:
    def test_at_least_zero_is_certain(self) -> None:
        assert binomial_tail(0, 50, 0.01) == 1.0

    def test_more_than_n_is_impossible(self) -> None:
        assert binomial_tail(6, 5, 0.01) == 0.0

    def test_one_of_one_is_the_rate(self) -> None:
        assert binomial_tail(1, 1, 0.01) == pytest.approx(0.01)

    def test_matches_the_direct_sum(self) -> None:
        n, k, p = 40, 5, 0.03
        direct = sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k, n + 1))
        assert binomial_tail(k, n, p) == pytest.approx(direct, rel=1e-9)

    def test_long_branch_does_not_overflow(self) -> None:
        assert 0.0 < binomial_tail(300, 5000, 0.01) < 1e-100

    def test_error_rate_is_the_bayesian_ancient_floor(self) -> None:
        assert BRANCH_ERROR_RATE == 0.05


class TestBranchTest:
    def test_backbone_branch_with_errors_at_the_rate_keeps_its_subtree(self, clf) -> None:
        # 400 sites, 4 ancestral (1%): P(>=4) is ~1, nowhere near 0.001
        scores = _scores({"R-M269": (396, 4)})
        assert not clf._path_contradicted("R-M269", scores)

    def test_the_assumed_rate_is_the_option(self, clf) -> None:
        # 20 of 400 is the 5% the default assumes, and 5 times what 1% makes likely
        scores = _scores({"R-M269": (380, 20)})
        noisy = HaplogroupClassifier(
            clf.tree, clf.snp_db, reference="grch38", ancient_mode=True, branch_error_rate=0.01
        )
        assert not clf._path_contradicted("R-M269", scores)
        assert noisy._path_contradicted("R-M269", scores)

    def test_branch_far_above_the_rate_removes_its_subtree(self, clf) -> None:
        # 400 sites, 60 ancestral (15%): P(>=60) is ~1e-13
        scores = _scores({"R-M269": (340, 60)})
        assert clf._path_contradicted("R-L21", scores)

    def test_short_branch_with_most_calls_ancestral_is_contradicted(self, clf) -> None:
        scores = _scores({"R-M269": (1, 5)})
        assert clf._path_contradicted("R-M269", scores)

    def test_one_ancestral_call_on_a_short_branch_is_not(self, clf) -> None:
        scores = _scores({"R-M269": (5, 1)})
        assert not clf._path_contradicted("R-M269", scores)

    def test_threshold_is_the_option(self, clf) -> None:
        scores = _scores({"R-M269": (5, 1)})
        strict = HaplogroupClassifier(
            clf.tree, clf.snp_db, reference="grch38", ancient_mode=True, branch_p_value=0.5
        )
        assert strict._path_contradicted("R-M269", scores)

    def test_one_bad_branch_is_not_diluted_by_clean_ones(self, clf) -> None:
        # 10 of 12 calls ancestral on one branch, 2,000 clean calls elsewhere on the
        # path: a test over the whole path (10 of 2,012, expected 20) would pass it
        branches = {"R-M269": (500, 0), "R-P297": (2, 10), "R-L21": (1500, 0)}
        assert clf._path_contradicted("R-L21", _scores(branches))


def test_python_api_refuses_the_old_option() -> None:
    with pytest.raises(TypeError):
        HaplogroupClassifier(  # type: ignore[call-arg]
            load_tree(), load_snp_db("grch38"), max_tolerance=3
        )
