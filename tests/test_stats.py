"""Tests for the shared statistics helpers (C1, C6)."""

from __future__ import annotations

import pytest

from yallhap.stats import holm, mcnemar_exact, wilson_interval


def test_wilson_interval_brackets_the_proportion() -> None:
    low, high = wilson_interval(1230, 1233)

    assert low < 1230 / 1233 < high < 1.0


def test_mcnemar_uses_only_discordant_pairs() -> None:
    # 10 pairs where only the first succeeds, 2 where only the second does
    first = [True] * 10 + [False] * 2 + [True] * 50
    second = [False] * 10 + [True] * 2 + [True] * 50

    test = mcnemar_exact(first, second)

    assert (test["only_first"], test["only_second"], test["n_pairs"]) == (10, 2, 62)
    # two-sided exact binomial: 2 * P(X <= 2 | n=12, p=0.5) = 2 * 79/4096
    assert test["p_exact"] == pytest.approx(2 * 79 / 4096)
    assert test["difference"] == pytest.approx(8 / 62)


def test_mcnemar_without_discordant_pairs_is_p_one() -> None:
    assert mcnemar_exact([True, False], [True, False])["p_exact"] == 1.0


def test_holm_adjusts_in_input_order_and_stays_monotone() -> None:
    assert holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
