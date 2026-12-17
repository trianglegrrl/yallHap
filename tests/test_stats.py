"""Tests for the shared statistics helpers (C1, C6)."""

from __future__ import annotations

import pytest

from yallhap.stats import holm, mcnemar_exact, newcombe_paired_interval, wilson_interval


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


# Newcombe RG (1998), Statistics in Medicine 17:2635-2650, Table III, method 10:
# (e both, f only first, g only second, h neither) -> 95% interval for the difference.
# (The paper's Table III also gives methods 8 and 9; method 10 is the continuity-corrected phi.)
NEWCOMBE_1998_TABLE_III_METHOD_10 = [
    ((36, 12, 2, 0), (0.0569, 0.3404)),
    ((20, 12, 2, 16), (0.0562, 0.3292)),
    ((18, 12, 2, 18), (0.0562, 0.3290)),
    ((36, 14, 0, 0), (0.1528, 0.4167)),
    ((35, 14, 0, 1), (0.1461, 0.4175)),
    ((18, 14, 0, 18), (0.1441, 0.3963)),
    ((2, 97, 1, 0), (0.8721, 0.9854)),
    ((1, 97, 1, 1), (0.8736, 0.9850)),
]


@pytest.mark.parametrize("counts, expected", NEWCOMBE_1998_TABLE_III_METHOD_10)
def test_newcombe_paired_interval_matches_the_published_table(
    counts: tuple[int, int, int, int], expected: tuple[float, float]
) -> None:
    both, only_first, only_second, neither = counts
    first = [True] * (both + only_first) + [False] * (only_second + neither)
    second = [True] * both + [False] * only_first + [True] * only_second + [False] * neither

    low, high = newcombe_paired_interval(first, second)

    assert (low, high) == pytest.approx(expected, abs=1e-4)


def test_mcnemar_row_carries_the_newcombe_interval() -> None:
    first = [True] * 12 + [False] * 2 + [True] * 36
    second = [False] * 12 + [True] * 2 + [True] * 36

    test = mcnemar_exact(first, second)

    assert (test["difference_low"], test["difference_high"]) == pytest.approx(
        (0.0569, 0.3404), abs=5e-5
    )


def test_newcombe_paired_interval_needs_at_least_one_pair() -> None:
    with pytest.raises(ValueError, match="at least one pair"):
        newcombe_paired_interval([], [])
