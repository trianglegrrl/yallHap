"""Small statistics helpers shared by the estimators and the evaluation."""

from __future__ import annotations

import math
from collections.abc import Iterable

# Two-sided 95% normal quantile
Z_95 = 1.959963984540054


def wilson_interval(successes: int, trials: int, z: float = Z_95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion (trials > 0)."""
    p = successes / trials
    denominator = 1 + z * z / trials
    centre = (p + z * z / (2 * trials)) / denominator
    half = z * math.sqrt(p * (1 - p) / trials + z * z / (4 * trials * trials)) / denominator
    return max(0.0, centre - half), min(1.0, centre + half)


def newcombe_paired_interval(
    first: Iterable[bool], second: Iterable[bool], z: float = Z_95
) -> tuple[float, float]:
    """
    Newcombe's method 10: a 95% interval for the difference of two paired proportions.

    Wilson score intervals for each proportion, joined through a
    continuity-corrected estimate of their correlation (Newcombe 1998,
    Statistics in Medicine 17:2635-2650). Returns the interval for
    (first success rate) - (second success rate); needs at least one pair.
    """
    pairs = list(zip(first, second, strict=True))
    n = len(pairs)
    if n == 0:
        raise ValueError("newcombe_paired_interval needs at least one pair")
    e = sum(a and b for a, b in pairs)
    f = sum(a and not b for a, b in pairs)
    g = sum(b and not a for a, b in pairs)
    h = n - e - f - g
    p1, p2 = (e + f) / n, (e + g) / n
    low1, high1 = wilson_interval(e + f, n, z)
    low2, high2 = wilson_interval(e + g, n, z)
    denominator = math.sqrt((e + f) * (g + h) * (e + g) * (f + h))
    numerator: float = e * h - f * g
    if numerator > 0:
        numerator = max(numerator - n / 2, 0.0)
    phi = numerator / denominator if denominator else 0.0
    lower_1, upper_1 = p1 - low1, high1 - p1
    lower_2, upper_2 = p2 - low2, high2 - p2
    delta = p1 - p2
    return (
        delta - math.sqrt(lower_1**2 - 2 * phi * lower_1 * upper_2 + upper_2**2),
        delta + math.sqrt(upper_1**2 - 2 * phi * upper_1 * lower_2 + lower_2**2),
    )


def mcnemar_exact(first: Iterable[bool], second: Iterable[bool]) -> dict[str, float | int | None]:
    """
    Exact (binomial) McNemar test of paired successes.

    Returns the discordant counts, the difference in success rates and the
    two-sided p-value, and Newcombe's 95% interval for that difference
    (None when there are no pairs).
    """
    first_list, second_list = list(first), list(second)
    pairs = list(zip(first_list, second_list, strict=True))
    only_first = sum(a and not b for a, b in pairs)
    only_second = sum(b and not a for a, b in pairs)
    n = only_first + only_second
    tail = sum(math.comb(n, k) for k in range(min(only_first, only_second) + 1)) / 2**n if n else 1
    low, high = newcombe_paired_interval(first_list, second_list) if pairs else (None, None)
    return {
        "n_pairs": len(pairs),
        "only_first": only_first,
        "only_second": only_second,
        "difference": (only_first - only_second) / len(pairs) if pairs else None,
        "difference_low": low,
        "difference_high": high,
        "p_exact": min(1.0, 2 * tail) if n else 1.0,
    }


def holm(p_values: list[float]) -> list[float]:
    """Holm-Bonferroni adjusted p-values, in input order."""
    order = sorted(range(len(p_values)), key=lambda i: p_values[i])
    adjusted = [0.0] * len(p_values)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(p_values) - rank) * p_values[i]))
        adjusted[i] = running
    return adjusted
