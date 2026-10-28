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


def mcnemar_exact(first: Iterable[bool], second: Iterable[bool]) -> dict[str, float | int | None]:
    """
    Exact (binomial) McNemar test of paired successes.

    Returns the discordant counts, the difference in success rates and the
    two-sided p-value.
    """
    pairs = list(zip(first, second, strict=True))
    only_first = sum(a and not b for a, b in pairs)
    only_second = sum(b and not a for a, b in pairs)
    n = only_first + only_second
    tail = sum(math.comb(n, k) for k in range(min(only_first, only_second) + 1)) / 2**n if n else 1
    return {
        "n_pairs": len(pairs),
        "only_first": only_first,
        "only_second": only_second,
        "difference": (only_first - only_second) / len(pairs) if pairs else None,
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
