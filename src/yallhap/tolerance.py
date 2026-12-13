"""The binomial test behind heuristic --ancient's tolerance for ancestral calls."""

from __future__ import annotations

import math
from functools import lru_cache

from yallhap.config import DEFAULTS

# The error rate the test assumes for a call at a branch's sites. It is its own
# choice, not the Bayesian --ancient floor (0.01): --error-rate, 0.001 by default,
# would reject real ancient data. Simulated on the full tree at 0.1% to 10% true error,
# 0.05 never gave a worse exact count than the old flat count of 3 and never
# no-called more; 0.01 no-called 119 of 120 full-coverage men at 5% error.
BRANCH_ERROR_RATE = DEFAULTS.branch_error_rate


@lru_cache(maxsize=65536)
def binomial_tail(k: int, n: int, p: float) -> float:
    """P(X >= k) for X ~ Binomial(n, p), summed in log space so long branches don't overflow."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    log_p, log_q = math.log(p), math.log1p(-p)
    log_terms = [
        math.lgamma(n + 1)
        - math.lgamma(i + 1)
        - math.lgamma(n - i + 1)
        + i * log_p
        + (n - i) * log_q
        for i in range(k, n + 1)
    ]
    top = max(log_terms)
    total = math.exp(top) * sum(math.exp(t - top) for t in log_terms)
    return min(1.0, total)
