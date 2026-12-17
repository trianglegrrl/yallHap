"""The defaults of every entry point, in one frozen config (task I1, Decision 24).

`yallhap classify`, `yallhap batch`, `yallhap.classify()`, the
HaplogroupClassifier constructor, the BAM readers and
scripts/validate_concordance.py all take their defaults from `DEFAULTS`, so a
sample filters and scores the same way whichever of them classifies it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from yallhap.ancient import DamageRescaleMode
    from yallhap.snps import ReferenceGenome


@dataclass(frozen=True)
class ClassifierDefaults:
    """Default options shared by every way of classifying a sample."""

    reference: ReferenceGenome = "grch38"
    # Variant filters, modern samples
    min_depth: int = 10
    min_quality: int = 20
    # Variant filters with ancient mode: damaged, low-coverage calls are kept
    ancient_min_depth: int = 1
    ancient_min_quality: int = 0
    damage_rescale: DamageRescaleMode = "none"
    # Bayesian engine
    prior_type: str = "uniform"
    error_rate: float = 0.001
    damage_rate: float = 0.1
    # Heuristic ancient mode: the branch contradiction test
    branch_p_value: float = 0.001
    branch_error_rate: float = 0.05
    # BAM pileup
    min_base_quality: int = 20
    min_mapping_quality: int = 20

    def filters(self, ancient: bool) -> tuple[int, int]:
        """The default (min_depth, min_quality) with or without ancient mode."""
        if ancient:
            return self.ancient_min_depth, self.ancient_min_quality
        return self.min_depth, self.min_quality


DEFAULTS = ClassifierDefaults()
