"""The defaults of every entry point, in one frozen config (task I1, Decision 24).

`yallhap classify`, `yallhap batch`, `yallhap.classify()`, the
HaplogroupClassifier constructor, the BAM readers and
scripts/validate_concordance.py all take their defaults from `DEFAULTS`, so a
sample filters and scores the same way whichever of them classifies it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from yallhap.errors import InputError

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
    # The same for a VCF call that has both a depth and a genotype quality: GQ already
    # says how far to trust it, and a 30x genome has only about 15 reads on chrY. Only for
    # a sample in which at least this share of such calls meet the minimums above: a
    # shallow genome, or a woman's few stray reads, keeps those
    paired_min_depth: int = 1
    paired_min_quality: int = 0
    paired_min_share: float = 0.5
    # Variant filters with ancient mode: damaged, low-coverage calls are kept
    ancient_min_depth: int = 1
    ancient_min_quality: int = 0
    damage_rescale: DamageRescaleMode = "none"
    # Bayesian engine
    prior_type: str = "uniform"
    error_rate: float = 0.001
    damage_rate: float = 0.1
    # The least clade posterior a call may have; a less certain call steps up the tree.
    # Chosen on half of AADR v66.p1 (5,476 men), where 0.8 would have cost another 0.8
    # points of exact calls for 0.22 points of wrong lineages. On the other half (5,517
    # men) 0.7 cut wrong lineages from 2.85% to 2.10% and exact calls from 33.6% to 32.6%.
    min_posterior: float = 0.7
    # Heuristic ancient mode: the branch contradiction test
    branch_p_value: float = 0.001
    branch_error_rate: float = 0.05
    # BAM pileup
    # A site needs this many reads, not min_depth, in a file where at least this share of
    # the tree's sites with any read have min_depth or more. Tested on thinned copies of
    # 200 public 30x genomes (issue 12, METHOD_LOG entries 6 and 8)
    bam_min_depth: int = 3
    bam_min_share: float = 0.5
    min_base_quality: int = 20
    min_mapping_quality: int = 20

    def filters(self, ancient: bool) -> tuple[int, int]:
        """The default (min_depth, min_quality) with or without ancient mode.

        Without it, a VCF call that has both a depth and a genotype quality may use
        paired_min_depth and paired_min_quality instead (see HaplogroupClassifier).
        """
        if ancient:
            return self.ancient_min_depth, self.ancient_min_quality
        return self.min_depth, self.min_quality


DEFAULTS = ClassifierDefaults()


def check_min_posterior(min_posterior: float) -> None:
    """Refuse a posterior floor outside 0 to 1."""
    if not 0.0 <= min_posterior <= 1.0:
        raise InputError(f"min_posterior must be between 0 and 1, got {min_posterior}")
