"""The depth and genotype-quality minimums a sample's VCF calls must meet."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass

from yallhap.config import DEFAULTS
from yallhap.vcf import Variant


def _meets(variant: Variant, min_depth: int, min_quality: int) -> bool:
    """Whether a call has these minimums, for each of the two fields it carries."""
    return (variant.depth is None or variant.depth >= min_depth) and (
        variant.quality is None or variant.quality >= min_quality
    )


def bam_well_covered(depths: Iterable[int | None]) -> bool:
    """Whether at least DEFAULTS.bam_min_share of a pileup's sites with a read are deep.

    Deep is DEFAULTS.min_depth reads or more; the depths are those before any filter.
    """
    seen = [depth for depth in depths if depth]
    deep = sum(depth >= DEFAULTS.min_depth for depth in seen)
    return bool(seen) and deep >= DEFAULTS.bam_min_share * len(seen)


@dataclass(frozen=True)
class CallFilter:
    """
    The minimums, and whether a call with both a depth and a GQ may miss them.

    With loose_if_paired it may (down to DEFAULTS.paired_min_depth and
    paired_min_quality), but only in a sample where at least DEFAULTS.paired_min_share of
    such calls meet them. Otherwise a woman's few stray reads, or a file that gives a GQ
    only to its ALT calls, could make a call.

    With loose_if_well_covered a BAM site needs DEFAULTS.bam_min_depth reads, not
    min_depth, in a well-covered file (bam_well_covered).
    """

    min_depth: int
    min_quality: int
    loose_if_paired: bool
    loose_if_well_covered: bool = False

    def bam_min_depth(self, depths: Iterable[int | None]) -> int:
        """The reads a BAM site needs, given the depth of each of the file's sites."""
        if self.loose_if_well_covered and bam_well_covered(depths):
            return DEFAULTS.bam_min_depth
        return self.min_depth

    def bam_deep(self, table: Sequence[Variant], sites: Iterable[int]) -> Iterator[bool]:
        """For each call of a table, whether it has the reads this BAM's sites need.

        `sites` gives the table number of the call at each of the file's sites: the table
        also holds the calls of other files, which say nothing about this one.
        """
        least = self.bam_min_depth(table[number].depth for number in sites)
        return (v.depth is None or v.depth >= least for v in table)

    def may_pass(self, variant: Variant) -> bool:
        """Whether a call can be used, before its sample is judged as a whole."""
        if not variant.is_snp:
            return False
        if self.loose_if_paired and variant.depth is not None and variant.quality is not None:
            return _meets(variant, DEFAULTS.paired_min_depth, DEFAULTS.paired_min_quality)
        return _meets(variant, self.min_depth, self.min_quality)

    def keep(self, variants: dict[int, Variant]) -> dict[int, Variant]:
        """The calls one sample's classification uses, of all its calls by position."""
        kept = {pos: v for pos, v in variants.items() if self.may_pass(v)}
        if not self.loose_if_paired:
            return kept
        strict = {pos: v for pos, v in kept.items() if _meets(v, self.min_depth, self.min_quality)}

        def paired(calls: dict[int, Variant]) -> int:
            return sum(
                v.depth is not None and v.quality is not None and v.called_allele is not None
                for v in calls.values()
            )

        return kept if paired(strict) >= DEFAULTS.paired_min_share * paired(kept) else strict
