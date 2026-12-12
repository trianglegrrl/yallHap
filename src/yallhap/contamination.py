"""
Y-chromosome contamination estimation.

A man's Y chromosome is haploid, so at every site on his own lineage's path
all reads should carry the derived allele. Reads carrying the ancestral
allele there come from sequencing error or from DNA of a man of another
lineage. Pooling the reads over those sites gives a binomial estimate of the
contaminating share, net of the error rate, with a Wilson interval.

Sites off the called path are not used: a contaminant would usually be
ancestral there too, so they carry no signal and only pull the estimate
towards zero. A contaminant from the same lineage is invisible to this
method, so the result is a lower bound on contamination by other men.

Sites high on the path (the branches near the root) are derived in most
contaminants too, so they dilute the estimate by an amount that depends on
how deep the call is. `deepest_branch_sites` picks the deepest few branches,
where a contaminant is more likely to differ, for a second estimate.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING

from yallhap.ancient import is_transversion
from yallhap.snps import SNP
from yallhap.stats import wilson_interval
from yallhap.vcf import Variant

if TYPE_CHECKING:
    from yallhap.classifier import HaplogroupClassifier

# How many of the called haplogroup's deepest branches the second estimate uses
DEEP_BRANCHES = 5


@dataclass(frozen=True)
class ContaminationResult:
    """
    Result of contamination estimation.

    Attributes:
        rate: Estimated share of reads from another lineage, or None without data
        ci_low: Lower end of the 95% interval
        ci_high: Upper end of the 95% interval
        n_sites: Lineage sites with reads that were used
        n_reads: Reads for the site's two alleles over those sites
    """

    rate: float | None
    ci_low: float | None
    ci_high: float | None
    n_sites: int
    n_reads: int


def allele_reads(variant: Variant, allele: str) -> int | None:
    """
    Reads supporting `allele` at a site, matched by allele, not by AD column.

    Returns 0 for an allele the record doesn't list and None without AD.
    """
    if variant.allele_depth is None:
        return None
    alleles = (variant.ref, *variant.alt)
    if allele not in alleles:
        return 0
    index = alleles.index(allele)
    if index >= len(variant.allele_depth):
        return None
    return variant.allele_depth[index] or 0


def deepest_branch_sites(
    classifier: HaplogroupClassifier, haplogroup: str, branches: int = DEEP_BRANCHES
) -> list[tuple[int, SNP]]:
    """
    Lineage sites of the called haplogroup's deepest `branches` branches.

    The whole path's sites minus those of the ancestor just above them.
    """
    path = classifier.tree.path_to_root(haplogroup)
    if len(path) <= branches:
        return classifier.lineage_sites(haplogroup)
    above = {pos for pos, _ in classifier.lineage_sites(path[branches])}
    return [(pos, snp) for pos, snp in classifier.lineage_sites(haplogroup) if pos not in above]


def estimate_contamination(
    variants: dict[int, Variant],
    lineage_sites: Iterable[tuple[int, SNP]],
    error_rate: float = 0.001,
    min_depth: int = 1,
    transversions_only: bool = False,
) -> ContaminationResult:
    """
    Estimate contamination from ancestral reads at the called lineage's sites.

    Args:
        variants: Position -> Variant (with AD) for the sample
        lineage_sites: (position, SNP) for every site on the called path
        error_rate: Per-read error rate subtracted from the raw ancestral share
        min_depth: Minimum reads for the two alleles to use a site
        transversions_only: Skip transitions, where damage also makes ancestral reads

    Returns:
        ContaminationResult (rate None when no site is usable)
    """
    other = total = n_sites = 0
    for pos, snp in lineage_sites:
        variant = variants.get(pos)
        if variant is None:
            continue
        if transversions_only and not is_transversion(snp.ancestral, snp.derived):
            continue
        ancestral = allele_reads(variant, snp.ancestral)
        derived = allele_reads(variant, snp.derived)
        if ancestral is None or derived is None or ancestral + derived < min_depth:
            continue
        other += ancestral
        total += ancestral + derived
        n_sites += 1

    if total == 0:
        return ContaminationResult(None, None, None, n_sites, 0)

    low, high = wilson_interval(other, total)
    return ContaminationResult(
        rate=_net_of_error(other / total, error_rate),
        ci_low=_net_of_error(low, error_rate),
        ci_high=_net_of_error(high, error_rate),
        n_sites=n_sites,
        n_reads=total,
    )


def _net_of_error(share: float, error_rate: float) -> float:
    """
    Contaminating share given the observed ancestral share.

    An ancestral read appears with probability c(1 - e) + (1 - c)e, so
    c = (share - e) / (1 - 2e), clamped to [0, 1].
    """
    return min(1.0, max(0.0, (share - error_rate) / (1 - 2 * error_rate)))
