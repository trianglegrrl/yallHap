"""
When heuristic --ancient counts a derived call that deamination could have produced.

Ancient mode sets aside a derived T or A at a C>T or G>A site, because a damaged
ancestral C or G reads the same. That loses real calls on every branch. Two rules
win some of them back, in order:

1. Read counts (BAM input, or a VCF whose AD lists both alleles): the call is
   decided by its reads alone. It counts when at least ANCIENT_MIN_UNANIMOUS_READS
   reads show the derived allele and none the ancestral; damage would have to hit
   every read at the site to fake that. Otherwise, a single-read call included, it
   stays set aside.
2. Without read counts, the sample decides. The damage-like rate is taken on the
   branches with no counted derived call and at least one ancestral call that is
   not a miss. A hit is a derived call there set aside for want of read counts; a
   miss is an ancestral call there, without read counts, at a C>T or G>A site. If
   the rate is clearly below ANCIENT_LOW_DAMAGE_RATE (one-sided binomial,
   P < ANCIENT_LOW_DAMAGE_P), every such call counts.

Otherwise the call stays set aside. The thresholds were chosen on simulations of
scratch code (task H1b), to be measured again at the regeneration; the read rule
only in a read-level simulation whose errors hit whole sites.
"""

from __future__ import annotations

from typing import Final, Literal

from yallhap.snps import SNP
from yallhap.tolerance import binomial_tail
from yallhap.vcf import Variant

# Reads showing the derived allele, with none showing the ancestral, that vouch for a call
ANCIENT_MIN_UNANIMOUS_READS = 2
# A sample's damage-like rate must be clearly below this for its calls to count
ANCIENT_LOW_DAMAGE_RATE = 0.03
# ...at this one-sided significance
ANCIENT_LOW_DAMAGE_P = 0.01

# What the filter does with a call: count it, set it aside, or leave it to the sample
Verdict = Literal["count", "set_aside", "sample_decides"]
COUNT: Final = "count"
SET_ASIDE: Final = "set_aside"
SAMPLE_DECIDES: Final = "sample_decides"


def read_support(snp: SNP, variant: Variant) -> tuple[int, int] | None:
    """
    (derived reads, ancestral reads) at a site, or None when the call carries no
    usable read counts: no AD, an AD that can't be split by allele, an empty AD,
    or a record that doesn't list both of the site's alleles.
    """
    ad = variant.allele_depth
    if ad is None:
        return None
    alleles = (variant.ref, *variant.alt)
    if len(ad) != len(alleles) or sum(ad) <= 0:
        return None
    if snp.derived not in alleles or snp.ancestral not in alleles:
        return None
    return ad[alleles.index(snp.derived)], ad[alleles.index(snp.ancestral)]


def reads_vouch(derived_reads: int, ancestral_reads: int) -> bool:
    """Whether a damage-like derived call's reads show it is real."""
    return derived_reads >= ANCIENT_MIN_UNANIMOUS_READS and ancestral_reads == 0


def damage_rate_is_low(damage_like: int, exposed: int) -> bool:
    """
    Whether `damage_like` derived calls out of `exposed` sites damage could have
    faked show a rate clearly below ANCIENT_LOW_DAMAGE_RATE.
    """
    if exposed <= 0:
        return False
    at_most = 1.0 - binomial_tail(damage_like + 1, exposed, ANCIENT_LOW_DAMAGE_RATE)
    return at_most < ANCIENT_LOW_DAMAGE_P
