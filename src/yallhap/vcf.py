"""
VCF file parsing for Y-chromosome variants.

Extracts Y-chromosome variants from VCF files with support for
both single-sample and multi-sample VCFs.
"""

from __future__ import annotations

from collections.abc import Collection, Iterable, Iterator
from dataclasses import dataclass, replace
from pathlib import Path
from types import TracebackType

import pysam

from yallhap._slotted import SlottedState
from yallhap.bgzf import require_complete
from yallhap.errors import InputError, parsing

# Y contig names, in order of preference; the VCF and BAM readers both pick by this order
Y_CONTIG_NAMES = ("chrY", "Y", "chry", "y", "24")


@dataclass(slots=True, frozen=True)
class Variant(SlottedState):
    """
    A variant call from a VCF file. Frozen: readers share one Variant among the
    samples with the same call at a site.

    Attributes:
        chrom: Chromosome (normalized to 'Y')
        position: 1-based genomic position
        ref: Reference allele
        alt: Alternative allele(s)
        genotype: Called genotype (0=ref, 1=alt, None=missing)
        depth: Read depth (DP)
        quality: Genotype quality (GQ)
        allele_depth: Per-allele depth (AD)
        heterozygous: GT listed two different alleles (a red flag on chrY)
    """

    chrom: str
    position: int
    ref: str
    alt: tuple[str, ...]
    genotype: int | None = None
    depth: int | None = None
    quality: int | None = None
    allele_depth: tuple[int, ...] | None = None
    heterozygous: bool = False

    # @dataclass gives a frozen slotted class pickle methods of its own unless the
    # class body defines them, so SlottedState's are named here: pickles made before
    # 2.2 still load
    __getstate__ = SlottedState.__getstate__
    __setstate__ = SlottedState.__setstate__

    @property
    def called_allele(self) -> str | None:
        """Return the called allele based on genotype."""
        if self.genotype is None:
            return None
        if self.genotype == 0:
            return self.ref
        if self.genotype > 0 and self.genotype <= len(self.alt):
            return self.alt[self.genotype - 1]
        return None

    @property
    def is_snp(self) -> bool:
        """Check if variant is a SNP (not indel)."""
        if len(self.ref) != 1:
            return False
        return all(len(a) == 1 for a in self.alt)

    @property
    def total_allelic_depth(self) -> int | None:
        """Return total read depth from allelic depths (sum of AD field)."""
        if self.allele_depth is None:
            return None
        return sum(self.allele_depth)

    @property
    def support_ratio(self) -> float | None:
        """
        Calculate the fraction of reads supporting the called allele.

        Returns:
            Ratio of reads supporting the called genotype (0.0-1.0),
            or None if AD is missing, genotype is missing, or total depth is 0.
        """
        if self.allele_depth is None:
            return None
        if self.genotype is None:
            return None

        total = sum(self.allele_depth)
        if total == 0:
            return None

        # Get depth for the called allele
        # genotype 0 = ref (index 0), genotype 1 = first alt (index 1), etc.
        if self.genotype < len(self.allele_depth):
            called_depth = self.allele_depth[self.genotype]
            return called_depth / total

        return None

    @property
    def is_ambiguous(self) -> bool:
        """
        Check if variant call is ambiguous due to low read support.

        A call is ambiguous if the support ratio is below 0.7 (70%).
        Missing AD data is NOT considered ambiguous (we just don't know).

        Returns:
            True if support ratio is < 0.7, False otherwise
        """
        ratio = self.support_ratio
        if ratio is None:
            # Can't determine ambiguity without AD data
            return False
        return ratio < 0.7


class VCFReader:
    """
    Reader for Y-chromosome variants from VCF files.

    Handles both single-sample and multi-sample VCFs,
    with automatic detection of Y chromosome naming convention.
    """

    def __init__(self, path: Path | str, sample: str | None = None):
        """
        Initialize VCF reader.

        Args:
            path: Path to VCF file (can be gzipped, must be indexed)
            sample: Sample name for multi-sample VCF (uses first if None)
        """
        self.path = Path(path)
        self._vcf: pysam.VariantFile | None = None
        self._sample: str | None = sample
        self._y_chrom: str | None = None
        self._all_samples: list[str] = []

    def __enter__(self) -> VCFReader:
        require_complete(self.path)
        with parsing():
            self._vcf = pysam.VariantFile(str(self.path))
        if self._vcf.index is None:
            self._vcf.close()
            raise InputError(
                f"{self.path} has no index (.tbi or .csi). Compress it with bgzip if "
                f"needed, then index it: tabix -p vcf {self.path}"
            )
        self._detect_y_chrom()
        self._resolve_sample()
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        if self._vcf:
            self._vcf.close()

    def _detect_y_chrom(self) -> None:
        """Detect Y chromosome naming convention in VCF."""
        if self._vcf is None:
            raise RuntimeError("VCF not opened")

        contigs = set(self._vcf.header.contigs.keys())
        for name in Y_CONTIG_NAMES:
            if name in contigs:
                self._y_chrom = name
                return

        raise InputError(f"No Y chromosome found in VCF. Contigs: {contigs}")

    def _resolve_sample(self) -> None:
        """Resolve sample name for variant extraction."""
        if self._vcf is None:
            raise RuntimeError("VCF not opened")

        samples = list(self._vcf.header.samples)
        self._all_samples = samples
        if not samples:
            raise InputError("No samples found in VCF")

        if self._sample is None:
            self._sample = samples[0]
        elif self._sample not in samples:
            raise InputError(f"Sample '{self._sample}' not found. Available: {samples}")

    @property
    def sample(self) -> str:
        """Return the sample name being read."""
        if self._sample is None:
            raise RuntimeError("Sample not resolved (call __enter__ first)")
        return self._sample

    @property
    def y_contig_length(self) -> int | None:
        """Length of the chrY contig declared in the header, if any."""
        if self._vcf is None or self._y_chrom is None:
            raise RuntimeError("VCF not opened")
        length = self._vcf.header.contigs[self._y_chrom].length
        return int(length) if length else None

    @property
    def header(self) -> pysam.VariantHeader:
        """The open file's header."""
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        return self._vcf.header

    @property
    def is_text(self) -> bool:
        """Whether the file is a VCF rather than a BCF."""
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        return bool(self._vcf.is_vcf)

    @property
    def y_chrom(self) -> str:
        """The Y chromosome's name in this file."""
        if self._y_chrom is None:
            raise RuntimeError("Y chromosome not detected")
        return self._y_chrom

    @property
    def samples(self) -> list[str]:
        """Return all sample names in VCF."""
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        return list(self._all_samples)

    def _decode_only(self, names: list[str]) -> None:
        """Have htslib decode just these samples' columns, once, before any record is read."""
        if self._vcf is not None and len(self._vcf.header.samples) > len(names):
            self._vcf.subset_samples(names)

    def iter_variants(self, positions: Collection[int] | None = None) -> Iterator[Variant]:
        """
        Iterate over Y chromosome variants.

        Args:
            positions: If given, skip every record at another position before converting it

        Yields:
            Variant objects for each Y chromosome variant
        """
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        if self._y_chrom is None:
            raise RuntimeError("Y chromosome not detected")

        if self._sample is not None:
            self._decode_only([self._sample])
        for record in self._records():
            if positions is not None and record.pos not in positions:
                continue
            variant = self._record_to_variant(record)
            if variant:
                yield variant

    def iter_sample_variants(
        self, samples: list[str], positions: Collection[int] | None = None
    ) -> Iterator[dict[str, Variant]]:
        """
        Iterate over Y chromosome records, converting each for several samples.

        Samples with the same call at a record share one Variant (see iter_sample_calls).

        Args:
            samples: Sample names to extract (each must be in the VCF)
            positions: If given, skip every record at another position before converting it

        Yields:
            Dict of sample name -> Variant for each record
        """
        for groups in self.iter_sample_calls(samples, positions):
            by_sample = {name: variant for variant, names in groups for name in names}
            if by_sample:
                yield by_sample

    def iter_sample_calls(
        self, samples: list[str], positions: Collection[int] | None = None
    ) -> Iterator[list[tuple[Variant, list[str]]]]:
        """
        Iterate over Y chromosome records as each distinct call and the samples that have it.

        A record is converted once for all samples: one Variant per distinct set of
        GT, AD, DP and GQ values, shared by every sample with those values, so the cost
        and memory of a record go with its distinct calls rather than its samples. The
        Variants are shared: treat them as read-only.

        Args:
            samples: Sample names to extract (each must be in the VCF)
            positions: If given, skip every record at another position before converting it

        Yields:
            For each converted record, [(Variant, names of the samples with that call)]
        """
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        if self._y_chrom is None:
            raise RuntimeError("Y chromosome not detected")

        known = set(self.samples)
        missing = [s for s in samples if s not in known]
        if missing:
            raise InputError(f"Sample {missing[0]} not found in VCF")

        self._decode_only(samples)
        for record in self._records():
            if positions is not None and record.pos not in positions:
                continue
            groups = record_calls(record, samples)
            if groups:
                yield groups

    def iter_variants_at_positions(self, positions: set[int]) -> Iterator[Variant]:
        """
        Iterate over variants at specific positions.

        Args:
            positions: Set of positions to extract

        Yields:
            Variant objects at specified positions
        """
        for variant in self.iter_variants():
            if variant.position in positions:
                yield variant

    def _record_to_variant(self, record: pysam.VariantRecord) -> Variant | None:
        """Convert pysam record to Variant object."""
        if self._sample is None:
            return None
        return record_to_variant(record, self._sample)

    def get_variant_at_position(self, position: int) -> Variant | None:
        """
        Get variant at specific position.

        Args:
            position: 1-based genomic position

        Returns:
            Variant at position or None if not found
        """
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        if self._y_chrom is None:
            raise RuntimeError("Y chromosome not detected")

        records = [r for r in self._records(position - 1, position) if r.pos == position]
        variants = [v for r in records if (v := self._record_to_variant(r)) is not None]
        if len(variants) > 1:
            return merge_split_records(variants) or variants[0]
        return variants[0] if variants else None

    def _records(
        self, start: int | None = None, stop: int | None = None
    ) -> Iterator[pysam.VariantRecord]:
        """The chrY records (from start to stop, if given); a malformed one raises InputError."""
        if self._vcf is None or self._y_chrom is None:
            raise RuntimeError("VCF not opened")
        with parsing():
            yield from self._vcf.fetch(self._y_chrom, start, stop)


def record_to_variant(record: pysam.VariantRecord, sample: str) -> Variant | None:
    """Convert one sample's call in a pysam record to a Variant."""
    groups = record_calls(record, [sample])
    return groups[0][0] if groups else None


def record_calls(
    record: pysam.VariantRecord, samples: list[str]
) -> list[tuple[Variant, list[str]]]:
    """
    Convert several samples' calls in a pysam record: each distinct call once.

    Returns [(Variant, the samples with that call)], in order of each call's first
    sample; empty for a record with no reference allele (malformed VCF). A sample's
    Variant is the one it would get alone: it depends only on the record and the
    sample's GT, AD, DP and GQ values.
    """
    # Skip records with no reference allele (malformed VCF)
    if record.ref is None:
        return []
    # A field the record doesn't carry is None for every sample, as sample.get() gives
    fmt = record.format
    has_gt, has_ad, has_dp, has_gq = ("GT" in fmt, "AD" in fmt, "DP" in fmt, "GQ" in fmt)
    data = record.samples
    by_values: dict[tuple[object, ...], tuple[Variant, list[str]]] = {}
    shared: tuple[int, str, tuple[str, ...]] | None = None
    for name in samples:
        sample_data = data[name]
        values = (
            sample_data.get("GT") if has_gt else None,
            sample_data.get("AD") if has_ad else None,
            sample_data.get("DP") if has_dp else None,
            sample_data.get("GQ") if has_gq else None,
        )
        group = by_values.get(values)
        if group is None:
            if shared is None:
                alts = tuple(str(a) for a in record.alts) if record.alts else ()
                shared = (record.pos, record.ref, alts)
            group = by_values[values] = (_variant(*shared, *values), [])
        group[1].append(name)
    return list(by_values.values())


def _variant(
    position: int,
    ref: str,
    alts: tuple[str, ...],
    gt: tuple[int | None, ...] | None,
    ad: int | tuple[int | None, ...] | None,
    depth: int | None,
    quality: int | None,
) -> Variant:
    """A sample's Variant from its record's alleles and its GT, AD, DP and GQ values."""
    # Extract allele depths (handle scalar or tuple); any missing value ("." in
    # gnomAD reference blocks) makes the depths unknown
    allele_depth: tuple[int, ...] | None
    if ad is None:
        allele_depth = None
    elif isinstance(ad, int):
        allele_depth = (ad,)
    else:
        allele_depth = None if any(d is None for d in ad) else tuple(ad)  # type: ignore[arg-type]

    called = sorted({a for a in (gt or ()) if a is not None})
    heterozygous = len(called) > 1
    if heterozygous:
        genotype = _resolve_heterozygous(called, allele_depth)
    else:
        genotype = called[0] if called else None

    return Variant(
        chrom="Y",  # Normalize
        position=position,
        ref=ref,
        alt=alts,
        genotype=genotype,
        depth=depth,
        quality=quality,
        allele_depth=allele_depth,
        heterozygous=heterozygous,
    )


# A het call on haploid chrY is resolved only when one allele has this share of reads
HET_MAJORITY = 0.7


def _resolve_heterozygous(alleles: list[int], allele_depth: tuple[int, ...] | None) -> int | None:
    """Pick the allele holding a clear majority of reads, or None if there is none."""
    if allele_depth is None or any(a >= len(allele_depth) for a in alleles):
        return None
    depths = {a: allele_depth[a] or 0 for a in alleles}
    total = sum(depths.values())
    if total == 0:
        return None
    best = max(depths, key=lambda a: depths[a])
    return best if depths[best] / total >= HET_MAJORITY else None


def merge_split_records(records: Iterable[Variant]) -> Variant | None:
    """
    One sample's call at a position whose alleles are split over several records.

    gnomAD and `bcftools norm -m -` write one record per ALT, and a carrier of one ALT
    reads as genotype 0 on the others: "not this allele", not "the reference". So an ALT
    call wins, then an unresolved one (heterozygous, or withheld although reads show the
    ALT), then a reference call, then a missing one. The result is the record an unsplit
    file would hold: every ALT with its reads, and the lowest depth and quality among the
    records that make the call. Two different ALT calls are resolved like a heterozygous
    call. Only SNP records count, and their order doesn't matter.

    Returns None if no record is a SNP.
    """
    snps = [record for record in records if record.is_snp]
    if len(snps) < 2:
        return snps[0] if snps else None
    rank = max(map(_evidence_rank, snps))
    callers = [record for record in snps if _evidence_rank(record) == rank]
    depths = _joined_depths(snps) if all(_has_depths(r) for r in callers) else None
    # Records without read counts add no ALT to a site whose call has them
    alts = tuple(depths)[1:] if depths else tuple(sorted({a for r in snps for a in r.alt}))
    allele_depth = tuple(depths.values()) if depths else None
    called = sorted({alts.index(str(r.called_allele)) + 1 for r in callers if r.genotype})
    genotype: int | None = called[0] if called else callers[0].genotype
    if len(called) > 1:
        genotype = _resolve_heterozygous(called, allele_depth)
    return replace(
        callers[0],
        alt=alts,
        genotype=genotype,
        depth=min((r.depth for r in callers if r.depth is not None), default=None),
        quality=min((r.quality for r in callers if r.quality is not None), default=None),
        allele_depth=allele_depth,
        heterozygous=len(called) > 1 or any(r.heterozygous for r in callers),
    )


def _has_depths(variant: Variant) -> bool:
    """Whether a record gives a read count for each of its alleles."""
    return variant.allele_depth is not None and len(variant.allele_depth) == len(variant.alt) + 1


def _joined_depths(records: list[Variant]) -> dict[str, int]:
    """
    Reads per allele over a site's split records, the reference first.

    Some splitters add the other ALTs' reads to a record's reference count (gnomAD), so
    the lowest reference count is the one nearest the unsplit record's.
    """
    usable = [r for r in records if _has_depths(r)]
    reads: dict[str, int] = {}
    for record in usable:
        for alt, count in zip(record.alt, (record.allele_depth or ())[1:], strict=True):
            reads[alt] = max(count, reads.get(alt, 0))
    reference = min((r.allele_depth or (0,))[0] for r in usable)
    return {usable[0].ref: reference} | {alt: reads[alt] for alt in sorted(reads)}


def _evidence_rank(variant: Variant) -> int:
    """
    How much a split record says about the site: ALT 3, unresolved 2, reference 1, missing 0.

    A caller can withhold a genotype whose reads show the ALT (gnomAD writes "./." with
    reads 3,15). That is unresolved too: another record's reference call can't settle it.
    """
    if variant.genotype is None:
        alt_reads = any((variant.allele_depth or ())[1:])
        return 2 if variant.heterozygous or alt_reads else 0
    return 3 if variant.genotype > 0 else 1


def read_vcf(path: Path | str, sample: str | None = None) -> list[Variant]:
    """
    Convenience function to read all Y variants from VCF.

    Args:
        path: Path to VCF file
        sample: Sample name (optional)

    Returns:
        List of all Y chromosome variants
    """
    with VCFReader(path, sample) as reader:
        return list(reader.iter_variants())
