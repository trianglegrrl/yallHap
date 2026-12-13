"""
VCF file parsing for Y-chromosome variants.

Extracts Y-chromosome variants from VCF files with support for
both single-sample and multi-sample VCFs.
"""

from __future__ import annotations

from collections.abc import Collection, Iterator
from dataclasses import dataclass
from pathlib import Path
from types import TracebackType

import pysam

from yallhap.bgzf import require_complete
from yallhap.errors import InputError, parsing

# Y contig names, in order of preference; the VCF and BAM readers both pick by this order
Y_CONTIG_NAMES = ("chrY", "Y", "chry", "y", "24")


@dataclass
class Variant:
    """
    A variant call from a VCF file.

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
            with parsing():
                variant = self._record_to_variant(record)
            if variant:
                yield variant

    def iter_sample_variants(
        self, samples: list[str], positions: Collection[int] | None = None
    ) -> Iterator[dict[str, Variant]]:
        """
        Iterate over Y chromosome records, converting each for several samples.

        Args:
            samples: Sample names to extract (each must be in the VCF)
            positions: If given, skip every record at another position before converting it

        Yields:
            Dict of sample name -> Variant for each record
        """
        if self._vcf is None:
            raise RuntimeError("VCF not opened")
        if self._y_chrom is None:
            raise RuntimeError("Y chromosome not detected")

        missing = [s for s in samples if s not in self.samples]
        if missing:
            raise InputError(f"Sample {missing[0]} not found in VCF")

        self._decode_only(samples)
        for record in self._records():
            if positions is not None and record.pos not in positions:
                continue
            by_sample: dict[str, Variant] = {}
            for name in samples:
                with parsing():
                    variant = record_to_variant(record, name)
                if variant is not None:
                    by_sample[name] = variant
            if by_sample:
                yield by_sample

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

        for record in self._records(position - 1, position):
            if record.pos == position:
                with parsing():
                    return self._record_to_variant(record)
        return None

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
    # Skip records with no reference allele (malformed VCF)
    if record.ref is None:
        return None

    sample_data = record.samples[sample]

    # Extract allele depths (handle scalar or tuple); any missing value ("." in
    # gnomAD reference blocks) makes the depths unknown
    ad = sample_data.get("AD")
    if ad is None:
        allele_depth = None
    elif isinstance(ad, int):
        allele_depth = (ad,)
    else:
        allele_depth = None if any(d is None for d in ad) else tuple(ad)

    called = sorted({a for a in (sample_data.get("GT") or ()) if a is not None})
    heterozygous = len(called) > 1
    if heterozygous:
        genotype = _resolve_heterozygous(called, allele_depth)
    else:
        genotype = called[0] if called else None

    return Variant(
        chrom="Y",  # Normalize
        position=record.pos,
        ref=record.ref,
        alt=tuple(str(a) for a in record.alts) if record.alts else (),
        genotype=genotype,
        depth=sample_data.get("DP"),
        quality=sample_data.get("GQ"),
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
