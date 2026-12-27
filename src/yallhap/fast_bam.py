"""
Read counts at the tree's sites, from a BAM, by the samtools mpileup built into pysam.

It is the pileup BAMReader.pileup_at_positions walks through in Python, with the same
filters (mapping and base quality, duplicates, unpaired mates, overlapping mates, depth
8,000, no base alignment quality), so the counts are the same up to that depth.

Past it they can differ, with more reads counted here. Where 18,000 reads start at one
place and half of them end before the site, the Python walk counts 4,000 reads at the site
and mpileup 8,000.

Threads past the first decompress the BAM while the first piles it up, which is most of
the time a large BAM takes. The pileup is the same with any number of them.
"""

from __future__ import annotations

import tempfile
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pysam

from yallhap.bam import BAMReader, call_haploid_allele
from yallhap.calls import NO_CALL, CallTable
from yallhap.errors import InputError
from yallhap.site_index import Array, SiteIndex
from yallhap.vcf import Variant

# The most threads that decompress one BAM: 4 took a 372 MB BAM's pileup from 8.3 s to
# 3.7 s, and more were not measured
MAX_DECOMPRESSION_THREADS = 4

# Leave insertions, deletions and read ends out of the bases column (given twice, the
# first two also leave out their lengths), so it holds one character per read
_BASES_ONLY = (
    *("--no-output-ins", "--no-output-ins"),
    *("--no-output-del", "--no-output-del"),
    "--no-output-ends",
)


def _pileup(reader: BAMReader, positions: Sequence[int], folder: Path, threads: int = 1) -> Path:
    """Write the pileup at `positions` as text; its path. Threads past the first decompress."""
    sites, out = folder / "sites.bed", folder / "pileup.txt"
    chrom = reader.y_chrom
    sites.write_text("".join(f"{chrom}\t{p - 1}\t{p}\n" for p in positions), encoding="utf-8")
    options = ["-B", "-d", "8000", "-r", chrom, "-l", str(sites), "-o", str(out), *_BASES_ONLY]
    quality = ["-q", str(reader.min_mapping_quality), "-Q", str(reader.min_base_quality)]
    spare = min(threads - 1, MAX_DECOMPRESSION_THREADS)
    if spare > 0:
        options = ["--input-fmt-option", f"nthreads={spare}", *options]
    try:
        pysam.samtools.mpileup(*options, *quality, str(reader.path), catch_stdout=False)
    except pysam.SamtoolsError as e:
        raise InputError(f"{reader.path} can't be read: {e}") from e
    return out


def _call(table: CallTable, alleles: tuple[str, ...], bases: str) -> int:
    """The number of the call the reads at a site make among its alleles."""
    depths = tuple(bases.count(allele) for allele in alleles)
    genotype = call_haploid_allele(depths)
    if genotype is None:
        return NO_CALL
    return table.add(
        Variant(
            chrom="Y",
            position=0,
            ref=alleles[0],
            alt=alleles[1:],
            genotype=genotype,
            depth=sum(depths),
            allele_depth=depths,
        )
    )


def read_bam_calls(
    reader: BAMReader,
    index: SiteIndex,
    alleles: Sequence[tuple[str, ...]],
    table: CallTable,
    threads: int = 1,
) -> Array:
    """
    The call number at each position: what BAMReader.get_variants_at_snp_positions reads.

    alleles: per position, the alleles to count, ancestral first (SiteIndex.alleles).
    threads: those past the first decompress the BAM, up to MAX_DECOMPRESSION_THREADS.
    """
    numbers = np.full(len(index.positions), NO_CALL, dtype=np.int32)
    known: dict[tuple[str, ...], dict[str, int]] = {a: {} for a in set(alleles)}
    by_position = [known[a] for a in alleles]
    with tempfile.TemporaryDirectory(prefix="yallhap-") as folder:
        out = _pileup(reader, index.positions.tolist(), Path(folder), threads)
        with open(out, encoding="ascii") as lines:
            for line in lines:
                _, position, _, _, bases, _ = line.split("\t")
                row = index.at[int(position)]
                bases = bases.upper()
                calls = by_position[row]
                number = calls.get(bases)
                if number is None:
                    number = calls[bases] = _call(table, alleles[row], bases)
                numbers[row] = number
    return numbers
