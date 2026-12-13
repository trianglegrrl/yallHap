"""
Read PACKEDANCESTRYMAP and TGENO (AdmixTools) genotypes and write haploid chrY VCFs.

Both store a 2-bit value per sample and SNP, four to a byte with the first
in the high bits. A value is the number of copies of the SNP's first allele
(.snp column 5); 3 is missing.

- PACKEDANCESTRYMAP ("GENO" header): records of max(48, ceil(n_samples / 4))
  bytes; the first is the header, then one record per SNP in .snp order.
- TGENO (AADR from v66 on): a 48-byte header, then one record of
  ceil(n_snps / 4) bytes per sample in .ind order.

The header's sample and SNP counts and the file size are checked, so a
.geno that doesn't belong to its .ind and .snp files is refused. AADR's
1240K releases are on GRCh37.

A man's Y is haploid, so in the VCF a value of 2 is the first allele (REF),
0 the second (ALT), and 1 (a heterozygous call, an artefact on Y) or missing
is ".". Pseudo-haploid ancient samples only ever have 0 or 2.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from yallhap.errors import InputError

try:
    import numpy as np
except ImportError as e:  # numpy is not a dependency of the classifier itself
    raise ImportError(
        "yallhap.eigenstrat needs numpy. Install it with: pip install 'yallhap[analysis]'"
    ) from e

# GRCh37 chrY, the build of AADR's 1240K and 2M releases
GRCH37_CHRY_LENGTH = 59373566
_Y_CHROMOSOMES = {"24", "Y", "chrY"}
# VCF GT for values 0, 1, 2, 3
_HAPLOID = np.array(["1", ".", "0", "."])


@dataclass(frozen=True)
class Sample:
    """One .ind row: ID, sex (M/F/U) and group label."""

    id: str
    sex: str
    group: str


@dataclass(frozen=True)
class Site:
    """One .snp row."""

    name: str
    chrom: str
    position: int
    allele1: str
    allele2: str


def dataset_file(prefix: Path, suffix: str) -> Path:
    """prefix + suffix; AADR prefixes contain dots ("v66.p1_1240K.aadr.patch.PUB")."""
    return prefix.with_name(prefix.name + suffix)


def read_ind(path: Path) -> list[Sample]:
    """Samples of an .ind file, in file order."""
    samples = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if parts:
                samples.append(Sample(parts[0], parts[1] if len(parts) > 1 else "U", parts[-1]))
    return samples


def read_snp(path: Path) -> list[Site]:
    """Sites of a .snp file, in file order."""
    sites = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 6:
                sites.append(Site(parts[0], parts[1], int(parts[3]), parts[4], parts[5]))
    return sites


def _unpack(record: bytes, count: int) -> np.ndarray:
    """The first `count` 2-bit values of a record, high bits first."""
    raw = np.frombuffer(record, dtype=np.uint8)
    pairs = np.stack([(raw >> 6) & 3, (raw >> 4) & 3, (raw >> 2) & 3, raw & 3], axis=1)
    return pairs.reshape(-1)[:count]


def _check(path: Path, magic: bytes, n_samples: int, n_snps: int, expected_size: int) -> None:
    with open(path, "rb") as f:
        header = f.read(48).rstrip(b"\0").split()
    counts = (int(header[1]), int(header[2])) if len(header) >= 3 else None
    if header[:1] != [magic] or counts != (n_samples, n_snps):
        raise InputError(
            f"{path}: header {b' '.join(header[:3]).decode(errors='replace')!r} doesn't "
            f"match the {n_samples} samples and {n_snps} SNPs of the .ind and .snp files"
        )
    if path.stat().st_size != expected_size:
        raise InputError(f"{path}: {path.stat().st_size} bytes, expected {expected_size}")


class PackedGeno:
    """A PACKEDANCESTRYMAP .geno file: one record per SNP."""

    def __init__(self, path: Path, n_samples: int, n_snps: int) -> None:
        self.path = path
        self.n_samples = n_samples
        self.record_length = max(48, -(-n_samples // 4))
        _check(path, b"GENO", n_samples, n_snps, (n_snps + 1) * self.record_length)

    def values(self, snp_index: int) -> list[int]:
        """The values (0, 1, 2 or 3 for missing) of one SNP for every sample."""
        return [int(v) for v in self.matrix(range(self.n_samples), [snp_index])[0]]

    def matrix(self, samples: Sequence[int], snps: Sequence[int]) -> np.ndarray:
        """Values as an array of len(snps) rows by len(samples) columns."""
        columns = np.asarray(samples, dtype=np.intp)
        rows = np.empty((len(snps), len(columns)), dtype=np.uint8)
        with open(self.path, "rb") as f:
            for row, snp in enumerate(snps):
                f.seek((snp + 1) * self.record_length)
                rows[row] = _unpack(f.read(self.record_length), self.n_samples)[columns]
        return rows


class TransposedGeno:
    """A TGENO .geno file: one record per sample."""

    HEADER_LENGTH = 48

    def __init__(self, path: Path, n_samples: int, n_snps: int) -> None:
        self.path = path
        self.n_snps = n_snps
        self.record_length = -(-n_snps // 4)
        size = self.HEADER_LENGTH + n_samples * self.record_length
        _check(path, b"TGENO", n_samples, n_snps, size)

    def matrix(self, samples: Sequence[int], snps: Sequence[int]) -> np.ndarray:
        """Values as an array of len(snps) rows by len(samples) columns."""
        rows = np.asarray(snps, dtype=np.intp)
        out = np.empty((len(rows), len(samples)), dtype=np.uint8)
        with open(self.path, "rb") as f:
            for column, sample in enumerate(samples):
                f.seek(self.HEADER_LENGTH + sample * self.record_length)
                out[:, column] = _unpack(f.read(self.record_length), self.n_snps)[rows]
        return out


def open_geno(path: Path, n_samples: int, n_snps: int) -> PackedGeno | TransposedGeno:
    """Open a .geno file in whichever packed layout its header names."""
    with open(path, "rb") as f:
        magic = f.read(5)
    if magic == b"TGENO":
        return TransposedGeno(path, n_samples, n_snps)
    return PackedGeno(path, n_samples, n_snps)


def write_haploid_vcf(
    prefix: Path,
    output: Path,
    samples: list[str] | None = None,
    contig_length: int = GRCH37_CHRY_LENGTH,
) -> int:
    """
    Write the chrY SNPs of a packed dataset as a bgzipped, indexed haploid VCF.

    Args:
        prefix: Path of the dataset without .geno/.snp/.ind
        output: VCF path ending in .vcf.gz; its .tbi index is written beside it
        samples: Sample IDs to include, in this order (default: every male)
        contig_length: chrY length of the dataset's build, for the ##contig line

    Returns:
        Number of chrY sites written
    """
    import pysam

    people = read_ind(dataset_file(prefix, ".ind"))
    sites = read_snp(dataset_file(prefix, ".snp"))
    geno = open_geno(dataset_file(prefix, ".geno"), len(people), len(sites))
    index = {p.id: i for i, p in enumerate(people)}
    chosen = samples if samples is not None else [p.id for p in people if p.sex == "M"]
    missing = [s for s in chosen if s not in index]
    if missing:
        raise InputError(f"{len(missing)} samples are not in the .ind file, e.g. {missing[0]}")
    columns = [index[s] for s in chosen]

    y_sites = sorted(
        (i for i, s in enumerate(sites) if s.chrom in _Y_CHROMOSOMES),
        key=lambda i: sites[i].position,
    )
    plain = output.with_suffix("")  # x.vcf.gz -> x.vcf; tabix_index compresses it
    values = geno.matrix(columns, y_sites)
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##source=yallhap.eigenstrat from {prefix.name}\n")
        out.write(f"##contig=<ID=Y,length={contig_length}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Haploid genotype">\n')
        out.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(chosen) + "\n"
        )
        for row, i in enumerate(y_sites):
            site = sites[i]
            calls = "\t".join(_HAPLOID[values[row]])
            out.write(
                f"Y\t{site.position}\t{site.name}\t{site.allele1}\t{site.allele2}\t.\tPASS\t.\tGT\t{calls}\n"
            )
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    return len(y_sites)
