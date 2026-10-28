"""
Tests for reading PACKEDANCESTRYMAP genotypes and writing haploid chrY VCFs (C1, O1).

Layout (AdmixTools): records of max(48, ceil(n/4)) bytes; the first is a
"GENO <samples> <snps> <hashes>" header; each SNP is then one record of
2-bit values, the first sample in the high bits; a value counts copies of
the .snp file's first allele, and 3 is missing.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from yallhap.eigenstrat import (
    PackedGeno,
    TransposedGeno,
    dataset_file,
    open_geno,
    read_ind,
    read_snp,
    write_haploid_vcf,
)


def _pack(values: list[int], record: int) -> bytes:
    out = bytearray(record)
    for i, v in enumerate(values):
        out[i // 4] |= v << (6 - 2 * (i % 4))
    return bytes(out)


def _dataset(tmp_path: Path, genotypes: list[list[int]], transposed: bool = False) -> Path:
    """Write prefix.{ind,snp,geno} with 5 samples and one SNP per row of `genotypes`."""
    prefix = tmp_path / "v66.p1_1240K.PUB"  # AADR-style prefix with dots
    samples = [
        ("m1", "M", "G1"),
        ("m2", "M", "G1"),
        ("f1", "F", "G2"),
        ("m3", "M", "G2"),
        ("u", "U", "G3"),
    ]
    dataset_file(prefix, ".ind").write_text("".join(f"{a} {b} {c}\n" for a, b, c in samples))
    snps = [("rsA", "24", 100, "C", "T"), ("rsB", "24", 200, "G", "A"), ("rsX", "1", 5, "A", "G")]
    dataset_file(prefix, ".snp").write_text(
        "".join(f"{n} {c} 0.0 {p} {a1} {a2}\n" for n, c, p, a1, a2 in snps[: len(genotypes)])
    )
    if transposed:
        # TGENO (AADR v66+): 48-byte header, then one record per sample
        record = -(-len(genotypes) // 4)
        header = f"TGENO {len(samples)} {len(genotypes)} 0 0".encode().ljust(48, b"\0")
        by_sample = [[row[i] for row in genotypes] for i in range(len(samples))]
        body = b"".join(_pack(g, record) for g in by_sample)
    else:
        record = max(48, -(-len(samples) // 4))
        header = f"GENO {len(samples)} {len(genotypes)} 0 0".encode().ljust(record, b"\0")
        body = b"".join(_pack(g, record) for g in genotypes)
    dataset_file(prefix, ".geno").write_bytes(header + body)
    return prefix


class TestRead:
    def test_samples_and_sites(self, tmp_path: Path) -> None:
        prefix = _dataset(tmp_path, [[2, 0, 3, 1, 2]])

        assert [s.id for s in read_ind(dataset_file(prefix, ".ind"))] == [
            "m1",
            "m2",
            "f1",
            "m3",
            "u",
        ]
        site = read_snp(dataset_file(prefix, ".snp"))[0]
        assert (site.name, site.chrom, site.position, site.allele1, site.allele2) == (
            "rsA",
            "24",
            100,
            "C",
            "T",
        )

    def test_values_in_sample_order_with_records_padded_to_48_bytes(self, tmp_path: Path) -> None:
        prefix = _dataset(tmp_path, [[2, 0, 3, 1, 2], [0, 2, 2, 3, 0]])

        geno = PackedGeno(dataset_file(prefix, ".geno"), n_samples=5, n_snps=2)

        assert geno.record_length == 48
        assert geno.values(0) == [2, 0, 3, 1, 2]
        assert geno.values(1) == [0, 2, 2, 3, 0]

    def test_header_must_match_the_ind_and_snp_files(self, tmp_path: Path) -> None:
        prefix = _dataset(tmp_path, [[2, 0, 3, 1, 2]])

        with pytest.raises(ValueError, match="header"):
            PackedGeno(dataset_file(prefix, ".geno"), n_samples=6, n_snps=1)

    def test_transposed_layout_reads_the_same_values(self, tmp_path: Path) -> None:
        rows = [[2, 0, 3, 1, 2], [0, 2, 2, 3, 0]]
        prefix = _dataset(tmp_path, rows, transposed=True)

        geno = open_geno(dataset_file(prefix, ".geno"), n_samples=5, n_snps=2)

        assert isinstance(geno, TransposedGeno)
        assert geno.matrix([0, 1, 3], [0, 1]).tolist() == [[2, 0, 1], [0, 2, 3]]

    def test_transposed_size_is_checked(self, tmp_path: Path) -> None:
        prefix = _dataset(tmp_path, [[2, 0, 3, 1, 2]], transposed=True)
        with open(dataset_file(prefix, ".geno"), "ab") as f:
            f.write(b"\0")

        with pytest.raises(ValueError, match="bytes"):
            open_geno(dataset_file(prefix, ".geno"), n_samples=5, n_snps=1)


class TestHaploidVcf:
    @pytest.mark.parametrize("transposed", [False, True])
    def test_chrY_of_chosen_men_as_haploid_calls(self, tmp_path: Path, transposed: bool) -> None:
        rows = [[2, 0, 3, 1, 2], [0, 2, 2, 3, 0], [2, 2, 2, 2, 2]]
        prefix = _dataset(tmp_path, rows, transposed=transposed)
        out = tmp_path / "y.vcf.gz"

        written = write_haploid_vcf(prefix, out, samples=["m1", "m2", "m3"])

        assert written == 2  # chromosome 1 is skipped
        with gzip.open(out, "rt") as f:
            lines = [line.rstrip("\n").split("\t") for line in f if not line.startswith("##")]
        assert lines[0][9:] == ["m1", "m2", "m3"]
        # value 2 = two copies of allele1 = REF; 0 = ALT; het or missing = "."
        assert lines[1][:5] == ["Y", "100", "rsA", "C", "T"]
        assert lines[1][9:] == ["0", "1", "."]
        assert lines[2][9:] == ["1", "0", "."]
