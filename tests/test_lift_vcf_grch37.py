"""
Tests for scripts/lift_vcf_grch37.py: a GRCh38 chrY VCF, lifted for yhaplo.
"""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "lift_vcf_grch37.py"


def _load():
    spec = importlib.util.spec_from_file_location("lift_vcf_grch37", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _chain(path: Path) -> Path:
    # chrY 1-500 (GRCh38) -> Y 101-600; 500-1000 not covered
    path.write_text(
        "chain 1000 chrY 1000 + 0 500 chrY 1000 + 100 600 1\n500\n\n",
    )
    return path


def _vcf(path: Path) -> Path:
    rows = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=1000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC",
        "chrY\t20\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0:20\t1/1:30\t./.:.",
        "chrY\t10\t.\tC\tT\t.\tPASS\t.\tGT:DP\t0/1:9\t1:12\t0:15",
        "chrY\t700\t.\tG\tA\t.\tPASS\t.\tGT:DP\t1:20\t1:20\t1:20",
    ]
    path.write_text("\n".join(rows) + "\n")
    return path


def _records(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt") as f:
        return [line.rstrip("\n").split("\t") for line in f if not line.startswith("#")]


class TestLift:
    def test_lifts_sorts_and_drops_uncovered_sites(self, tmp_path: Path) -> None:
        out = tmp_path / "out.vcf.gz"
        summary = _load().lift(_vcf(tmp_path / "in.vcf"), _chain(tmp_path / "c.chain"), out)
        records = _records(out)
        assert [(r[0], r[1]) for r in records] == [("Y", "110"), ("Y", "120")]
        assert summary == {"lifted": 2, "unmapped": 1, "ref_mismatch": 0, "not_snp": 0}

    def test_genotypes_are_haploid_and_hets_missing(self, tmp_path: Path) -> None:
        out = tmp_path / "out.vcf.gz"
        _load().lift(_vcf(tmp_path / "in.vcf"), _chain(tmp_path / "c.chain"), out)
        by_pos = {r[1]: r[8:] for r in _records(out)}
        assert by_pos["110"] == ["GT", ".", "1", "0"]
        assert by_pos["120"] == ["GT", "0", "1", "."]

    def test_drops_sites_whose_ref_differs_from_the_fasta(self, tmp_path: Path) -> None:
        fasta = tmp_path / "y.fa"
        seq = ["N"] * 700
        seq[109] = "C"  # GRCh37 Y:110 matches; Y:120 is N, so mismatches
        fasta.write_text(">Y\n" + "".join(seq) + "\n")
        out = tmp_path / "out.vcf.gz"
        summary = _load().lift(
            _vcf(tmp_path / "in.vcf"), _chain(tmp_path / "c.chain"), out, fasta=fasta
        )
        assert [r[1] for r in _records(out)] == ["110"]
        assert summary["ref_mismatch"] == 1

    def test_split_site_is_joined(self, tmp_path: Path) -> None:
        vcf = _vcf(tmp_path / "in.vcf")
        rows = [
            "chrY\t30\t.\tG\tC\t.\tPASS\t.\tGT:DP\t1:15\t0:15\t0/1:15",
            "chrY\t30\t.\tG\tA\t.\tPASS\t.\tGT:DP\t0:15\t1:15\t0:15",
            "chrY\t40\t.\tG\tC\t.\tPASS\t.\tGT:DP\t1:15\t0:15\t.:.",
            "chrY\t40\t.\tG\tA\t.\tPASS\t.\tGT:DP\t1:15\t0:15\t0:15",
            "chrY\t50\t.\tG\tC\t.\tPASS\t.\tGT:DP\t1:15\t0:15\t0:15",
            "chrY\t50\t.\tG\tGA\t.\tPASS\t.\tGT:DP\t0:15\t1:15\t0:15",
        ]
        vcf.write_text(vcf.read_text() + "\n".join(rows) + "\n")
        out = tmp_path / "out.vcf.gz"
        _load().lift(vcf, _chain(tmp_path / "c.chain"), out)
        records = [(r[1], r[3], r[4], r[9:]) for r in _records(out)][-3:]
        assert records == [
            ("130", "G", "C,A", ["1", "2", "."]),
            ("140", "G", "C,A", [".", "0", "0"]),
            ("150", "G", "C", ["1", "0", "0"]),  # an insertion's 0 would overwrite the 1
        ]
