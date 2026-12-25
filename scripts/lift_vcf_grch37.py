#!/usr/bin/env python3
"""
Lift a GRCh38 chrY VCF to GRCh37 genotypes for yhaplo.

yhaplo places SNPs by their GRCh37 (ISOGG 2016) positions, so labelling the
gnomAD HGDP men with it needs their GRCh38 calls on GRCh37 coordinates. Sites
are lifted with UCSC's hg38ToHg19 chain (the one in the reference bundle; hg19
chrY is identical to GRCh37 chrY). A site is dropped when the chain doesn't
map it to exactly one place on Y, or, with --fasta, when the GRCh37 base there
isn't the REF allele.

Only genotypes are kept. chrY is haploid, so a homozygous call becomes its one
allele and a heterozygous call becomes missing. Records other than SNPs are dropped:
yhaplo places only SNPs, and would read an insertion's genotype 0 as the reference base,
over the SNP's call. SNP records that split one site's ALTs
(gnomAD, `bcftools norm -m -`) are joined into one, since yhaplo keeps only a
position's last record: an ALT call wins over the other records' reference calls, and
two different ALT calls become missing.

Example:
    python scripts/lift_vcf_grch37.py \\
        --vcf work/gnomad_v312_hgdp.chrY.vcf.gz --samples work/hgdp_men.txt \\
        --chain /references/yallhap/bundle-2026.10/liftover/hg38ToHg19.over.chain.gz \\
        --fasta /references/reference_genomes/hs37d5/hs37d5_Y.fa \\
        --out work/gnomad_v312_hgdp.grch37.vcf.gz
"""

from __future__ import annotations

import tempfile
from itertools import groupby
from pathlib import Path
from typing import NamedTuple

import click
import pysam
from pyliftover import LiftOver

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=Y,length=59373566>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Haploid genotype">\n'
)


HET = "h"  # a heterozygous call, until it is written as missing


class Row(NamedTuple):
    """
    A lifted record. `gts` is each sample's allele number, HET or ".", tab-separated:
    every record is held until it is sorted, and one string is far smaller than a tuple.
    """

    pos: int
    name: str
    ref: str
    alts: tuple[str, ...]
    gts: str

    def line(self) -> str:
        gts = self.gts.replace(HET, ".")
        alt = ",".join(self.alts) or "."
        return f"Y\t{self.pos}\t{self.name}\t{self.ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}\n"


def haploid_gt(gt: tuple[int | None, ...] | None) -> str:
    """One allele for a homozygous call, HET for a heterozygous one, "." for no call."""
    alleles = {a for a in (gt or ()) if a is not None}
    if len(alleles) > 1:
        return HET
    return str(alleles.pop()) if alleles else "."


def join_gts(calls: list[str]) -> str:
    """One sample's call from a split site's records: ALT, then het, reference, missing."""
    alts = {c for c in calls if c not in ("0", ".", HET)}
    if alts:
        return alts.pop() if len(alts) == 1 else HET
    return next((c for c in (HET, "0") if c in calls), ".")


def join_split(snps: list[Row]) -> list[Row]:
    """One position's SNP rows as one row."""
    if len(snps) < 2 or len({r.ref for r in snps}) > 1:
        return snps
    alts = tuple(dict.fromkeys(alt for r in snps for alt in r.alts))
    numbers = [
        {"0": "0", ".": ".", HET: HET}
        | {str(i): str(alts.index(alt) + 1) for i, alt in enumerate(r.alts, start=1)}
        for r in snps
    ]
    gts = "\t".join(
        join_gts([number[gt] for number, gt in zip(numbers, calls, strict=True)])
        for calls in zip(*(r.gts.split("\t") for r in snps), strict=True)
    )
    joined = Row(snps[0].pos, snps[0].name, snps[0].ref, alts, gts)
    return [joined]


def lift(
    vcf: Path,
    chain: Path,
    out: Path,
    fasta: Path | None = None,
    samples: list[str] | None = None,
) -> dict[str, int]:
    """Write the lifted, position-sorted VCF (bgzipped, indexed); return counts."""
    lo = LiftOver(str(chain))
    ref_seq = pysam.FastaFile(str(fasta)) if fasta else None
    summary = {"lifted": 0, "unmapped": 0, "ref_mismatch": 0, "not_snp": 0}
    rows: list[Row] = []
    with pysam.VariantFile(str(vcf)) as f:
        if samples is not None:
            f.subset_samples(samples)
        names = list(f.header.samples)
        for rec in f:
            if any(len(allele) != 1 for allele in (rec.ref, *(rec.alts or ()))):
                summary["not_snp"] += 1
                continue
            hits = lo.convert_coordinate(rec.chrom, rec.pos - 1)
            if not hits or len(hits) != 1 or hits[0][0] not in ("chrY", "Y") or hits[0][2] != "+":
                summary["unmapped"] += 1
                continue
            pos = hits[0][1] + 1
            if ref_seq is not None:
                contig = "Y" if "Y" in ref_seq.references else "chrY"
                if ref_seq.fetch(contig, pos - 1, pos).upper() != rec.ref.upper():
                    summary["ref_mismatch"] += 1
                    continue
            gts = "\t".join(haploid_gt(rec.samples[s]["GT"]) for s in names)
            rows.append(Row(pos, rec.id or ".", rec.ref, tuple(rec.alts or ()), gts))
            summary["lifted"] += 1
    rows.sort(key=lambda r: r.pos)
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n"
    with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as tmp:
        tmp.write(HEADER + columns)
        for _, at_position in groupby(rows, key=lambda r: r.pos):
            tmp.writelines(row.line() for row in join_split(list(at_position)))
    pysam.tabix_compress(tmp.name, str(out), force=True)
    pysam.tabix_index(str(out), preset="vcf", force=True)
    Path(tmp.name).unlink()
    return summary


@click.command()
@click.option("--vcf", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--chain", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--fasta", type=click.Path(exists=True, path_type=Path), help="GRCh37 Y FASTA")
@click.option(
    "--samples", type=click.Path(exists=True, path_type=Path), help="one sample ID per line"
)
def main(vcf: Path, chain: Path, out: Path, fasta: Path | None, samples: Path | None) -> None:
    """Lift a GRCh38 chrY VCF to GRCh37 genotypes."""
    keep = samples.read_text().split() if samples else None
    click.echo(lift(vcf, chain, out, fasta=fasta, samples=keep), err=True)


if __name__ == "__main__":
    main()
