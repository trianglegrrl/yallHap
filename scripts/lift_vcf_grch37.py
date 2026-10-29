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
allele and a heterozygous call becomes missing.

Example:
    python scripts/lift_vcf_grch37.py \\
        --vcf work/gnomad_v312_hgdp.chrY.vcf.gz --samples work/hgdp_men.txt \\
        --chain /references/yallhap/bundle-2026.10/liftover/hg38ToHg19.over.chain.gz \\
        --fasta /references/reference_genomes/hs37d5/hs37d5_Y.fa \\
        --out work/gnomad_v312_hgdp.grch37.vcf.gz
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import click
import pysam
from pyliftover import LiftOver

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=Y,length=59373566>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Haploid genotype">\n'
)


def haploid_gt(gt: tuple[int | None, ...] | None) -> str:
    """One allele for a homozygous call; missing for no call or a het."""
    alleles = {a for a in (gt or ()) if a is not None}
    return str(alleles.pop()) if len(alleles) == 1 else "."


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
    summary = {"lifted": 0, "unmapped": 0, "ref_mismatch": 0}
    rows: list[tuple[int, str]] = []
    with pysam.VariantFile(str(vcf)) as f:
        if samples is not None:
            f.subset_samples(samples)
        names = list(f.header.samples)
        for rec in f:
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
            alt = ",".join(rec.alts) if rec.alts else "."
            rows.append(
                (pos, f"Y\t{pos}\t{rec.id or '.'}\t{rec.ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}\n")
            )
            summary["lifted"] += 1
    rows.sort(key=lambda r: r[0])
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n"
    with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as tmp:
        tmp.write(HEADER + columns)
        tmp.writelines(line for _, line in rows)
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
