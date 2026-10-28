#!/usr/bin/env python3
"""
Write the chrY SNPs of a packed AdmixTools dataset (PACKEDANCESTRYMAP or
TGENO, e.g. AADR v66.p1) as a haploid, bgzipped and indexed VCF for yallHap.

See yallhap.eigenstrat for the formats. The earlier version of this script
ignored the packed header, read the 2-bit values in the wrong order and wrote
diploid calls; files it produced should be regenerated.

Example:
    python scripts/eigenstrat_to_vcf.py \\
        /references/aadr/v66.p1/v66.p1_1240K.aadr.patch.PUB chrY.vcf.gz
"""

from __future__ import annotations

from pathlib import Path

import click

from yallhap.eigenstrat import GRCH37_CHRY_LENGTH, write_haploid_vcf


@click.command()
@click.argument("prefix", type=click.Path(path_type=Path))
@click.argument("output", type=click.Path(path_type=Path))
@click.option(
    "--samples",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="File of sample IDs to include, one per line [default: every male in the .ind]",
)
@click.option(
    "--contig-length",
    type=int,
    default=GRCH37_CHRY_LENGTH,
    show_default=True,
    help="chrY length of the dataset's build (GRCh37 for AADR)",
)
def main(prefix: Path, output: Path, samples: Path | None, contig_length: int) -> None:
    """Convert PREFIX.{geno,snp,ind} to a haploid chrY VCF at OUTPUT (.vcf.gz)."""
    if not output.name.endswith(".vcf.gz"):
        raise click.BadParameter("must end in .vcf.gz", param_hint="OUTPUT")
    chosen = None
    if samples is not None:
        chosen = [line.strip() for line in samples.read_text().splitlines() if line.strip()]
    sites = write_haploid_vcf(prefix, output, chosen, contig_length)
    click.echo(f"Wrote {sites} chrY sites to {output}", err=True)


if __name__ == "__main__":
    main()
