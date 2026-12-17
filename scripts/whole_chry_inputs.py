#!/usr/bin/env python3
"""
Simulated whole-chrY inputs from the real tree: a 30x BAM and a gVCF (K11, release tier).

Only simulated genotypes: one man of the tree's deepest node, called at every tree site, with
reads of 150 bp every 5 bp (30x) across the span of the tree's sites. The gVCF has a record
at every tree site (the derived allele as the alternate, or the reference alone where
ancestral) and a reference block (END=) between sites, at most BLOCK bp long. With
`non_ref=True` the site records carry a `<NON_REF>` alternate as GATK's do (the derived
allele with `<NON_REF>`, or `<NON_REF>` alone); the command line writes the plain form.

    python scripts/whole_chry_inputs.py --data DIR --out WORKDIR [--build grch38]

prints each file's build time and size as JSON. tests/test_release_whole_chry.py imports
build_bam and build_gvcf.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import click

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import perf_record as perf  # noqa: E402

READ_LENGTH = 150
DEPTH = 30
BLOCK = 1000


def simulate_man(data: Path, build: str) -> tuple[Any, dict[int, tuple[str, str]], set[int], str]:
    """The classifier, the tree sites' alleles, the positions derived in the man, his node."""
    clf = perf._load(data, build)
    alleles = perf._sites(clf)
    target = perf._deepest(clf)
    return clf, alleles, perf._derived_at(clf, target), target


def build_bam(
    path: Path, alleles: dict[int, tuple[str, str]], derived: set[int], build: str
) -> None:
    """Write and index a coordinate-sorted BAM of reads over the span of the tree's sites."""
    import pysam

    positions = sorted(alleles)
    start, end = positions[0] - READ_LENGTH, positions[-1] + READ_LENGTH
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chrY", "LN": perf.CHRY_LENGTH[build]}],
            "RG": [{"ID": "rg1", "SM": "S1"}],
        }
    )
    quals = pysam.qualitystring_to_array("I" * READ_LENGTH)
    step = READ_LENGTH // DEPTH
    blank = "C" * READ_LENGTH
    lo = 0
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for read_start in range(max(start, 1), end - READ_LENGTH, step):
            while lo < len(positions) and positions[lo] < read_start:
                lo += 1
            k = lo
            bases = None
            while k < len(positions) and positions[k] < read_start + READ_LENGTH:
                if bases is None:
                    bases = list(blank)
                p = positions[k]
                bases[p - read_start] = alleles[p][1] if p in derived else alleles[p][0]
                k += 1
            read = pysam.AlignedSegment(header)
            read.query_name = f"r{read_start}"
            read.query_sequence = blank if bases is None else "".join(bases)
            read.flag = 0
            read.reference_id = 0
            read.reference_start = read_start - 1
            read.mapping_quality = 60
            read.cigartuples = [(0, READ_LENGTH)]
            read.query_qualities = quals
            read.set_tag("RG", "rg1")
            bam.write(read)
    pysam.index(str(path))


def build_gvcf(
    path: Path,
    alleles: dict[int, tuple[str, str]],
    derived: set[int],
    build: str,
    non_ref: bool = False,
) -> None:
    """
    Write a bgzipped, indexed gVCF: a record at each tree site and blocks between them.

    With `non_ref` the site records carry a <NON_REF> alternate as GATK writes them (the
    derived allele, then <NON_REF>; <NON_REF> alone where ancestral); without it they carry
    the derived allele only, or "." where ancestral.
    """
    import pysam

    positions = sorted(alleles)
    plain = path.with_suffix("")
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID=chrY,length={perf.CHRY_LENGTH[build]}>\n")
        out.write('##ALT=<ID=NON_REF,Description="Any non-reference allele">\n')
        out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End of the block">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        next_free = positions[0]
        for pos in positions:
            # Reference blocks over the gap before this site, in pieces of at most BLOCK bp
            block = max(next_free, 1)
            while block < pos:
                stop = min(block + BLOCK - 1, pos - 1)
                out.write(f"chrY\t{block}\t.\tC\t<NON_REF>\t.\t.\tEND={stop}\tGT:DP:GQ\t0:30:99\n")
                block = stop + 1
            ref, alt = alleles[pos]
            if pos in derived:
                alts, ad = (f"{alt},<NON_REF>", "0,30,0") if non_ref else (alt, "0,30")
                fields = f"chrY\t{pos}\t.\t{ref}\t{alts}\t50\tPASS\t.\tGT:DP:GQ:AD\t1:30:99:{ad}"
            else:
                alts, ad = ("<NON_REF>", "30,0") if non_ref else (".", "30")
                fields = f"chrY\t{pos}\t.\t{ref}\t{alts}\t50\tPASS\t.\tGT:DP:GQ:AD\t0:30:99:{ad}"
            out.write(fields + "\n")
            next_free = pos + 1
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    plain.unlink(missing_ok=True)


@click.command()
@click.option("--data", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--build", default="grch38", show_default=True)
def main(data: Path, out: Path, build: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    _, alleles, derived, target = simulate_man(data, build)
    record: dict[str, Any] = {"target": target, "tree_sites": len(alleles)}
    for name, builder in (("gvcf", build_gvcf), ("bam", build_bam)):
        path = out / ("sim.g.vcf.gz" if name == "gvcf" else "sim30x.bam")
        start = time.time()
        builder(path, alleles, derived, build)
        record[name] = {"seconds": round(time.time() - start, 1), "bytes": path.stat().st_size}
    click.echo(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
