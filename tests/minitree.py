"""
Helpers for tests that use the real-format fixture in tests/fixtures/minitree/.

The fixture is a slice of the real YFull tree with matching YBrowse GFF-CSV
rows (see scripts/make_minitree_fixture.py). These helpers simulate a sample
whose true haplogroup is known: every SNP on the root-to-target path is
derived and every other indexed SNP is ancestral.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import pysam

from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import ReferenceGenome, SNPDatabase
from yallhap.tree import Tree

MINITREE_DIR = Path(__file__).parent / "fixtures" / "minitree"

# A site's simulated call: 1 derived, 0 ancestral, None no-call ("./.")
Call = int | None


def load_tree() -> Tree:
    return Tree.from_json(MINITREE_DIR / "tree.json")


def load_snp_db(reference: ReferenceGenome = "grch38") -> SNPDatabase:
    return SNPDatabase.from_ybrowse_gff_csv(MINITREE_DIR / f"snps_{reference}.csv")


def site_alleles(clf: HaplogroupClassifier) -> dict[int, tuple[str, str]]:
    """Position -> (ancestral, derived) for every tree SNP, first SNP per position."""
    alleles: dict[int, tuple[str, str]] = {}
    for snp_info in clf._node_to_snp_info.values():
        for pos, name in snp_info:
            snp = clf._snp_name_to_snp[name]
            alleles.setdefault(pos, (snp.ancestral, snp.derived))
    return alleles


def true_calls(clf: HaplogroupClassifier, target: str) -> dict[int, Call]:
    """Calls for a sample whose haplogroup is `target`: path derived, the rest ancestral."""
    on_path = set(clf.tree.path_to_root(target))
    derived = {
        pos
        for node, snp_info in clf._node_to_snp_info.items()
        if node in on_path
        for pos, _ in snp_info
    }
    return {pos: (1 if pos in derived else 0) for pos in site_alleles(clf)}


def write_vcf(
    path: Path,
    alleles: dict[int, tuple[str, str]],
    samples: dict[str, dict[int, Call]],
    depth: int = 30,
    quality: int = 99,
    contig_length: int = 57227415,
) -> Path:
    """Write a bgzipped, tabix-indexed haploid chrY VCF and return its path."""
    names = list(samples)
    positions: Iterable[int] = sorted({p for calls in samples.values() for p in calls})
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chrY,length={contig_length}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]
        ),
    ]
    for pos in positions:
        anc, der = alleles[pos]
        fields = []
        for name in names:
            call = samples[name].get(pos)
            if call is None:
                fields.append(".:0:0:0,0")
            else:
                ad = f"{depth},0" if call == 0 else f"0,{depth}"
                fields.append(f"{call}:{depth}:{quality}:{ad}")
        lines.append(
            "\t".join(["chrY", str(pos), ".", anc, der, "50", "PASS", ".", "GT:DP:GQ:AD", *fields])
        )
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(plain), preset="vcf", force=True))
