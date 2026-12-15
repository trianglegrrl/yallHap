"""
Helpers for tests that use the real-format fixture in tests/fixtures/minitree/.

The fixture is a slice of the real YFull tree with matching YBrowse GFF-CSV
rows (see scripts/make_minitree_fixture.py). These helpers simulate a sample
whose true haplogroup is known: every SNP on the root-to-target path is
derived and every other indexed SNP is ancestral.
"""

from __future__ import annotations

import random
from collections.abc import Iterable
from pathlib import Path

import pysam

from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import ReferenceGenome, SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

MINITREE_DIR = Path(__file__).parent / "fixtures" / "minitree"

# What deamination turns a base into
DEAMINATED = {"C": "T", "G": "A"}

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


def noisy_calls(
    clf: HaplogroupClassifier,
    target: str,
    density: float,
    error: float,
    rng: random.Random,
    truth: dict[int, Call] | None = None,
) -> dict[int, Call]:
    """
    `true_calls` thinned and flipped: each site is kept with probability `density`,
    and a kept call reads the other allele with probability `error`. Pass `truth`
    (the target's `true_calls`) to skip recomputing it.
    """
    noisy: dict[int, Call] = {}
    full = truth if truth is not None else true_calls(clf, target)
    for pos in sorted(full):  # position order, so the draws don't depend on dict order
        call = full[pos]
        if rng.random() >= density:
            continue
        noisy[pos] = 1 - call if rng.random() < error else call  # type: ignore[operator]
    return noisy


def damaged_calls(
    alleles: dict[int, tuple[str, str]], calls: dict[int, Call], rate: float, rng: random.Random
) -> dict[int, Call]:
    """
    `calls` after deamination: a C or G base reads as T or A with probability `rate`.

    The read keeps its call when the new base is the site's other allele, so a
    derived C>T site reads ancestral and an ancestral one reads derived; a base
    that is neither allele leaves the site out.
    """
    damaged: dict[int, Call] = {}
    for pos in sorted(calls):  # position order, so the draws don't depend on dict order
        call = calls[pos]
        if call is None:
            continue
        anc, der = alleles[pos]
        base = der if call == 1 else anc
        if base in DEAMINATED and rng.random() < rate:
            base = DEAMINATED[base]
        if base == der:
            damaged[pos] = 1
        elif base == anc:
            damaged[pos] = 0
    return damaged


def as_variants(alleles: dict[int, tuple[str, str]], calls: dict[int, Call]) -> dict[int, Variant]:
    """Calls as the Variants the classifier reads from a VCF, without writing one."""
    return {
        pos: Variant("Y", pos, alleles[pos][0], (alleles[pos][1],), genotype=call)
        for pos, call in calls.items()
        if call is not None
    }


def write_vcf(
    path: Path,
    alleles: dict[int, tuple[str, str]],
    samples: dict[str, dict[int, Call]],
    depth: int = 30,
    quality: int | None = 99,
    contig_length: int = 57227415,
    contamination: float = 0.0,
) -> Path:
    """
    Write a bgzipped, tabix-indexed haploid chrY VCF and return its path.

    With `contamination`, that share of each site's reads carries the other allele.
    With `quality` None the records carry no GQ.
    """
    names = list(samples)
    fmt = "GT:DP:AD" if quality is None else "GT:DP:GQ:AD"
    gq = "" if quality is None else f"{quality}:"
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
                fields.append(".:0:" + ("" if quality is None else "0:") + "0,0")
            else:
                other = round(depth * contamination)
                own = depth - other
                ad = f"{own},{other}" if call == 0 else f"{other},{own}"
                fields.append(f"{call}:{depth}:{gq}{ad}")
        lines.append("\t".join(["chrY", str(pos), ".", anc, der, "50", "PASS", ".", fmt, *fields]))
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(plain), preset="vcf", force=True))


def write_bam(
    path: Path,
    alleles: dict[int, tuple[str, str]],
    calls: dict[int, Call],
    depth: int = 10,
    contamination: float = 0.0,
    sample: str = "S1",
    contig: str = "chrY",
    contig_length: int = 57227415,
) -> Path:
    """
    Write an indexed chrY BAM (GRCh38 by default) with `depth` one-base reads at each called site.

    `contig` and `contig_length` name the build, e.g. "Y" and 59373566 for GRCh37.

    With `contamination`, that share of each site's reads carries the other allele.
    """
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": contig, "LN": contig_length}],
            "RG": [{"ID": "rg1", "SM": sample}],
        }
    )
    other_reads = round(depth * contamination)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for pos in sorted(p for p, c in calls.items() if c is not None):
            anc, der = alleles[pos]
            own, other = (der, anc) if calls[pos] == 1 else (anc, der)
            for i in range(depth):
                read = pysam.AlignedSegment(header)
                read.query_name = f"r{pos}_{i}"
                read.query_sequence = other if i < other_reads else own
                read.flag = 0
                read.reference_id = 0
                read.reference_start = pos - 1
                read.mapping_quality = 60
                read.cigar = [(0, 1)]
                read.query_qualities = pysam.qualitystring_to_array("I")
                read.set_tag("RG", "rg1")
                bam.write(read)
    pysam.index(str(path))
    return path


# The haplogroups of write_varied_vcf's men
VARIED_TARGETS = ["R-L21", "E-M2", "I-FTB22815", "R-P312", "J-Y8975", "R-L21", "E-M2"]


def _field(call: int, rng: random.Random, n_alts: int) -> str:
    """One man's GT:DP:GQ:AD column for a call (1 derived, 0 ancestral), in a random shape."""
    other = 1 - call
    shapes = [
        f"{call}:30:99:{'0,30' if call else '30,0'}",
        f"{call}:30:99:{'0,30' if call else '30,0'}",
        f"{call}:30:99:{'0,30' if call else '30,0'}",
        ".:.:.:.",
        ".",
        f"{call}/{call}:12:40:{'0,12' if call else '12,0'}",
        f"{other}/{call}:20:50:{'3,17' if call else '17,3'}",  # het, a clear majority
        "0/1:20:50:10,10",  # het, no majority
        f"{call}:5:99:{'0,5' if call else '5,0'}",  # low depth
        f"{call}:30:10:{'0,30' if call else '30,0'}",  # low quality
        f"{call}:30:99:{'.,30' if call else '30,.'}",  # AD with a missing value
        f"{call}:30:99",  # no AD
        f"{call}:30",  # no GQ, no AD
        "./.:30:99:15,15",  # no GT, but reads
    ]
    field = rng.choice(shapes)
    if n_alts == 2 and call == 1 and rng.random() < 0.5:
        field = "2:30:99:0,0,30"  # the derived allele as the second ALT
    return field


def write_varied_vcf(path: Path, clf: HaplogroupClassifier, seed: int = 11) -> Path:
    """
    A bgzipped multi-sample chrY VCF, one man per VARIED_TARGETS haplogroup (M0, M1, ...),
    each call written in a random one of the shapes real VCFs use (see _field).
    """
    rng = random.Random(seed)
    alleles = site_alleles(clf)
    calls = [true_calls(clf, t) for t in VARIED_TARGETS]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "\t".join(
            [
                "#CHROM",
                "POS",
                "ID",
                "REF",
                "ALT",
                "QUAL",
                "FILTER",
                "INFO",
                "FORMAT",
                *[f"M{i}" for i in range(len(VARIED_TARGETS))],
            ]
        ),
    ]
    positions = sorted(alleles)
    off_tree = max(positions) + 1000
    for k, pos in enumerate(positions):
        anc, der = alleles[pos]
        alt, n_alts, fmt = der, 1, "GT:DP:GQ:AD"
        if k % 37 == 5:
            alt, n_alts = f"{'T' if der != 'T' else 'G'},{der}", 2
            # The derived allele is the second ALT here: GT 1 is a third base, GT 2 derived
            fields = [_field(c[pos], rng, n_alts) for c in calls]
        elif k % 53 == 7:
            alt = der + "AC"  # an indel at a tree site
            fields = [_field(c[pos], rng, 1) for c in calls]
        elif k % 41 == 3:
            fmt = "GT"
            fields = [str(c[pos]) if rng.random() < 0.8 else "." for c in calls]
        else:
            fields = [_field(c[pos], rng, 1) for c in calls]
        lines.append("\t".join(["chrY", str(pos), ".", anc, alt, "50", "PASS", ".", fmt, *fields]))
    lines.append(
        "\t".join(
            ["chrY", str(off_tree), ".", "A", "G", "50", "PASS", ".", "GT"]
            + ["1"] * len(VARIED_TARGETS)
        )
    )
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(plain), preset="vcf", force=True))
