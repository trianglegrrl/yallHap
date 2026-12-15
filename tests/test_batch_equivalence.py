"""
K13: reading many men from one VCF must give each man exactly what reading him alone gives.

The fixture is a generated multi-sample chrY VCF over the minitree's sites (no person's
genotypes). Each man's calls follow a haplogroup, written in every shape a real VCF uses:
haploid and diploid GT, missing calls, hets with and without a read majority, low depth
and quality, AD with a missing value, records without AD or GQ, a multi-allelic record,
an indel at a tree site and a record off the tree.
"""

from __future__ import annotations

import random
from pathlib import Path

import pysam
import pytest
from minitree import load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupClassifier

TARGETS = ["R-L21", "E-M2", "I-FTB22815", "R-P312", "J-Y8975", "R-L21", "E-M2"]
SAMPLES = [f"M{i}" for i in range(len(TARGETS))]

# name -> HaplogroupClassifier options, as in scripts/validate_concordance.py plus rescaling
CONFIGS: dict[str, dict[str, object]] = {
    "heuristic": {},
    "heuristic_ancient": {"ancient_mode": True},
    "heuristic_ancient_tv": {"ancient_mode": True, "transversions_only": True},
    "heuristic_rescale": {"damage_rescale": "moderate", "min_quality": 0},
    "bayes_uniform": {"bayesian": True},
    "bayes_edge": {"bayesian": True, "prior_type": "edge-length"},
    "bayes_ancient": {"bayesian": True, "ancient_mode": True},
    "bayes_ancient_tv": {"bayesian": True, "ancient_mode": True, "transversions_only": True},
}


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


def _write_varied_vcf(path: Path, clf: HaplogroupClassifier, seed: int = 11) -> Path:
    rng = random.Random(seed)
    alleles = site_alleles(clf)
    calls = [true_calls(clf, t) for t in TARGETS]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *SAMPLES]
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
        "\t".join(["chrY", str(off_tree), ".", "A", "G", "50", "PASS", ".", "GT"] + ["1"] * 7)
    )
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(plain), preset="vcf", force=True))


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


@pytest.fixture(scope="module")
def varied_vcf(tree, snp_db, tmp_path_factory) -> Path:
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38")
    return _write_varied_vcf(tmp_path_factory.mktemp("k13") / "varied.vcf", clf)


@pytest.mark.parametrize("config", sorted(CONFIGS))
def test_batch_calls_equal_single_sample_calls(tree, snp_db, varied_vcf, config) -> None:
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38", **CONFIGS[config])  # type: ignore[arg-type]
    order = list(reversed(SAMPLES))  # not the VCF's order

    batch = clf.classify_batch(varied_vcf, order)
    single = [clf.classify(varied_vcf, s) for s in order]

    assert [c.to_dict() for c in batch] == [c.to_dict() for c in single]
    # The fixture is meant to exercise real calls, not only NA
    assert sum(c.haplogroup != "NA" for c in single) >= 3


@pytest.mark.parametrize("min_depth,min_quality", [(10, 20), (1, 0)])
def test_read_batch_equals_each_single_read(
    tree, snp_db, varied_vcf, min_depth, min_quality
) -> None:
    clf = HaplogroupClassifier(
        tree, snp_db, reference="grch38", min_depth=min_depth, min_quality=min_quality
    )

    batch = clf.read_batch(varied_vcf, SAMPLES)

    for sample in SAMPLES:
        single, name = clf._read_vcf_variants(varied_vcf, sample)
        assert name == sample
        assert batch[sample] == single


def test_read_batch_shares_one_variant_per_distinct_call(tree, snp_db, tmp_path) -> None:
    """Men with the same call at a record share one Variant: memory and time per call, not per man."""
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38", min_depth=1)
    alleles = site_alleles(clf)
    calls = true_calls(clf, "R-L21")

    vcf = write_vcf(tmp_path / "same.vcf", alleles, {"S1": calls, "S2": calls, "S3": calls})

    batch = clf.read_batch(vcf, ["S1", "S2", "S3"])

    assert batch["S1"] and batch["S1"].keys() == batch["S2"].keys() == batch["S3"].keys()
    distinct = {id(v) for s in ("S1", "S2", "S3") for v in batch[s].values()}
    assert len(distinct) == len(batch["S1"])
