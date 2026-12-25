"""
K13: reading many men from one VCF must give each man exactly what reading him alone gives.

The fixture is a generated multi-sample chrY VCF over the minitree's sites (no person's
genotypes). Each man's calls follow a haplogroup, written in every shape a real VCF uses:
haploid and diploid GT, missing calls, hets with and without a read majority, low depth
and quality, AD with a missing value, records without AD or GQ, a multi-allelic record,
an indel at a tree site and a record off the tree.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import (
    VARIED_TARGETS,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_varied_vcf,
    write_vcf,
)

from yallhap.classifier import HaplogroupClassifier, read_batches
from yallhap.errors import InputError

SAMPLES = [f"M{i}" for i in range(len(VARIED_TARGETS))]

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


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


@pytest.fixture(scope="module")
def varied_vcf(tree, snp_db, tmp_path_factory) -> Path:
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38")
    return write_varied_vcf(tmp_path_factory.mktemp("k13") / "varied.vcf", clf)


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


def test_read_batches_gives_each_classifier_its_read_batch(tree, snp_db, varied_vcf) -> None:
    """One pass for several filter settings, as the validation harness reads (K13)."""
    modern = HaplogroupClassifier(tree, snp_db, reference="grch38", min_depth=10, min_quality=20)
    ancient = HaplogroupClassifier(tree, snp_db, reference="grch38", ancient_mode=True)

    both = read_batches([modern, ancient], varied_vcf, SAMPLES)

    assert both == [c.read_batch(varied_vcf, SAMPLES) for c in (modern, ancient)]
    assert both[0] != both[1]  # the filters differ, so the fixture's reads do too
    assert read_batches([], varied_vcf, SAMPLES) == []


def test_read_batches_refuses_classifiers_on_different_sites(tree, snp_db, varied_vcf) -> None:
    grch38 = HaplogroupClassifier(tree, snp_db, reference="grch38")
    grch37 = HaplogroupClassifier(tree, load_snp_db("grch37"), reference="grch37")

    with pytest.raises(ValueError, match="one tree, SNP database and reference"):
        read_batches([grch38, grch37], varied_vcf, SAMPLES)


@pytest.mark.parametrize("differs", ["tree", "snp_db", "reference"])
def test_read_batches_refuses_when_any_one_of_the_three_differs(
    tree, snp_db, varied_vcf, differs
) -> None:
    first = HaplogroupClassifier(tree, snp_db, reference="grch38")
    other = HaplogroupClassifier(
        load_tree() if differs == "tree" else tree,
        load_snp_db("grch38") if differs == "snp_db" else snp_db,
        reference="grch38",
    )
    if differs == "reference":  # no minitree database serves two builds, so relabel one
        other.reference = "grch37"

    with pytest.raises(
        ValueError,
        match=r"^read_batches needs classifiers on one tree, SNP database and reference$",
    ):
        read_batches([first, other], varied_vcf, SAMPLES)


def test_read_batches_names_the_vcf_whose_build_is_wrong(tree, snp_db, tmp_path) -> None:
    clf = HaplogroupClassifier(tree, snp_db, reference="grch38")
    grch37_length = 59373566
    vcf = write_vcf(
        tmp_path / "other_build.vcf",
        site_alleles(clf),
        {"S1": true_calls(clf, VARIED_TARGETS[0])},
        contig_length=grch37_length,
    )

    with pytest.raises(InputError, match=rf"^VCF {vcf} has a .*GRCh37.* chrY"):
        read_batches([clf], vcf, ["S1"])


def test_shared_variants_are_read_only(tree, snp_db, varied_vcf) -> None:
    """Men share Variants (K13), so none may change one under another man."""
    import dataclasses

    variant = next(
        iter(HaplogroupClassifier(tree, snp_db).read_batch(varied_vcf, SAMPLES)["M0"].values())
    )
    with pytest.raises(dataclasses.FrozenInstanceError):
        variant.genotype = 1  # type: ignore[misc]
