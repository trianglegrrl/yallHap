"""A BAM site needs 3 reads in a well-covered file, and 10 in any other.

A file is well covered when at least half of the tree's sites with any read have 10 or
more (issue 12). Giving min_depth, or ancient mode, turns the rule off.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import random
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_bam

from yallhap import cli
from yallhap.classifier import HaplogroupClassifier
from yallhap.config import DEFAULTS
from yallhap.filters import bam_well_covered
from yallhap.vcf import Variant

SCRIPT = Path(__file__).parent.parent / "scripts" / "bam_coverage.py"


def _classifier(**kwargs) -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38", **kwargs)


def _call(clf: HaplogroupClassifier, lineage_depth: int, other_depth: int) -> str:
    """The call for an R-L21 man with these depths on his lineage's sites and elsewhere."""
    alleles = site_alleles(clf)
    lineage = {pos for pos, _ in clf.lineage_sites("R-L21")}
    pileup = {
        pos: Variant(
            "Y",
            pos,
            ref,
            (alt,),
            genotype=1 if pos in lineage else 0,
            depth=lineage_depth if pos in lineage else other_depth,
        )
        for pos, (ref, alt) in alleles.items()
    }
    assert len(lineage) * 2 <= len(pileup), "the lineage must be the smaller half"
    return clf._classify_bam_calls(clf._as_calls(pileup), "S1").haplogroup


def test_the_defaults_are_three_reads_and_half_the_sites() -> None:
    assert DEFAULTS.bam_min_depth == 3
    assert DEFAULTS.bam_min_share == 0.5


def test_a_well_covered_file_uses_sites_with_three_reads() -> None:
    clf = _classifier()

    assert _call(clf, lineage_depth=3, other_depth=10) == "R-L21"
    assert _call(clf, lineage_depth=2, other_depth=10) != "R-L21"


def test_a_file_that_is_not_well_covered_still_needs_ten_reads() -> None:
    clf = _classifier()

    assert _call(clf, lineage_depth=9, other_depth=9) == "NA"
    assert _call(clf, lineage_depth=3, other_depth=3) == "NA"


def test_each_file_is_judged_by_its_own_sites_when_one_classifier_reads_several() -> None:
    # The classifier keeps one table of distinct calls for every sample it reads
    clf = _classifier()

    assert _call(clf, lineage_depth=3, other_depth=10) == "R-L21"
    assert _call(clf, lineage_depth=3, other_depth=3) == "NA"
    assert _call(clf, lineage_depth=9, other_depth=9) == "NA"
    assert _call(clf, lineage_depth=3, other_depth=12) == "R-L21"


def test_a_given_minimum_is_kept_in_a_well_covered_file() -> None:
    assert _call(_classifier(min_depth=10), lineage_depth=9, other_depth=10) != "R-L21"
    assert _call(_classifier(min_depth=5), lineage_depth=4, other_depth=10) != "R-L21"
    assert _call(_classifier(min_depth=5), lineage_depth=5, other_depth=10) == "R-L21"


def test_ancient_mode_still_uses_one_read() -> None:
    clf = _classifier(ancient_mode=True)

    assert clf._filter.bam_min_depth([1, 1, 1]) == 1
    assert clf._filter.bam_min_depth([30, 30, 30]) == 1


@pytest.mark.parametrize(
    ("depths", "minimum"),
    [
        ([10, 10, 3], 3),
        ([10, 9], 3),
        ([10, 9, 9], 10),
        ([10, 0, 0, None], 3),
        ([0, None], 10),
        ([], 10),
    ],
)
def test_the_minimum_follows_the_share_of_covered_sites_at_ten_reads(
    depths: list[int | None], minimum: int
) -> None:
    assert _classifier()._filter.bam_min_depth(depths) == minimum


def test_well_covered_agrees_with_the_script_that_chose_the_tested_files() -> None:
    spec = importlib.util.spec_from_file_location("bam_coverage", SCRIPT)
    assert spec is not None and spec.loader is not None
    script = importlib.util.module_from_spec(spec)
    import sys

    sys.modules["bam_coverage"] = script
    try:
        spec.loader.exec_module(script)
        assert DEFAULTS.min_depth == script.DEEP
        assert DEFAULTS.bam_min_share == script.SHARE
        rng = random.Random(12)
        for _ in range(500):
            depths = [rng.choice([None, 0, 1, 3, 9, 10, 11, 40]) for _ in range(rng.randrange(12))]
            assert bam_well_covered(depths) is script.coverage(depths).well_covered, depths
    finally:
        del sys.modules["bam_coverage"]


def _batch(tmp_path: Path, bams: list[Path], *options: str) -> list[str]:
    """The haplogroup `yallhap batch` gives each BAM, in the order given."""
    out = tmp_path / f"calls{len(options)}.tsv"
    CliRunner().invoke(
        cli.main,
        ["batch", "-t", str(MINITREE_DIR / "tree.json")]
        + ["-s", str(MINITREE_DIR / "snps_grch38.csv"), "-r", "grch38", "-o", str(out)]
        + [*options, *map(str, bams)],
    )
    rows = csv.DictReader(out.read_text().splitlines(), delimiter="\t")
    return [row["haplogroup"] for row in rows]


def test_batch_judges_each_bam_by_its_own_reads(tmp_path: Path) -> None:
    clf = _classifier()
    alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
    bams = [
        write_bam(tmp_path / f"{name}.chrY.bam", alleles, calls, depth=depth, sample=name)
        for name, depth in (("deep1", 12), ("shallow", 4), ("deep2", 12))
    ]

    assert _batch(tmp_path, bams) == ["R-L21", "NA", "R-L21"]
    assert _batch(tmp_path, bams, "--min-depth", "3") == ["R-L21", "R-L21", "R-L21"]


def _varied(clf: HaplogroupClassifier, lineage: list[int], others: list[int]) -> str:
    """The call for an R-L21 man whose lineage sites and other sites cycle these depths."""
    alleles = site_alleles(clf)
    on_lineage = {pos for pos, _ in clf.lineage_sites("R-L21")}
    pileup = {}
    for i, (pos, (ref, alt)) in enumerate(sorted(alleles.items())):
        depths, genotype = (lineage, 1) if pos in on_lineage else (others, 0)
        pileup[pos] = Variant(
            "Y", pos, ref, (alt,), genotype=genotype, depth=depths[i % len(depths)]
        )
    return clf._classify_bam_calls(clf._as_calls(pileup), "S1").haplogroup


def test_the_share_counts_sites_and_not_distinct_calls() -> None:
    # Many sites share one call (the same alleles and depth); each still counts
    clf = _classifier()

    assert _varied(clf, lineage=[3, 4, 5, 6, 7, 8, 9], others=[10]) == "R-L21"
    assert _varied(_classifier(), lineage=[3], others=[3, 3, 3, 3, 11, 3, 3, 3, 3, 25]) == "NA"
    assert _varied(_classifier(), lineage=[3], others=[3, 3, 3, 12, 14, 3, 3, 16, 3, 18]) == "NA"


def _mixed_bam(tmp_path: Path, clf: HaplogroupClassifier, lineage_depth: int) -> Path:
    """An R-L21 man's BAM with this depth on his lineage's sites and 12 reads elsewhere."""
    alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
    on_lineage = {pos for pos, _ in clf.lineage_sites("R-L21")}
    parts = [
        write_bam(
            tmp_path / f"part{depth}.bam",
            alleles,
            {pos: call for pos, call in calls.items() if (pos in on_lineage) is lineage},
            depth=depth,
        )
        for lineage, depth in ((True, lineage_depth), (False, 12))
    ]
    out = tmp_path / "mixed.chrY.bam"
    pysam.merge("-f", str(out), *map(str, parts))
    pysam.index(str(out))
    return out


@pytest.mark.parametrize(
    ("flags", "used"), [((), True), (("--min-depth", "10"), False), (("--min-depth", "5"), True)]
)
def test_contamination_uses_the_minimum_the_call_used(
    tmp_path: Path, flags: tuple[str, ...], used: bool
) -> None:
    clf = _classifier()
    bam = _mixed_bam(tmp_path, clf, lineage_depth=5)
    out = tmp_path / "out.json"

    CliRunner().invoke(
        cli.main,
        ["classify", str(bam), "--tree", str(MINITREE_DIR / "tree.json")]
        + ["--snp-db", str(MINITREE_DIR / "snps_grch38.csv"), "--output", str(out)]
        + ["--estimate-contamination", *flags],
    )

    record = json.loads(out.read_text())
    assert (record["haplogroup"] == "R-L21") is used
    assert (record["contamination_sites"] > 0) is used
