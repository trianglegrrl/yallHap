"""Default filters by what a call carries: depth and GQ together need no minimum.

GQ already says how far to trust a genotype, so a VCF call with both keeps sites with few
reads (a 30x genome has about 15 on chrY). A call with only one of the two, and a BAM site,
has nothing else to vouch for it, and the old minimums (10 reads, GQ 20) stay.
"""

from __future__ import annotations

import json

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, write_vcf

from yallhap import cli
from yallhap.classifier import HaplogroupClassifier
from yallhap.cli_common import EXIT_NO_CALL
from yallhap.vcf import Variant


def _classifier(**kwargs) -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38", **kwargs)


def _variant(depth: int | None, quality: int | None) -> Variant:
    return Variant("Y", 1, "A", ("C",), genotype=1, depth=depth, quality=quality)


@pytest.mark.parametrize(
    ("depth", "quality", "kept"),
    [
        (5, 15, True),
        (1, 0, True),
        (0, 99, False),
        (9, None, False),
        (10, None, True),
        (None, 19, False),
        (None, 20, True),
        (None, None, True),
    ],
)
def test_the_defaults(depth: int | None, quality: int | None, kept: bool) -> None:
    assert _classifier()._passes_filters(_variant(depth, quality)) is kept


@pytest.mark.parametrize(
    ("options", "depth", "quality", "kept"),
    [
        ({"min_depth": 10}, 9, 99, False),
        ({"min_depth": 10}, 10, 3, True),
        ({"min_quality": 20}, 1, 19, False),
        ({"min_quality": 20}, 1, 20, True),
        ({"min_depth": 10, "min_quality": 20}, 5, 15, False),
    ],
)
def test_an_explicit_minimum_applies_to_every_call(
    options: dict[str, int], depth: int, quality: int, kept: bool
) -> None:
    assert _classifier(**options)._passes_filters(_variant(depth, quality)) is kept


def test_ancient_mode_is_unchanged() -> None:
    clf = _classifier(ancient_mode=True)

    assert clf._passes_filters(_variant(1, None))
    assert clf._passes_filters(_variant(None, 0))
    assert not clf._passes_filters(_variant(0, 99))


def test_damage_rescaling_keeps_the_stricter_defaults() -> None:
    # It works by pushing a call under --min-quality, so with no minimum it would do nothing
    clf = _classifier(damage_rescale="moderate")

    assert not clf._passes_filters(_variant(30, 19))
    assert not clf._passes_filters(_variant(9, 99))
    assert clf._passes_filters(_variant(10, 20))


def test_a_bam_site_still_needs_ten_reads() -> None:
    clf = _classifier()
    sites = [pos for pos, _ in clf.lineage_sites("R-L21")]
    alleles = site_alleles(clf)

    def call(depth: int) -> str:
        pileup = {
            p: Variant("Y", p, alleles[p][0], (alleles[p][1],), genotype=1, depth=depth)
            for p in sites
        }
        return clf._classify_bam_variants(pileup, "S1").haplogroup

    assert call(9) == "NA"
    assert call(10) == "R-L21"


@pytest.mark.parametrize(
    ("flags", "expected"),
    [((), "R-L21"), (("--min-depth", "10"), "NA"), (("--min-quality", "20"), "NA")],
)
def test_classify_takes_a_low_depth_vcf_unless_told_otherwise(
    tmp_path, flags: tuple[str, ...], expected: str
) -> None:
    clf = _classifier()
    calls = {pos: 1 for pos, _ in clf.lineage_sites("R-L21")}
    vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls}, depth=5, quality=15)
    out = tmp_path / "out.json"

    result = CliRunner().invoke(
        cli.main,
        [
            "classify",
            str(vcf),
            "--tree",
            str(MINITREE_DIR / "tree.json"),
            "--snp-db",
            str(MINITREE_DIR / "snps_grch38.csv"),
            "--output",
            str(out),
            *flags,
        ],
    )

    assert result.exit_code == (EXIT_NO_CALL if expected == "NA" else 0), result.output
    assert json.loads(out.read_text())["haplogroup"] == expected


def test_contamination_is_estimated_from_the_reads_the_call_used(tmp_path) -> None:
    clf = _classifier()
    calls = {pos: 1 for pos, _ in clf.lineage_sites("R-L21")}
    vcf = write_vcf(
        tmp_path / "s.vcf.gz",
        site_alleles(clf),
        {"S1": calls},
        depth=8,
        quality=24,
        contamination=0.25,
    )
    out = tmp_path / "out.json"

    result = CliRunner().invoke(
        cli.main,
        [
            "classify",
            str(vcf),
            "--tree",
            str(MINITREE_DIR / "tree.json"),
            "--snp-db",
            str(MINITREE_DIR / "snps_grch38.csv"),
            "--output",
            str(out),
            "--estimate-contamination",
        ],
    )

    assert result.exit_code == 0, result.output
    record = json.loads(out.read_text())
    assert record["contamination_sites"] > 0
    assert record["contamination_rate"] == pytest.approx(0.25, abs=0.05)
