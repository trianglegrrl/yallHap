"""Default filters by what a call carries: depth and GQ together need no minimum.

GQ already says how far to trust a genotype, so a VCF call with both keeps sites with few
reads (a 30x genome has about 15 on chrY). A call with only one of the two has nothing
else to vouch for it, and the old minimums (10 reads, GQ 20) stay; a BAM site has its own
rule (tests/test_bam_depth_rule.py). They stay
too for a sample most of whose calls miss them: a shallow genome, or a woman's stray reads.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pysam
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
    assert _classifier()._filter.may_pass(_variant(depth, quality)) is kept


@pytest.mark.parametrize(
    ("options", "depth", "quality", "kept"),
    [
        ({"min_depth": 10}, 9, 99, False),
        ({"min_depth": 1}, 1, 19, False),
        ({"min_depth": 1}, 1, 20, True),
        ({"min_quality": 0}, 9, 0, False),
        ({"min_quality": 0}, 10, 0, True),
        ({"min_depth": 10, "min_quality": 20}, 5, 15, False),
    ],
)
def test_with_either_minimum_given_the_other_keeps_its_plain_default(
    options: dict[str, int], depth: int, quality: int, kept: bool
) -> None:
    assert _classifier(**options)._filter.may_pass(_variant(depth, quality)) is kept


def test_ancient_mode_is_unchanged() -> None:
    clf = _classifier(ancient_mode=True)

    assert clf._filter.may_pass(_variant(1, None))
    assert clf._filter.may_pass(_variant(None, 0))
    assert not clf._filter.may_pass(_variant(0, 99))


def test_damage_rescaling_keeps_the_stricter_defaults() -> None:
    # It works by pushing a call under --min-quality, so with no minimum it would do nothing
    clf = _classifier(damage_rescale="moderate")

    assert not clf._filter.may_pass(_variant(30, 19))
    assert not clf._filter.may_pass(_variant(9, 99))
    assert clf._filter.may_pass(_variant(10, 20))


def test_a_bam_site_needs_ten_reads_in_a_file_that_is_not_well_covered() -> None:
    clf = _classifier()
    sites = sorted({pos for pos, _ in clf.lineage_sites("R-L21")})
    alleles = site_alleles(clf)

    def call(depth: int) -> str:
        pileup = {
            p: Variant("Y", p, alleles[p][0], (alleles[p][1],), genotype=1, depth=depth)
            for p in sites
        }
        return clf._classify_bam_calls(clf._as_calls(pileup), "S1").haplogroup

    assert call(9) == "NA"
    assert call(10) == "R-L21"


def _index(path: Path, rows: list[str]) -> Path:
    path.write_text("\n".join(rows) + "\n")
    return Path(pysam.tabix_index(str(path), preset="vcf", force=True))


def _mixed_vcf(path, clf: HaplogroupClassifier, shallow: float, samples=("S1",)):
    """R-L21 men with this share of sites at 5 reads and GQ 15."""
    sites = sorted({pos for pos, _ in clf.lineage_sites("R-L21")})
    alleles = site_alleles(clf)
    low = set(sites[: round(shallow * len(sites))])
    rows = ["##fileformat=VCFv4.2", "##contig=<ID=chrY,length=57227415>"]
    rows += [
        f'##FORMAT=<ID={i},Number=1,Type={t},Description="x">'
        for i, t in (("GT", "String"), ("DP", "Integer"), ("GQ", "Integer"))
    ]
    rows.append(
        "\t".join(["#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".replace(" ", "\t"), *samples])
    )
    for pos in sorted(sites):
        ref, alt = alleles[pos]
        call = "1:5:15" if pos in low else "1:30:90"
        rows.append(
            "\t".join(
                [
                    "chrY",
                    str(pos),
                    ".",
                    ref,
                    alt,
                    ".",
                    "PASS",
                    ".",
                    "GT:DP:GQ",
                    *[call] * len(samples),
                ]
            )
        )
    return _index(path, rows), len(sites), len(low)


@pytest.mark.parametrize(("shallow", "loose"), [(0.4, True), (0.6, False), (1.0, False)])
def test_shallow_calls_count_only_when_half_the_sample_passes_without_them(
    tmp_path, shallow: float, loose: bool
) -> None:
    clf = _classifier()
    vcf, sites, low = _mixed_vcf(tmp_path / "s.vcf", clf, shallow)

    one, _ = clf._read_vcf_variants(vcf)

    assert len(one) == (sites if loose else sites - low)
    assert clf.read_batch(vcf, ["S1"])["S1"] == one


def test_each_sample_of_a_file_is_judged_alone(tmp_path) -> None:
    clf = _classifier()
    sites = {pos for pos, _ in clf.lineage_sites("R-L21")}
    deep, _, _ = _mixed_vcf(tmp_path / "deep.vcf", clf, 0.4, ("deep", "stray"))
    lines = gzip.decompress(deep.read_bytes()).decode().splitlines()
    # the second sample: the same calls, all shallow
    lines = [x if x.startswith("#") else x.rsplit("\t", 1)[0] + "\t1:5:15" for x in lines]
    deep = _index(tmp_path / "two.vcf", lines)

    batch = clf.read_batch(deep, ["deep", "stray"])

    assert (len(batch["deep"]), len(batch["stray"])) == (len(sites), 0)


@pytest.mark.parametrize(
    ("flags", "expected"),
    [
        ((), "NA"),
        (("--min-depth", "5", "--min-quality", "15"), "R-L21"),
        (("--min-depth", "5"), "NA"),
    ],
)
def test_classify_leaves_a_shallow_vcf_uncalled_unless_told_otherwise(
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
            "--min-depth",
            "5",
        ],
    )

    assert result.exit_code == 0, result.output
    record = json.loads(out.read_text())
    assert record["contamination_sites"] > 0
    assert record["contamination_rate"] == pytest.approx(0.25, abs=0.05)


@pytest.mark.parametrize(("flags", "sites"), [((), 0), (("--min-depth", "3"), 281)])
def test_contamination_needs_the_minimum_reads_where_a_call_has_no_depth(
    tmp_path, flags: tuple[str, ...], sites: int
) -> None:
    clf = _classifier()
    alleles = site_alleles(clf)
    positions = sorted({pos for pos, _ in clf.lineage_sites("R-L21")})
    rows = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"]),
    ]
    rows += [
        "\t".join(["chrY", str(p), ".", *alleles[p], ".", "PASS", ".", "GT:AD", "1:0,3"])
        for p in positions
    ]
    out = tmp_path / "out.json"

    result = CliRunner().invoke(
        cli.main,
        [
            "classify",
            str(_index(tmp_path / "s.vcf", rows)),
            "--tree",
            str(MINITREE_DIR / "tree.json"),
            "--snp-db",
            str(MINITREE_DIR / "snps_grch38.csv"),
            "--output",
            str(out),
            "--estimate-contamination",
            *flags,
        ],
    )

    assert result.exit_code == 0, result.output
    record = json.loads(out.read_text())
    assert (record["haplogroup"], record["contamination_sites"]) == ("R-L21", sites)
