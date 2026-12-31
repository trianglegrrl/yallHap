"""
scripts/bam_coverage.py: which BAM files are well covered, as issue 12's rule defines it.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_bam

from yallhap.classifier import HaplogroupClassifier

SCRIPT = Path(__file__).parent.parent / "scripts" / "bam_coverage.py"
if not SCRIPT.is_file():
    pytest.skip("no scripts/ (running from the sdist)", allow_module_level=True)


def _load():
    spec = importlib.util.spec_from_file_location("bam_coverage", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside tracked code: a scored run refuses stray files
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.modules[spec.name] = module  # dataclasses looks the module up by name
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


cover = _load()


def test_sites_without_a_read_are_not_counted() -> None:
    assert cover.coverage([0, 0, None, 12, 3]) == cover.Coverage(with_reads=2, deep=1)


@pytest.mark.parametrize(
    ("depths", "well"),
    [
        ([10, 9], True),  # exactly half of the sites with a read have 10
        ([10, 9, 9], False),
        ([10, 10, 1], True),
        ([9] * 5, False),
        ([], False),  # no site has a read
        ([0, None], False),
    ],
)
def test_well_covered_is_at_least_half_of_the_sites_with_a_read_at_ten(
    depths: list[int | None], well: bool
) -> None:
    assert cover.coverage(depths).well_covered is well


def test_the_share_is_given_to_four_places_and_empty_without_reads() -> None:
    assert cover.row("S1", cover.coverage([10, 9, 9])) == "S1\t3\t1\t0.3333\tno"
    assert cover.row("S2", cover.coverage([10, 12])) == "S2\t2\t2\t1.0000\tyes"
    assert cover.row("S3", cover.coverage([])) == "S3\t0\t0\t\tno"


def test_the_constants_are_the_rule_of_issue_12() -> None:
    assert (cover.DEEP, cover.SHARE) == (10, 0.5)


def test_a_bam_is_counted_from_yallhaps_own_pileup(tmp_path: Path) -> None:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    bam = write_bam(tmp_path / "S1.chrY.bam", site_alleles(clf), true_calls(clf, "R-L21"))
    depths = [v.depth for v in clf.read_bam_variants(bam)[0].values()]
    expected = cover.coverage(depths)
    assert expected.with_reads > 0
    out = tmp_path / "coverage.tsv"
    code = cover.main(
        ["--tree", str(MINITREE_DIR / "tree.json")]
        + ["--snp-db", str(MINITREE_DIR / "snps_grch38.csv"), "--reference", "grch38"]
        + ["--out", str(out), str(bam)]
    )
    assert code == 0
    assert out.read_text(encoding="utf-8").splitlines() == [cover.HEADER, cover.row("S1", expected)]
