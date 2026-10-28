"""
Tests that every result records exactly which reference files produced it (task E3).

The tree release alone doesn't pin a result: YBrowse is regenerated daily and
the GRCh37 file is built locally, so results carry the sha256 of the tree, the
SNP file and any liftover chain.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupClassifier

FIXTURES = Path(__file__).parent / "fixtures"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_tree_keeps_its_full_sha256() -> None:
    assert load_tree().version_info["sha256"] == _sha256(MINITREE_DIR / "tree.json")


def test_snp_database_records_its_file() -> None:
    db = load_snp_db("grch38")

    assert db.source_name == "snps_grch38.csv"
    assert db.source_sha256 == _sha256(MINITREE_DIR / "snps_grch38.csv")


def test_t2t_lift_records_the_chain() -> None:
    chain = FIXTURES / "liftover" / "grch38-chm13v2.chrY.chain"
    db = load_snp_db("grch38")

    db.lift_to_t2t(chain, "grch38")

    assert db.lift_chains == {chain.name: _sha256(chain)}


def test_result_names_the_reference_files(tmp_path: Path) -> None:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38", min_depth=1)
    vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, "R-L21")})

    reference = clf.classify(vcf, "S1").to_dict()["reference_data"]

    assert reference["tree_sha256"] == _sha256(MINITREE_DIR / "tree.json")
    assert reference["yfull_release"] is None  # the fixture has no .version file
    assert reference["snp_db"] == "snps_grch38.csv"
    assert reference["snp_db_sha256"] == _sha256(MINITREE_DIR / "snps_grch38.csv")
    assert reference["snp_db_lifted_from"] is None
    assert reference["t2t_chains"] == {}
