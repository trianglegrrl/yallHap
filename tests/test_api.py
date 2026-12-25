"""The package-level Python API: SNPDatabase.load and yallhap.classify (tasks D6, I3)."""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

import yallhap
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNPDatabase

TREE = MINITREE_DIR / "tree.json"
SNPS = MINITREE_DIR / "snps_grch38.csv"


@pytest.fixture(scope="module")
def vcf(tmp_path_factory) -> Path:
    clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
    samples = {"S1": true_calls(clf, "R-L21"), "S2": true_calls(clf, "E-M2")}
    return write_vcf(tmp_path_factory.mktemp("api") / "s.vcf.gz", site_alleles(clf), samples)


class TestLoad:
    def test_detects_the_ybrowse_format(self) -> None:
        db = SNPDatabase.load(SNPS)

        assert len(db) == len(load_snp_db())
        assert db.positions["grch38"]

    def test_detects_the_simple_format(self, tmp_path: Path) -> None:
        path = tmp_path / "simple.csv"
        path.write_text(
            "name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup\n"
            "L21,M529,22157311,20577481,C,G,R-L21\n"
        )

        db = SNPDatabase.load(path)

        assert db.get_by_name("L21").get_position("grch38") == 20577481

    @pytest.mark.parametrize("content", ["", "<html><body>Not found</body></html>\n", "a,b\n1,2\n"])
    def test_refuses_a_file_with_no_positions(self, tmp_path: Path, content: str) -> None:
        path = tmp_path / "bad.csv"
        path.write_text(content)

        with pytest.raises(ValueError, match="No SNPs with positions"):
            SNPDatabase.load(path)


class TestClassify:
    def test_is_exported_and_takes_paths(self, vcf: Path) -> None:
        assert "classify" in yallhap.__all__

        call = yallhap.classify(vcf, TREE, SNPS)

        assert (call.sample, call.haplogroup) == ("S1", "R-L21")

    def test_takes_loaded_objects_and_a_sample(self, vcf: Path) -> None:
        call = yallhap.classify(vcf, load_tree(), load_snp_db(), sample="S2")

        assert (call.sample, call.haplogroup) == ("S2", "E-M2")

    def test_matches_the_classifier_with_the_cli_defaults(self, vcf: Path) -> None:
        expected = HaplogroupClassifier(
            load_tree(), load_snp_db(), reference="grch38", min_depth=10, min_quality=20
        ).classify(vcf)

        assert yallhap.classify(vcf, TREE, SNPS).to_dict() == expected.to_dict()

    def test_passes_engine_options_on(self, vcf: Path) -> None:
        call = yallhap.classify(vcf, TREE, SNPS, bayesian=True, prior="edge-length")

        assert call.confidence_type == "posterior"
        assert call.haplogroup == "R-L21"

    def test_ancient_relaxes_the_depth_and_quality_defaults(self, tmp_path: Path) -> None:
        clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
        shallow = write_vcf(
            tmp_path / "shallow.vcf.gz",
            site_alleles(clf),
            {"S1": true_calls(clf, "R-L21")},
            depth=1,
            quality=None,
        )

        assert yallhap.classify(shallow, TREE, SNPS).haplogroup == "NA"
        assert yallhap.classify(shallow, TREE, SNPS, ancient=True).haplogroup != "NA"
        assert yallhap.classify(shallow, TREE, SNPS, ancient=True, min_depth=10).haplogroup == "NA"

    def test_rejects_unknown_options(self, vcf: Path) -> None:
        with pytest.raises(TypeError):
            yallhap.classify(vcf, TREE, SNPS, ancient_level="high")  # type: ignore[call-arg]


@pytest.mark.parametrize(
    "option",
    [{"prior": "unifrom"}, {"damage_rescale": "hard"}, {"reference": "hg19"}],
    ids=lambda o: next(iter(o)),
)
def test_classify_rejects_unknown_option_values(option: dict[str, str], tmp_path: Path) -> None:
    """A misspelt prior used to run the edge-length prior without a word."""
    from minitree import load_snp_db, load_tree

    import yallhap

    with pytest.raises(ValueError, match=next(iter(option.values()))):
        yallhap.classify(tmp_path / "x.vcf.gz", load_tree(), load_snp_db(), **option)
