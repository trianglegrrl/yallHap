"""
Task I2: `yallhap classify` reads its input once, and its extra fields are typed.

--estimate-contamination used to read the VCF again, or pile up the BAM again
(~21 s at 30x), through the private `_read_variants`. Now the call and the
estimate use the one read, and what classify writes beside the call is a
`ClassifyExtras` rather than a loose dict.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result
from minitree import (
    MINITREE_DIR,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_bam,
    write_vcf,
)

from yallhap import cli
from yallhap.bam import BAMReader
from yallhap.classifier import HaplogroupClassifier
from yallhap.contamination import ContaminationResult
from yallhap.report import CONTAMINATION_FIELDS, ClassifyExtras, IsoggLabel
from yallhap.vcf import VCFReader

TREE = str(MINITREE_DIR / "tree.json")
DB38 = str(MINITREE_DIR / "snps_grch38.csv")


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")


@pytest.fixture(scope="module")
def vcf(clf: HaplogroupClassifier, tmp_path_factory: pytest.TempPathFactory) -> Path:
    out = tmp_path_factory.mktemp("vcf") / "s.vcf.gz"
    calls = true_calls(clf, "R-L21")
    return write_vcf(out, site_alleles(clf), {"S1": calls}, contamination=0.1)


@pytest.fixture(scope="module")
def bam(clf: HaplogroupClassifier, tmp_path_factory: pytest.TempPathFactory) -> Path:
    out = tmp_path_factory.mktemp("bam") / "s.bam"
    return write_bam(out, site_alleles(clf), true_calls(clf, "R-L21"), contamination=0.1)


def _classify(path: Path, *args: str) -> Result:
    argv = ["classify", str(path), "-t", TREE, "-s", DB38, "--estimate-contamination", *args]
    return CliRunner().invoke(cli.main, argv)


def _count(monkeypatch: pytest.MonkeyPatch, owner: type, name: str) -> list[int]:
    """Count calls to owner.name, still calling it."""
    calls: list[int] = []
    real = getattr(owner, name)

    def counted(*args: object, **kwargs: object) -> object:
        calls.append(1)
        return real(*args, **kwargs)

    monkeypatch.setattr(owner, name, counted)
    return calls


class TestOneRead:
    def test_contamination_on_a_bam_runs_one_pileup(
        self, bam: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        pileups = _count(monkeypatch, BAMReader, "get_variants_at_snp_positions")
        res = _classify(bam)

        assert res.exit_code == 0, res.output
        assert json.loads(res.stdout)["contamination_rate"] is not None
        assert len(pileups) == 1

    def test_contamination_on_a_vcf_reads_it_once(
        self, vcf: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        opens = _count(monkeypatch, VCFReader, "__enter__")
        res = _classify(vcf, "--format", "tsv")

        assert res.exit_code == 0, res.output
        assert len(opens) == 1

    def test_the_cli_uses_no_private_reader(self) -> None:
        assert "._read_variants(" not in Path(cli.__file__).read_text()


class TestTheReadersCallAsTheClassifyMethodsDo:
    def test_a_vcf(self, clf: HaplogroupClassifier, vcf: Path) -> None:
        variants, sample = clf.read_vcf_variants(vcf)

        assert sample == "S1"
        assert clf.classify_variants(variants, sample) == clf.classify(vcf)

    def test_a_named_sample(self, clf: HaplogroupClassifier, vcf: Path) -> None:
        assert clf.read_vcf_variants(vcf, "S1")[1] == "S1"

    def test_a_bam(self, clf: HaplogroupClassifier, bam: Path) -> None:
        variants, sample = clf.read_bam_variants(bam)

        assert clf.classify_bam_variants(variants, sample) == clf.classify_from_bam(bam)

    def test_a_bam_below_the_depth_floor(self, bam: Path) -> None:
        deep = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), min_depth=50)
        variants, sample = deep.read_bam_variants(bam)

        assert variants
        assert deep.classify_bam_variants(variants, sample).haplogroup == "NA"


class TestClassifyExtras:
    WHOLE = ContaminationResult(0.1, 0.05, 0.2, 30, 300)
    DEEP = ContaminationResult(0.12, 0.04, 0.3, 5, 50)

    def test_it_is_frozen(self) -> None:
        extras = ClassifyExtras(branch_p_value=0.001, branch_error_rate=0.05, min_path_derived=3)

        with pytest.raises(AttributeError):
            extras.min_path_derived = 1  # type: ignore[misc]

    def test_the_fields_in_output_order(self) -> None:
        extras = ClassifyExtras(
            branch_p_value=0.001,
            branch_error_rate=0.05,
            min_path_derived=3,
            isogg=IsoggLabel("R1b1a1b1a1a2c1", "exact"),
            contamination=(self.WHOLE, self.DEEP),
        )

        assert extras.as_dict() == {
            "branch_p_value": 0.001,
            "branch_error_rate": 0.05,
            "min_path_derived": 3,
            "isogg_haplogroup": "R1b1a1b1a1a2c1",
            "isogg_status": "exact",
            "contamination_rate": 0.1,
            "contamination_ci_low": 0.05,
            "contamination_ci_high": 0.2,
            "contamination_sites": 30,
            "contamination_reads": 300,
            "contamination_deep_rate": 0.12,
            "contamination_deep_ci_low": 0.04,
            "contamination_deep_ci_high": 0.3,
            "contamination_deep_sites": 5,
        }
        assert list(extras.as_dict())[5:] == list(CONTAMINATION_FIELDS)

    def test_isogg_asked_for_without_a_label_writes_none(self) -> None:
        extras = ClassifyExtras(0.001, 0.05, 3, isogg=IsoggLabel(None, None))

        assert extras.as_dict()["isogg_haplogroup"] is None
        assert "contamination_rate" not in extras.as_dict()

    def test_without_isogg_or_contamination_only_the_options(self) -> None:
        assert list(ClassifyExtras(0.001, 0.05, 3).as_dict()) == [
            "branch_p_value",
            "branch_error_rate",
            "min_path_derived",
        ]
