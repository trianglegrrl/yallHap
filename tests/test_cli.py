"""
Tests for CLI ancient mode and ISOGG output options.

Following TDD - these tests are written first, before implementation.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner

from yallhap.cli import main


@pytest.fixture
def runner() -> CliRunner:
    """Create a CLI test runner."""
    return CliRunner()


class TestTopLevelOptions:
    """--version and --help."""

    def test_version_option(self, runner: CliRunner) -> None:
        """--version shows version."""
        result = runner.invoke(main, ["--version"])
        assert result.exit_code == 0
        assert result.output.startswith("yallhap, version ")

    def test_help_option(self, runner: CliRunner) -> None:
        """--help shows help."""
        result = runner.invoke(main, ["--help"])
        assert result.exit_code == 0
        assert result.output.startswith("Usage:")


class TestExitCodes:
    """Tests for CLI exit code behavior.

    Exit codes should follow Unix conventions:
    - 0: Success (classification completed, regardless of confidence)
    - 1: Classification failed (NA result)
    - 10+: Various error conditions
    """

    @patch("yallhap.cli_common.Tree")
    @patch("yallhap.cli_classify._load_snp_database")
    @patch("yallhap.cli_classify.HaplogroupClassifier")
    def test_exit_code_zero_on_high_confidence(
        self,
        mock_classifier_cls: MagicMock,
        mock_load_snp_db: MagicMock,
        mock_tree_cls: MagicMock,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        """Exit code 0 for successful classification with high confidence."""
        vcf_path = tmp_path / "test.vcf"
        vcf_path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n")
        tree_path = tmp_path / "tree.json"
        tree_path.write_text("{}")
        snp_db_path = tmp_path / "snps.csv"
        snp_db_path.write_text("name,grch38_pos,ancestral,derived,haplogroup\n")

        mock_tree_cls.from_json.return_value = MagicMock()
        mock_load_snp_db.return_value = MagicMock()

        from yallhap.classifier import HaplogroupCall, QCScores, SNPStats

        mock_classifier = MagicMock()
        mock_classifier_cls.return_value = mock_classifier
        mock_classifier._read_vcf_variants.return_value = ({}, "test")
        mock_classifier.classify_variants.return_value = HaplogroupCall(
            sample="test",
            haplogroup="R1b",
            confidence=0.99,  # High confidence
            qc_scores=QCScores(),
            snp_stats=SNPStats(),
            path=["R", "R1b"],
        )

        result = runner.invoke(
            main,
            ["classify", str(vcf_path), "--tree", str(tree_path), "--snp-db", str(snp_db_path)],
        )
        assert result.exit_code == 0

    @patch("yallhap.cli_common.Tree")
    @patch("yallhap.cli_classify._load_snp_database")
    @patch("yallhap.cli_classify.HaplogroupClassifier")
    def test_exit_code_zero_on_low_confidence(
        self,
        mock_classifier_cls: MagicMock,
        mock_load_snp_db: MagicMock,
        mock_tree_cls: MagicMock,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        """Exit code 0 for successful classification even with low confidence.

        Low confidence is informational, not an error. Users should check
        the confidence value in the output, not rely on exit codes.
        """
        vcf_path = tmp_path / "test.vcf"
        vcf_path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n")
        tree_path = tmp_path / "tree.json"
        tree_path.write_text("{}")
        snp_db_path = tmp_path / "snps.csv"
        snp_db_path.write_text("name,grch38_pos,ancestral,derived,haplogroup\n")

        mock_tree_cls.from_json.return_value = MagicMock()
        mock_load_snp_db.return_value = MagicMock()

        from yallhap.classifier import HaplogroupCall, QCScores, SNPStats

        mock_classifier = MagicMock()
        mock_classifier_cls.return_value = mock_classifier
        mock_classifier._read_vcf_variants.return_value = ({}, "test")
        mock_classifier.classify_variants.return_value = HaplogroupCall(
            sample="test",
            haplogroup="Q-L472",
            confidence=0.74,  # Low confidence - should still exit 0
            qc_scores=QCScores(),
            snp_stats=SNPStats(),
            path=["Q", "Q-L472"],
        )

        result = runner.invoke(
            main,
            ["classify", str(vcf_path), "--tree", str(tree_path), "--snp-db", str(snp_db_path)],
        )
        assert result.exit_code == 0, f"Low confidence should exit 0, got {result.exit_code}"

    @patch("yallhap.cli_common.Tree")
    @patch("yallhap.cli_classify._load_snp_database")
    @patch("yallhap.cli_classify.HaplogroupClassifier")
    def test_exit_code_one_on_failed_classification(
        self,
        mock_classifier_cls: MagicMock,
        mock_load_snp_db: MagicMock,
        mock_tree_cls: MagicMock,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        """Exit code 1 for failed classification (NA result)."""
        vcf_path = tmp_path / "test.vcf"
        vcf_path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n")
        tree_path = tmp_path / "tree.json"
        tree_path.write_text("{}")
        snp_db_path = tmp_path / "snps.csv"
        snp_db_path.write_text("name,grch38_pos,ancestral,derived,haplogroup\n")

        mock_tree_cls.from_json.return_value = MagicMock()
        mock_load_snp_db.return_value = MagicMock()

        from yallhap.classifier import HaplogroupCall, QCScores, SNPStats

        mock_classifier = MagicMock()
        mock_classifier_cls.return_value = mock_classifier
        mock_classifier._read_vcf_variants.return_value = ({}, "test")
        mock_classifier.classify_variants.return_value = HaplogroupCall(
            sample="test",
            haplogroup="NA",  # Failed classification
            confidence=0.0,
            qc_scores=QCScores(),
            snp_stats=SNPStats(),
            path=[],
        )

        result = runner.invoke(
            main,
            ["classify", str(vcf_path), "--tree", str(tree_path), "--snp-db", str(snp_db_path)],
        )
        assert result.exit_code == 1


class TestBatchCommand:
    """Tests for batch command options."""

    def test_batch_help(self, runner: CliRunner) -> None:
        """batch command has help text."""
        result = runner.invoke(main, ["batch", "--help"])
        assert result.exit_code == 0
        assert "VCF" in result.output or "vcf" in result.output.lower()

    def test_download_help(self, runner: CliRunner) -> None:
        """download command has help text."""
        result = runner.invoke(main, ["download", "--help"])
        assert result.exit_code == 0
        assert "YFull" in result.output or "download" in result.output.lower()
