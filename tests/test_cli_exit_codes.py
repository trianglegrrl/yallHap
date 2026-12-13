"""
Task B5c: truncated input, out-of-range options and Ctrl-C exit with the codes in the
table (EXIT_CODES_HELP, docs/output.md), and each fails before the reference data loads.
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import pytest
from click.testing import CliRunner, Result
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap import bgzf, cli, skill_install
from yallhap.classifier import HaplogroupClassifier

TREE = str(MINITREE_DIR / "tree.json")
DB38 = str(MINITREE_DIR / "snps_grch38.csv")
LOADING = "Loading tree"


@pytest.fixture(scope="module")
def l21_vcf(tmp_path_factory: pytest.TempPathFactory) -> Path:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    out = tmp_path_factory.mktemp("vcf") / "l21.vcf.gz"
    return write_vcf(out, site_alleles(clf), {"S1": true_calls(clf, "R-L21")})


@pytest.fixture()
def truncated_vcf(l21_vcf: Path, tmp_path: Path) -> Path:
    """The fixture VCF cut short, with its (intact) index beside it."""
    cut = tmp_path / "cut.vcf.gz"
    data = l21_vcf.read_bytes()
    cut.write_bytes(data[: len(data) // 2])
    Path(f"{cut}.tbi").write_bytes(Path(f"{l21_vcf}.tbi").read_bytes())
    return cut


def _invoke(*args: str) -> Result:
    return CliRunner().invoke(cli.main, list(args))


def _classify(vcf: Path, *args: str) -> Result:
    return _invoke("classify", str(vcf), "-t", TREE, "-s", DB38, "-r", "grch38", *args)


def _batch(out: Path, *args: str) -> Result:
    return _invoke("batch", "-t", TREE, "-s", DB38, "-r", "grch38", "-o", str(out), *args)


def _error(res: Result) -> str:
    """The "Error: ..." line; the progress lines name the files too."""
    lines = [line for line in res.output.splitlines() if line.startswith("Error:")]
    assert len(lines) == 1, res.output
    return lines[0]


def _batch_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestTruncatedInput:
    def test_classify_exits_11_naming_the_file_before_loading(self, truncated_vcf: Path) -> None:
        res = _classify(truncated_vcf)

        assert res.exit_code == 11, res.output
        assert str(truncated_vcf) in _error(res)
        assert "truncated" in _error(res)
        assert LOADING not in res.output

    def test_batch_records_it_as_that_files_error(
        self, truncated_vcf: Path, l21_vcf: Path, tmp_path: Path
    ) -> None:
        out = tmp_path / "b.tsv"
        res = _batch(out, str(truncated_vcf), str(l21_vcf))

        assert res.exit_code == 1, res.output
        rows = _batch_rows(out)
        assert [r["status"] for r in rows] == ["error", "ok"]
        assert "truncated" in rows[0]["error"]

    def test_a_complete_bgzip_file_passes(self, l21_vcf: Path) -> None:
        bgzf.require_complete(l21_vcf)

    def test_plain_text_is_not_checked(self, tmp_path: Path) -> None:
        plain = tmp_path / "x.vcf"
        plain.write_text("##fileformat=VCFv4.2\n")
        bgzf.require_complete(plain)

    def test_plain_gzip_is_refused_as_not_bgzip(self, tmp_path: Path) -> None:
        gz = tmp_path / "x.vcf.gz"
        gz.write_bytes(gzip.compress(b"##fileformat=VCFv4.2\n"))
        with pytest.raises(ValueError, match="bgzip"):
            bgzf.require_complete(gz)


class TestBatchReadsVcfs:
    def test_a_bam_is_that_files_error_and_says_to_use_classify(
        self, l21_vcf: Path, tmp_path: Path
    ) -> None:
        bam = tmp_path / "x.bam"
        bam.write_bytes(b"BAM\1")
        out = tmp_path / "b.tsv"
        res = _batch(out, str(bam), str(l21_vcf))

        assert res.exit_code == 1, res.output
        rows = _batch_rows(out)
        assert [r["status"] for r in rows] == ["error", "ok"]
        assert rows[0]["error"] == (
            "batch reads VCFs, and x.bam is a BAM; classify it with "
            "'yallhap classify', one BAM at a time"
        )


CLASSIFY_OUT_OF_RANGE = [
    ("--min-depth", "-5"),
    ("--min-quality", "-1"),
    ("--min-base-quality", "-1"),
    ("--min-mapping-quality", "-1"),
    ("--error-rate", "1.5"),
    ("--error-rate", "0"),
    ("--error-rate", "0.5"),
]
BATCH_OUT_OF_RANGE = [
    ("--min-depth", "-5"),
    ("--min-quality", "-1"),
    ("--error-rate", "1.5"),
    ("--threads", "0"),
]


class TestOutOfRangeOptions:
    @pytest.mark.parametrize(("option", "value"), CLASSIFY_OUT_OF_RANGE)
    def test_classify_refuses_before_loading(self, l21_vcf: Path, option: str, value: str) -> None:
        res = _classify(l21_vcf, option, value)

        assert res.exit_code == 2, res.output
        assert option in res.output
        assert LOADING not in res.output

    @pytest.mark.parametrize(("option", "value"), BATCH_OUT_OF_RANGE)
    def test_batch_refuses_before_loading(
        self, l21_vcf: Path, tmp_path: Path, option: str, value: str
    ) -> None:
        res = _batch(tmp_path / "b.tsv", str(l21_vcf), option, value)

        assert res.exit_code == 2, res.output
        assert option in res.output
        assert "Processing" not in res.output

    @pytest.mark.parametrize(("option", "value"), [("--min-depth", "0"), ("--error-rate", "0.01")])
    def test_the_edges_inside_the_range_are_accepted(
        self, l21_vcf: Path, option: str, value: str
    ) -> None:
        assert _classify(l21_vcf, option, value).exit_code == 0


class TestTreeErrors:
    def test_a_broken_tree_is_invalid_input_naming_the_file(
        self, l21_vcf: Path, tmp_path: Path
    ) -> None:
        tree = tmp_path / "tree.json"
        tree.write_text("{not json")
        res = _invoke("classify", str(l21_vcf), "-t", str(tree), "-s", DB38, "-r", "grch38")

        assert res.exit_code == 11, res.output
        assert str(tree) in _error(res)

    def test_batch_names_the_tree_too(self, l21_vcf: Path, tmp_path: Path) -> None:
        tree = tmp_path / "tree.json"
        tree.write_text("[]")
        res = _invoke(
            "batch", str(l21_vcf), "-t", str(tree), "-s", DB38, "-r", "grch38",
            "-o", str(tmp_path / "b.tsv"),
        )  # fmt: skip

        assert res.exit_code == 11, res.output
        assert str(tree) in _error(res)


def _interrupt(*_args: object, **_kwargs: object) -> None:
    raise KeyboardInterrupt


class TestCtrlC:
    """Every command exits 130 on Ctrl-C, not click's 1 ("Aborted!")."""

    def test_download(self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
        monkeypatch.setattr(cli, "_download_bundle", _interrupt)
        res = _invoke("download", "-o", str(tmp_path), "--bundle", "https://example.org/b.json")

        assert res.exit_code == 130, res.output
        assert "Interrupted" in res.output

    def test_bundle_create(self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
        monkeypatch.setattr(cli, "create_bundle", _interrupt)
        res = _invoke(
            "bundle", "create", "--data-dir", str(tmp_path), "--name", "x",
            "--base-url", "https://example.org/",
        )  # fmt: skip

        assert res.exit_code == 130, res.output

    def test_install_skill(self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
        monkeypatch.setattr(skill_install, "_install", _interrupt)
        res = _invoke("install-skill", "--dest", str(tmp_path / "skill"))

        assert res.exit_code == 130, res.output


class TestDirectoryInputs:
    """A directory where a file belongs is a usage error, caught as click parses it."""

    def test_classify_given_a_directory_exits_2(self, tmp_path: Path) -> None:
        res = _classify(tmp_path)

        assert res.exit_code == 2, res.output
        assert "is a directory" in res.output

    def test_batch_given_a_directory_exits_2(self, l21_vcf: Path, tmp_path: Path) -> None:
        res = _batch(tmp_path / "b.tsv", str(l21_vcf), str(tmp_path))

        assert res.exit_code == 2, res.output
        assert "is a directory" in res.output
        assert not (tmp_path / "b.tsv").exists()

    @pytest.mark.parametrize("option", ["-t", "-s", "--isogg-db"])
    def test_a_directory_for_a_reference_file_exits_2(
        self, l21_vcf: Path, tmp_path: Path, option: str
    ) -> None:
        res = _classify(l21_vcf, option, str(tmp_path))

        assert res.exit_code == 2, res.output
        assert "is a directory" in res.output


class TestCtrlCUnderDebug:
    def _interrupted_classify(
        self, l21_vcf: Path, monkeypatch: pytest.MonkeyPatch, *debug: str
    ) -> Result:
        monkeypatch.setattr(cli.Tree, "from_json", _interrupt)
        return _invoke(*debug, "classify", str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38")

    def test_debug_shows_the_traceback_and_still_exits_130(
        self, l21_vcf: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        res = self._interrupted_classify(l21_vcf, monkeypatch, "--debug")

        assert res.exit_code == 130, res.output
        assert "Traceback (most recent call last):\n  File " in res.stderr  # joined intact
        assert "KeyboardInterrupt" in res.stderr
        assert res.stderr.splitlines()[-1] == "Interrupted"
        assert "Traceback" not in res.stdout and "Interrupted" not in res.stdout

    def test_without_debug_there_is_no_traceback(
        self, l21_vcf: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        res = self._interrupted_classify(l21_vcf, monkeypatch)

        assert res.exit_code == 130, res.output
        assert "Traceback" not in res.output
        assert res.stderr.splitlines()[-1] == "Interrupted"
        assert res.output.count("Interrupted") == 1
        assert "Interrupted" not in res.stdout

    def test_debug_traceback_in_a_command_without_its_own_handler(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        monkeypatch.setattr(skill_install, "_install", _interrupt)
        res = _invoke("--debug", "install-skill", "--dest", str(tmp_path / "skill"))

        assert res.exit_code == 130, res.output
        assert "Traceback" in res.output
