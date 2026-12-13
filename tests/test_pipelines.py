"""
The Nextflow and Snakemake workflows in pipelines/ (task L6).

Neither workflow engine is needed here: these tests check that the workflows
only use options the CLI has, name files `yallhap download` writes, pin the
version being released, and that the one-run JSON+TSV output they rely on works.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

import yallhap
from yallhap import cli, report
from yallhap.classifier import HaplogroupClassifier

ROOT = Path(__file__).parent.parent
PIPELINES = ROOT / "pipelines"
WORKFLOW_FILES = [
    PIPELINES / "nextflow" / "main.nf",
    PIPELINES / "nextflow" / "modules" / "yallhap.nf",
    PIPELINES / "nextflow" / "nextflow.config",
    PIPELINES / "snakemake" / "Snakefile",
    PIPELINES / "snakemake" / "config.yaml",
    PIPELINES / "snakemake" / "envs" / "yallhap.yaml",
]
ALL_FILES = [
    *WORKFLOW_FILES,
    PIPELINES / "nextflow" / "README.md",
    PIPELINES / "snakemake" / "README.md",
]
TREE = str(MINITREE_DIR / "tree.json")
SNPS = str(MINITREE_DIR / "snps_grch38.csv")


def _run_pin_check(root: Path) -> subprocess.CompletedProcess[str]:
    script = ROOT / "scripts" / "check_pipeline_pins.py"
    return subprocess.run(
        [sys.executable, str(script), "--root", str(root)], capture_output=True, text=True
    )


def _options(command: str) -> set[str]:
    return {opt for param in cli.main.commands[command].params for opt in param.opts}


def _invocations(text: str, command: str) -> list[str]:
    """The text of each `yallhap <command> ...` call, up to the end of its shell command."""
    return re.findall(rf"yallhap {command}\b(.*?)(?:\"\"\"|\n\s*\n)", text, re.S)


class TestWorkflowsMatchTheCli:
    @pytest.mark.parametrize("path", [WORKFLOW_FILES[1], WORKFLOW_FILES[3]], ids=lambda p: p.name)
    def test_only_uses_options_the_cli_has(self, path: Path) -> None:
        """Every --option written in a workflow exists on the command it is passed to."""
        text = path.read_text()
        used = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]*(?![\w-])", text))
        workflow_engine_options = {"--use-conda", "--cores"}
        known = _options("classify") | _options("batch") | _options("download")

        assert used - workflow_engine_options <= known, sorted(used - known)
        for command in ("classify", "batch", "download"):
            for call in _invocations(text, command):
                in_call = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]*(?![\w-])", call))
                assert in_call <= _options(command), f"yallhap {command}: {sorted(in_call)}"

    def test_workflows_call_classify(self) -> None:
        for path in (WORKFLOW_FILES[1], WORKFLOW_FILES[3]):
            assert _invocations(path.read_text(), "classify"), path.name

    @pytest.mark.parametrize("path", ALL_FILES, ids=lambda p: f"{p.parent.name}/{p.name}")
    def test_names_only_files_download_writes(self, path: Path) -> None:
        text = path.read_text()
        assert "ybrowse_snps.csv" not in text
        assert "ybrowse_snps_hg19" not in text

    @pytest.mark.parametrize("path", ALL_FILES, ids=lambda p: f"{p.parent.name}/{p.name}")
    def test_names_no_unpublished_image_or_placeholder(self, path: Path) -> None:
        text = path.read_text()
        assert "yallhap/yallhap" not in text
        assert "trianglegrrl/yallhap:" not in text
        assert "yourusername" not in text
        assert "qc4" not in text

    def test_pins_the_version_being_released(self) -> None:
        result = _run_pin_check(ROOT)

        assert result.returncode == 0, result.stderr
        assert yallhap.__version__ in result.stdout

    @pytest.mark.parametrize(
        "relative",
        [
            "nextflow/modules/yallhap.nf",
            "nextflow/nextflow.config",
            "snakemake/envs/yallhap.yaml",
        ],
    )
    def test_pin_check_catches_a_forgotten_bump(self, relative: str, tmp_path: Path) -> None:
        """A release that bumps only the package fails on whichever pin it left behind."""
        shutil.copytree(PIPELINES, tmp_path / "pipelines")
        (tmp_path / "src" / "yallhap").mkdir(parents=True)
        (tmp_path / "src" / "yallhap" / "__init__.py").write_text('__version__ = "9.9.9"\n')
        assert _run_pin_check(tmp_path).returncode == 1  # all three still pin the old one
        for other in (
            PIPELINES / "nextflow" / "modules" / "yallhap.nf",
            PIPELINES / "nextflow" / "nextflow.config",
            PIPELINES / "snakemake" / "envs" / "yallhap.yaml",
        ):
            if not str(other).endswith(relative):
                path = tmp_path / "pipelines" / other.relative_to(PIPELINES)
                path.write_text(path.read_text().replace(yallhap.__version__, "9.9.9"))

        result = _run_pin_check(tmp_path)

        assert result.returncode == 1
        assert result.stderr.splitlines()
        assert all(line.startswith(relative) for line in result.stderr.splitlines()), result.stderr

    def test_the_stub_writes_the_columns_classify_writes(self) -> None:
        """`nextflow -stub` is the CI check of the wiring, so its TSV has the real header."""
        stub = WORKFLOW_FILES[1].read_text().split("stub:")[1]
        (header,) = re.findall(r"printf '(sample[^']*?)(?:\\\\n)?' >", stub)

        assert header.split("\\\\t") == report.CALL_COLUMNS

    def test_classify_runs_once_per_sample(self) -> None:
        """Each sample used to be classified twice, once per output format."""
        for path in (WORKFLOW_FILES[1], WORKFLOW_FILES[3]):
            calls = _invocations(path.read_text(), "classify")
            assert len(calls) == 1, path.name
            assert "--tsv-out" in calls[0], path.name

    def test_a_no_call_does_not_fail_the_job(self) -> None:
        """classify exits 1 for NA after writing the result; one NA must not stop a cohort."""
        for path in (WORKFLOW_FILES[1], WORKFLOW_FILES[3]):
            (call,) = _invocations(path.read_text(), "classify")
            # ... and only when the result was written: other things can exit 1
            assert re.search(r"\|\| \{+ \[ \\?\$\? -eq 1 \] && \[ -s ", call), path.name

    @pytest.mark.parametrize("path", [WORKFLOW_FILES[0], WORKFLOW_FILES[3]], ids=lambda p: p.name)
    def test_sample_ids_are_held_to_safe_characters(self, path: Path) -> None:
        """sample_id names files and reaches the shell."""
        assert "[A-Za-z0-9._-]+" in path.read_text()

    def test_nextflow_quotes_what_it_passes_to_the_shell(self) -> None:
        (call,) = _invocations(WORKFLOW_FILES[1].read_text(), "classify")

        for value in ("input_file", "tree", "snp_db"):
            assert f"${{q({value})}}" in call
        assert "q(sample_name)" in WORKFLOW_FILES[1].read_text()

    def test_snakemake_config_keys_are_all_read(self) -> None:
        keys = re.findall(r"^([a-z_]+):", WORKFLOW_FILES[4].read_text(), re.M)
        snakefile = WORKFLOW_FILES[3].read_text()
        assert keys
        for key in keys:
            assert f'"{key}"' in snakefile, f"config key {key} is never read"

    def test_nextflow_params_are_all_used(self) -> None:
        config = WORKFLOW_FILES[2].read_text()
        block = re.search(r"\nparams \{(.*?)\n\}", config, re.S).group(1)
        names = re.findall(r"^\s+([a-z_]+)\s*=", block, re.M)
        used = "".join(path.read_text() for path in WORKFLOW_FILES[:3])
        assert names
        for name in names:
            assert len(re.findall(rf"params\.{name}\b", used)) >= 1, f"params.{name} is never used"


@pytest.fixture(scope="module")
def vcf(tmp_path_factory) -> Path:
    clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
    calls = {"S1": true_calls(clf, "R-L21")}
    return write_vcf(tmp_path_factory.mktemp("tsvout") / "s.vcf.gz", site_alleles(clf), calls)


class TestTsvOut:
    """`classify --tsv-out` writes the TSV row beside the main output, from one run."""

    def _run(self, *args: str):
        return CliRunner().invoke(cli.main, ["classify", *args, "-t", TREE, "-s", SNPS])

    def test_writes_both_outputs(self, vcf: Path, tmp_path: Path) -> None:
        out, tsv = tmp_path / "s.json", tmp_path / "s.tsv"

        result = self._run(
            str(vcf),
            "-o",
            str(out),
            "--tsv-out",
            str(tsv),
            "--isogg-db",
            str(MINITREE_DIR / "isogg_grch38.txt"),
        )

        assert result.exit_code == 0, result.output
        data = json.loads(out.read_text())
        header, row = (line.split("\t") for line in tsv.read_text().splitlines())
        fields = dict(zip(header, row, strict=True))
        assert fields["haplogroup"] == data["haplogroup"] == "R-L21"
        assert fields["isogg_haplogroup"] == data["isogg_haplogroup"]
        assert header[: len(report.CALL_COLUMNS)] == report.CALL_COLUMNS

    def test_is_written_for_a_no_call_too(self, tmp_path: Path) -> None:
        clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
        empty = write_vcf(tmp_path / "e.vcf.gz", site_alleles(clf), {"S1": {}})
        tsv = tmp_path / "e.tsv"

        result = self._run(str(empty), "-o", str(tmp_path / "e.json"), "--tsv-out", str(tsv))

        assert result.exit_code == 1
        assert tsv.read_text().splitlines()[1].split("\t")[1] == "NA"

    def test_unwritable_path_fails_before_the_run(self, vcf: Path, tmp_path: Path) -> None:
        result = self._run(str(vcf), "--tsv-out", str(tmp_path / "missing" / "s.tsv"))

        assert result.exit_code == 2
        assert "Loading tree" not in result.output

    def test_refuses_the_same_file_for_both_outputs(self, vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "s.json"

        result = self._run(str(vcf), "-o", str(out), "--tsv-out", str(out))

        assert result.exit_code == 2
        assert "--tsv-out" in result.output
        assert not out.exists()

    def test_refuses_a_directory(self, vcf: Path, tmp_path: Path) -> None:
        result = self._run(str(vcf), "--tsv-out", str(tmp_path))

        assert result.exit_code == 2
        assert "directory" in result.output
