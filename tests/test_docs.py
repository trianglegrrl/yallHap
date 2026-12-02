"""
The README and the CLI reference are held to the code (task D1).

docs/cli.md is generated from --help; the README's exit codes, output example
and column lists are compared with what the code writes.
"""

from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path

import pytest
from click.testing import CliRunner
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
from yallhap.classifier import HaplogroupClassifier

REPO = Path(__file__).parent.parent
README = (REPO / "README.md").read_text()
TREE = str(MINITREE_DIR / "tree.json")
SNPS = str(MINITREE_DIR / "snps_grch38.csv")


def _renderer():
    script = REPO / "scripts" / "render_cli_reference.py"
    spec = importlib.util.spec_from_file_location("render_cli_reference", script)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _section(heading: str) -> str:
    """The README text under a heading, up to the next heading of the same or a higher level."""
    level = len(heading) - len(heading.lstrip("#"))
    lines = README.split("\n")
    body: list[str] = []
    fenced = False
    for line in lines[lines.index(heading) + 1 :]:
        if line.startswith("```"):
            fenced = not fenced
        elif not fenced and re.match(rf"#{{1,{level}}} ", line):
            break
        body.append(line)
    return "\n".join(body)


@pytest.fixture(scope="module")
def inputs(tmp_path_factory) -> dict[str, Path]:
    clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
    folder = tmp_path_factory.mktemp("docs")
    calls = true_calls(clf, "R-L21")
    return {
        "vcf": write_vcf(folder / "s1.vcf.gz", site_alleles(clf), {"SAMPLE1": calls}),
        "bam": write_bam(folder / "s1.bam", site_alleles(clf), calls, sample="SAMPLE1"),
    }


def _classify(tmp_path: Path, *args: str) -> tuple[int, dict, str]:
    """Run `yallhap classify`; returns (exit code, the JSON result, everything printed)."""
    out = tmp_path / "result.json"
    result = CliRunner().invoke(
        cli.main, ["classify", *args, "-t", TREE, "-s", SNPS, "-o", str(out)]
    )
    return result.exit_code, json.loads(out.read_text()), result.output


class TestCliReference:
    def test_is_what_help_prints_now(self) -> None:
        rendered = _renderer().render()

        assert (
            REPO / "docs" / "cli.md"
        ).read_text() == rendered, (
            "docs/cli.md is out of date: run python scripts/render_cli_reference.py"
        )

    def test_covers_every_command(self) -> None:
        reference = (REPO / "docs" / "cli.md").read_text()

        for command in ("classify", "batch", "download", "bundle", "bundle create"):
            assert f"\n## `yallhap {command}`\n" in reference

    def test_readme_links_to_it_instead_of_copying_it(self) -> None:
        assert "(docs/cli.md)" in _section("## CLI Reference")
        assert "--min-depth INTEGER" not in README


class TestReadmeMatchesTheCode:
    def test_exit_codes(self) -> None:
        documented = {
            int(code) for code in re.findall(r"^\| (\d+) \|", _section("## Exit Codes"), re.M)
        }
        in_help = {int(code) for code in re.findall(r"^  (\d+) ", cli.EXIT_CODES_HELP, re.M)}

        assert documented == in_help == {0, 1, 2, 10, 11, 99, 130}

    def test_json_example_has_the_fields_a_result_has(self, inputs, tmp_path) -> None:
        example = json.loads(
            re.search(r"```json\n(.*?)```", _section("### JSON (default)"), re.S).group(1)
        )
        code, actual, _ = _classify(tmp_path, str(inputs["vcf"]))

        assert code == 0
        assert list(example) == list(actual)
        for nested in ("snp_stats", "quality_scores", "reference_data"):
            assert list(example[nested]) == list(actual[nested]), nested

    def test_tsv_examples_have_the_columns_written(self) -> None:
        headers = [line.split("\t") for line in README.splitlines() if line.startswith("sample\t")]
        batch_headers = [
            line.split("\t") for line in README.splitlines() if line.startswith("input\t")
        ]

        assert headers == [cli.CALL_COLUMNS]
        assert batch_headers == [cli.BATCH_COLUMNS]

    def test_names_the_files_download_writes(self) -> None:
        section = _section("### 1. Download reference data")

        for name in (
            "yfull_tree.json",
            "ybrowse_snps_grch38.csv",
            "ybrowse_snps_grch37.csv",
            "isogg_snps_grch38.txt",
            "MANIFEST.json",
        ):
            assert name in section, name

    def test_python_example_uses_the_loader_that_reads_ybrowse_files(self) -> None:
        section = _section("## Python API")

        assert "SNPDatabase.load(" in section
        assert "from_csv" not in README

    def test_documents_bam_input(self) -> None:
        assert "sample.bam" in _section("### BAM Input")

    def test_does_not_advertise_an_image_that_is_not_published(self) -> None:
        assert "docker pull" not in README


class TestBamMessages:
    """D2: --sample has no effect on a BAM, and the progress line was missing a space."""

    def test_sample_option_is_reported_as_unused(self, inputs, tmp_path) -> None:
        code, result, printed = _classify(tmp_path, str(inputs["bam"]), "--sample", "OTHER")

        assert code == 0
        assert result["sample"] == "SAMPLE1"
        assert "--sample is ignored for BAM input" in printed

    def test_progress_line(self, inputs, tmp_path) -> None:
        _, _, printed = _classify(tmp_path, str(inputs["bam"]))

        assert f"Classifying {inputs['bam']} (BAM)..." in printed
