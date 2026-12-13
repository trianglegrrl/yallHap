"""
The README, the docs and the CLI reference are held to the code (tasks D1, D8).

docs/cli.md is generated from --help; the exit codes, output example and column
lists in docs/output.md are compared with what the code writes.
"""

from __future__ import annotations

import ast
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

from yallhap import __version__, cli
from yallhap.classifier import HaplogroupClassifier

REPO = Path(__file__).parent.parent
README = (REPO / "README.md").read_text()
DOCS = REPO / "docs"
#: The prose docs: the README and every hand-written file in docs/ (cli.md is generated)
PROSE = {
    "README.md": README,
    **{
        f"docs/{name}": (DOCS / name).read_text()
        for name in ("guide.md", "output.md", "python-api.md")
        if (DOCS / name).exists()
    },
}
TREE = str(MINITREE_DIR / "tree.json")
SNPS = str(MINITREE_DIR / "snps_grch38.csv")


def _renderer():
    script = REPO / "scripts" / "render_cli_reference.py"
    spec = importlib.util.spec_from_file_location("render_cli_reference", script)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _doc(name: str) -> str:
    """A hand-written doc by its path from the repository root."""
    return (REPO / name).read_text()


def _slug(heading: str) -> str:
    """GitHub's anchor for a heading."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


def _section(heading: str, text: str = README) -> str:
    """The text under a heading, up to the next heading of the same or a higher level."""
    level = len(heading) - len(heading.lstrip("#"))
    lines = text.split("\n")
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

        for command in (
            "classify",
            "batch",
            "download",
            "bundle",
            "bundle create",
            "install-skill",
        ):
            assert f"\n## `yallhap {command}`\n" in reference

    def test_readme_links_to_it_instead_of_copying_it(self) -> None:
        assert "(https://github.com/trianglegrrl/yallHap/blob/main/docs/cli.md)" in README
        assert "--min-depth INTEGER" not in README


class TestReadmeLinksTheDocs:
    """D8: the README is short and the reference lives in docs/."""

    @pytest.mark.parametrize(
        "path",
        [
            "docs/guide.md",
            "docs/output.md",
            "docs/python-api.md",
            "docs/cli.md",
            "docs/validation/",
        ],
    )
    def test_links_each_doc(self, path) -> None:
        assert f"https://github.com/trianglegrrl/yallHap/blob/main/{path}" in README or (
            f"https://github.com/trianglegrrl/yallHap/tree/main/{path}" in README
        ), path


class TestDocsMatchTheCode:
    def test_exit_codes(self) -> None:
        documented = {
            int(code)
            for code in re.findall(
                r"^\| (\d+) \|", _section("## Exit codes", _doc("docs/output.md")), re.M
            )
        }
        in_help = {int(code) for code in re.findall(r"^  (\d+) ", cli.EXIT_CODES_HELP, re.M)}

        assert documented == in_help == {0, 1, 2, 10, 11, 99, 130}

    def test_exit_code_meanings_agree(self) -> None:
        """K10: the table and --help say the same thing about each code."""
        rows = re.findall(
            r"^\| (\d+) \| (.+) \|$", _section("## Exit codes", _doc("docs/output.md")), re.M
        )
        helps = re.findall(r"^  (\d+)\s+(.+)$", cli.EXIT_CODES_HELP, re.M)
        keyword = {
            "0": "success",
            "1": "no call",
            "2": "usage error",
            "10": "missing",
            "11": "invalid input",
            "99": "internal error",
            "130": "interrupted",
        }

        assert [code for code, _ in rows] == [code for code, _ in helps] == list(keyword)
        for (code, in_doc), (_, in_help) in zip(rows, helps, strict=True):
            assert keyword[code] in in_doc.lower(), code
            assert keyword[code] in in_help.lower(), code

    def test_every_code_the_source_exits_with_is_documented(self) -> None:
        """K10: the sys.exit calls and EXIT_* constants use exactly the documented codes."""
        documented = {
            int(c)
            for c in re.findall(
                r"^\| (\d+) \|", _section("## Exit codes", _doc("docs/output.md")), re.M
            )
        }
        used: set[int] = set()
        for path in (REPO / "src" / "yallhap").glob("*.py"):
            tree = ast.parse(path.read_text())
            constants = {
                t.id: n.value.value
                for n in ast.walk(tree)
                if isinstance(n, ast.Assign)
                and isinstance(n.value, ast.Constant)
                and isinstance(n.value.value, int)
                for t in n.targets
                if isinstance(t, ast.Name) and t.id.startswith("EXIT_")
            }
            for n in ast.walk(tree):
                if (
                    isinstance(n, ast.Call)
                    and ast.unparse(n.func) == "sys.exit"
                    and n.args
                    and not (isinstance(n.args[0], ast.Name) and n.args[0].id == "code")
                ):
                    arg = n.args[0]
                    used.add(
                        constants[arg.id] if isinstance(arg, ast.Name) else ast.literal_eval(arg)
                    )
            used |= set(constants.values())

        assert used <= documented
        assert documented - used == set()

    def test_json_example_has_the_fields_a_result_has(self, inputs, tmp_path) -> None:
        example = json.loads(
            re.search(
                r"```json\n(.*?)```", _section("## JSON (default)", _doc("docs/output.md")), re.S
            ).group(1)
        )
        code, actual, _ = _classify(tmp_path, str(inputs["vcf"]))

        assert code == 0
        assert list(example) == list(actual)
        for nested in ("snp_stats", "quality_scores", "reference_data"):
            assert list(example[nested]) == list(actual[nested]), nested
        assert example["yallhap_version"] == actual["yallhap_version"] == __version__

    def test_tsv_examples_have_the_columns_written(self) -> None:
        lines = [line for text in PROSE.values() for line in text.splitlines()]
        headers = [line.split("\t") for line in lines if line.startswith("sample\t")]
        batch_headers = [line.split("\t") for line in lines if line.startswith("input\t")]

        assert headers == [cli.CALL_COLUMNS]
        assert batch_headers == [cli.BATCH_COLUMNS]

    def test_names_the_files_download_writes(self) -> None:
        section = _section("## Reference data", _doc("docs/guide.md"))

        for name in (
            "yfull_tree.json",
            "ybrowse_snps_grch38.csv",
            "ybrowse_snps_grch37.csv",
            "isogg_snps_grch38.txt",
            "MANIFEST.json",
        ):
            assert name in section, name

    def test_python_example_uses_the_loader_that_reads_ybrowse_files(self) -> None:
        section = _doc("docs/python-api.md")

        assert "SNPDatabase.load(" in section
        for name, text in PROSE.items():
            assert "from_csv" not in text, name

    def test_documents_bam_input(self) -> None:
        assert "sample.bam" in _section("### BAM input", _doc("docs/guide.md"))

    def test_does_not_advertise_an_image_that_is_not_published(self) -> None:
        assert "docker pull" not in README


class TestBamMessages:
    """D2: --sample has no effect on a BAM, and the progress line was missing a space."""

    def test_sample_option_is_reported_as_unused(self, inputs, tmp_path) -> None:
        code, result, printed = _classify(tmp_path, str(inputs["bam"]), "--sample", "OTHER")

        assert code == 0
        assert result["sample"] == "SAMPLE1"
        assert "--sample is ignored for BAM input" in printed

    def test_damage_rescale_is_reported_as_unused(self, inputs, tmp_path) -> None:
        # A8b: a BAM pileup has no genotype quality to rescale
        code, _, printed = _classify(tmp_path, str(inputs["bam"]), "--damage-rescale", "moderate")

        assert code == 0
        assert "--damage-rescale is ignored for BAM input" in printed

    def test_progress_line(self, inputs, tmp_path) -> None:
        _, _, printed = _classify(tmp_path, str(inputs["bam"]))

        assert f"Classifying {inputs['bam']} (BAM)..." in printed


class TestLinks:
    """D8: a moved section keeps working links."""

    @pytest.mark.parametrize(
        "name",
        ["docs/guide.md", "docs/output.md", "docs/python-api.md", "docs/validation/README.md"],
    )
    def test_relative_links_in_docs_resolve(self, name) -> None:
        page = REPO / name
        targets = re.findall(r"\]\((?!https?:|#|mailto:)([^)#\s]+)", page.read_text())

        assert [t for t in targets if not (page.parent / t).exists()] == []

    @pytest.mark.parametrize(
        "name",
        ["docs/guide.md", "docs/output.md", "docs/python-api.md", "docs/validation/README.md"],
    )
    def test_anchors_name_a_heading(self, name) -> None:
        page = REPO / name
        bad = []
        for target, anchor in re.findall(
            r"\]\((?!https?:)([^)#\s]*)#([^)\s]+)\)", page.read_text()
        ):
            linked = page.parent / target if target else page
            slugs = {_slug(h) for h in re.findall(r"^#+ (.+)$", linked.read_text(), re.M)}
            if anchor not in slugs:
                bad.append(f"{target}#{anchor}")

        assert bad == []

    def test_readme_links_are_absolute(self) -> None:
        """README.md is the PyPI page, where a relative link breaks."""
        relative = re.findall(r"\]\((?!https?:|#)([^)]+)\)", README)

        assert relative == []


def test_readme_quotes_the_published_call_for_hg00096() -> None:
    """D8: "A quick look" quotes a real call, from the 1000 Genomes validation run."""
    rows = (REPO / "results" / "1kg_phase3" / "calls.tsv").read_text().splitlines()
    header = rows[0].split("\t")
    row = dict(
        zip(header, next(r for r in rows if r.startswith("HG00096\t")).split("\t"), strict=True)
    )

    assert f"For HG00096 the heuristic calls {row['heuristic.call']}, one level below" in README
    assert (row["heuristic.relation"], row["heuristic.depth_difference"]) == ("descendant", "1")
