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
import shlex
from pathlib import Path

import click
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

from yallhap import __version__, cli, report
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
        trees = [ast.parse(p.read_text()) for p in (REPO / "src" / "yallhap").glob("*.py")]
        # Over every module: a command may exit with a constant another module defines (I4)
        constants = {
            t.id: n.value.value
            for tree in trees
            for n in ast.walk(tree)
            if isinstance(n, ast.Assign)
            and isinstance(n.value, ast.Constant)
            and isinstance(n.value.value, int)
            for t in n.targets
            if isinstance(t, ast.Name) and t.id.startswith("EXIT_")
        }
        for tree in trees:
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

        assert headers == [report.CALL_COLUMNS]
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

    assert f"For HG00096 the heuristic calls {row['heuristic.call']}, six levels below" in README
    assert (row["heuristic.relation"], row["heuristic.depth_difference"]) == ("descendant", "6")


# Every doc a person or agent reads commands from; docs/cli.md is --help itself
COMMAND_DOCS = sorted(
    (
        {REPO / name for name in ("README.md", "VALIDATION_TESTING.md", "REFERENCE_DATA.md")}
        | {*DOCS.glob("*.md"), *(DOCS / "validation").glob("*.md")}
        | {*REPO.glob("pipelines/*/*.md"), *(REPO / "src" / "yallhap" / "skill").rglob("*.md")}
    )
    - {DOCS / "cli.md"}
)
SHELL_BLOCK = re.compile(r"```(?:bash|sh|shell|console|text|)\n(.*?)```", re.S)
# Where a shell line stops being yallhap's arguments
SHELL_END = re.compile(r"\s(?:\|\|?|&&|;|>|2>|<<)\s")


def _doc_commands(path: Path) -> list[str]:
    """The `yallhap ...` commands in a doc: in shell blocks, and in inline code."""
    text = path.read_text()
    lines = [
        line.strip().removeprefix("$ ")
        for block in SHELL_BLOCK.findall(text)
        for line in block.replace("\\\n", " ").splitlines()
    ]
    lines += re.findall(r"`(yallhap [^`]+)`", text)
    return [
        SHELL_END.split(line[line.index("yallhap") :])[0]
        for line in lines
        if re.match(r"(?:\S+=\S+\s+)*yallhap(?:\s|$)", line)
    ]


def _parse(command: str) -> None:
    """Parse a command line as the CLI would, without running it or opening its files."""
    args = [a for a in shlex.split(command)[1:] if a != "..."]
    group: click.Command = cli.main
    ctx = click.Context(group, info_name="yallhap")
    while True:
        _, rest, _ = group.make_parser(ctx).parse_args(args)
        # A placeholder such as <command> stands for any command
        if not isinstance(group, click.Group) or not rest or rest[0].startswith("<"):
            return
        sub = group.get_command(ctx, rest[0])
        if sub is None:
            raise click.UsageError(f"No such command {rest[0]!r}")
        ctx, group, args = click.Context(sub, parent=ctx, info_name=rest[0]), sub, rest[1:]


class TestDocCommands:
    """Every yallhap command the docs show parses: its commands and options exist."""

    def test_the_docs_have_commands(self) -> None:
        assert sum(len(_doc_commands(path)) for path in COMMAND_DOCS) >= 90

    @pytest.mark.parametrize("path", COMMAND_DOCS, ids=lambda p: str(p.relative_to(REPO)))
    def test_each_command_parses(self, path: Path) -> None:
        problems = []
        for command in _doc_commands(path):
            try:
                _parse(command)
            except click.ClickException as e:
                problems.append(f"{command}: {e.format_message()}")
        assert problems == []

    def test_a_wrong_option_is_caught(self) -> None:
        with pytest.raises(click.NoSuchOption):
            _parse("yallhap classify x.vcf.gz --no-such-option")
        with pytest.raises(click.UsageError, match="No such command"):
            _parse("yallhap clasify x.vcf.gz")
        with pytest.raises(click.NoSuchOption):
            _parse("yallhap bundle create --nmae x")
