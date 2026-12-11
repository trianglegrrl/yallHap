"""
Every ``yallhap`` command in the README, docs/ and the agent skill runs (D8, N1).

Each command runs in a temporary directory that holds small inputs under the names the
docs use, with the test tree and SNP databases in place of the downloaded files. A
command that needs the network or downloaded liftover chains is parsed only, so its
options and arguments are still checked.
"""

from __future__ import annotations

import glob
import re
import shlex
from collections.abc import Iterator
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

from yallhap import cli
from yallhap.classifier import HaplogroupClassifier

REPO = Path(__file__).parent.parent
DOCS = [
    "README.md",
    "docs/guide.md",
    "docs/output.md",
    "docs/python-api.md",
    "VALIDATION_TESTING.md",
    "src/yallhap/skill/SKILL.md",
    *sorted(
        p.relative_to(REPO).as_posix() for p in (REPO / "src/yallhap/skill/references").glob("*.md")
    ),
]
CODE_BLOCK = re.compile(r"```(?:bash|sh)\n(.*?)```", re.S)
#: Downloaded files the docs name, and the test files that stand in for them
STAND_INS = {
    "data/yfull_tree.json": MINITREE_DIR / "tree.json",
    "data/ybrowse_snps_grch38.csv": MINITREE_DIR / "snps_grch38.csv",
    "data/ybrowse_snps_grch37.csv": MINITREE_DIR / "snps_grch37.csv",
    # T2T commands are parsed only; parsing needs the file to exist
    "data/ybrowse_snps_t2t.csv": MINITREE_DIR / "snps_grch38.csv",
}
#: A command with one of these needs the network or downloaded chains: parsed, not run
PARSE_ONLY = ("yallhap download", "-r t2t", "--reference t2t", "install-skill")
#: Chromosome Y's length in GRCh37, which yallHap checks a GRCh37 VCF against
GRCH37_CHRY = 59373566


def _commands(text: str) -> Iterator[str]:
    """The ``yallhap`` command lines of ``text``'s bash blocks, continuations joined."""
    for block in CODE_BLOCK.findall(text):
        for line in block.replace("\\\n", " ").splitlines():
            command = re.sub(r"\s+", " ", line.strip())
            if command.startswith("yallhap "):
                yield command.split(" #")[0].strip()


def _documented() -> list[tuple[str, str]]:
    found = {(name, c) for name in DOCS for c in _commands((REPO / name).read_text())}
    return sorted(found)


def _write_inputs(folder: Path) -> None:
    """The input files the docs' commands name, called R-L21 by the test tree."""
    for reference, length in (("grch38", 57227415), ("grch37", GRCH37_CHRY)):
        clf = HaplogroupClassifier(load_tree(), load_snp_db(reference), reference=reference)
        alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
        sub = folder / reference
        (sub / "samples").mkdir(parents=True)
        names = ["sample", "ancient", "sample1", "sample2", "sample3", "samples/s1", "samples/s2"]
        names += ["HG00096.chrY", "I2457.chrY"]  # the README's and the skill's sample names
        for name in names:
            write_vcf(sub / f"{name}.vcf.gz", alleles, {"SAMPLE1": calls}, contig_length=length)
        write_vcf(
            sub / "multi_sample.vcf.gz",
            alleles,
            dict.fromkeys(("HG00096", "NA12878", "NA12891", "NA12892"), calls),
            contig_length=length,
        )
        if reference == "grch38":
            write_bam(sub / "sample.bam", alleles, calls, sample="SAMPLE1")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("documented")
    _write_inputs(folder)
    return folder


def _args(command: str) -> list[str]:
    """The command's arguments with stand-ins for downloads; ``...`` names the tree."""
    words = shlex.split(command.replace("...", "--tree data/yfull_tree.json"))[1:]
    args: list[str] = []
    for word in words:
        if word in STAND_INS:
            args.append(str(STAND_INS[word]))
        elif "*" in word:
            args += sorted(glob.glob(word))
        else:
            args.append(word)
    return args


def _parse(args: list[str]) -> None:
    """Parse ``args`` as click would, without running the command."""
    with cli.main.make_context("yallhap", list(args), resilient_parsing=False) as ctx:
        command = cli.main.get_command(ctx, args[0])
        assert command is not None, f"no command {args[0]!r}"
        command.make_context(args[0], args[1:], parent=ctx).close()


def test_the_docs_have_commands() -> None:
    commands = [c for _, c in _documented()]

    assert any(c.startswith("yallhap classify") for c in commands)
    assert any(c.startswith("yallhap batch") for c in commands)


@pytest.mark.parametrize(("doc", "command"), _documented())
def test_documented_command_runs(doc, command, inputs, monkeypatch) -> None:
    grch37 = "grch37" in command
    monkeypatch.chdir(inputs / ("grch37" if grch37 else "grch38"))
    args = _args(command)

    if any(word in command for word in PARSE_ONLY):
        try:
            _parse(args)
        except click.UsageError as e:
            pytest.fail(f"{doc}: {command}: {e.format_message()}")
        return

    result = CliRunner().invoke(cli.main, args)

    assert result.exit_code == 0, f"{doc}: {command}: exit {result.exit_code}\n{result.output}"


PYTHON_BLOCK = re.compile(r"```python\n(.*?)```", re.S)
PYTHON_DOCS = [name for name in DOCS if PYTHON_BLOCK.search((REPO / name).read_text())]


def test_the_docs_have_python() -> None:
    assert "docs/python-api.md" in PYTHON_DOCS


@pytest.mark.parametrize("doc", PYTHON_DOCS)
def test_documented_python_runs(doc, inputs, monkeypatch) -> None:
    """A doc's Python blocks, run in order as one script, with stand-ins for downloads."""
    code = "\n".join(PYTHON_BLOCK.findall((REPO / doc).read_text()))
    for name, stand_in in STAND_INS.items():
        code = code.replace(f'"{name}"', repr(str(stand_in)))
    monkeypatch.chdir(inputs / "grch38")

    exec(compile(code, doc, "exec"), {"__name__": "__doc_example__"})
