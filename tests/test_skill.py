"""
The agent skill (TASKS.md N1, N2) matches the command line.

These tests walk the Click commands, so an option added, renamed or removed without the
skill being updated fails here:

- each command's reference file has a row for every argument and option, under each of
  its flag spellings, with the default `--help` states;
- no row names an option that doesn't exist;
- SKILL.md states yallHap's version, and links every reference file;
- every link in the skill resolves.

The skill's `yallhap` commands run in tests/test_documented_commands.py.
"""

from __future__ import annotations

import re
from pathlib import Path

import click
import pytest

import yallhap
from yallhap.cli import main

SKILL = Path(__file__).resolve().parent.parent / "src" / "yallhap" / "skill"
REFERENCES = SKILL / "references"
#: Each command and the reference file that documents its options
COMMAND_FILES = {
    ("classify",): "classify.md",
    ("batch",): "batch.md",
    ("download",): "download.md",
    ("bundle", "create"): "download.md",
    ("install-skill",): "install-skill.md",
    ("snp-table",): "snp-table.md",
}
ROW = re.compile(r"^\| ((?:`[^`]+`(?:, )?)+) \| ([^|]+) \|", re.M)


def _command(path: tuple[str, ...]) -> click.Command:
    command: click.Command = main
    for name in path:
        assert isinstance(command, click.Group)
        command = command.commands[name]
    return command


def _stated_default(param: click.Parameter) -> str:
    """The default as --help states it, or `required` or `off`."""
    # batch's VCF_FILES (nargs=-1) is optional to Click, but the command refuses none
    if param.required or isinstance(param, click.Argument):
        return "required"
    found = re.search(r"default: ([^\]]+)\]", getattr(param, "help", None) or "")
    if found:
        return found.group(1)
    if isinstance(param, click.Option) and param.is_flag:
        return "off"
    if isinstance(param, click.Option) and param.show_default:
        return str(param.default)
    return "none"


def _rows(text: str, path: tuple[str, ...]) -> dict[str, str]:
    """Flag spelling -> Default cell, from this command's "Arguments and options" table."""
    title = "## Arguments and options"
    if path == ("bundle", "create"):
        title += ": bundle create"
    elif path == ("download",):
        title += ": download"
    text = text.split(f"{title}\n", 1)[1].split("\n## ", 1)[0]
    rows: dict[str, str] = {}
    for flags, default in ROW.findall(text):
        for flag in re.findall(r"`([^`]+)`", flags):
            rows[flag] = default.strip()
    return rows


def _params(path: tuple[str, ...]) -> list[click.Parameter]:
    return [
        p for p in _command(path).params if p.name != "help" and not getattr(p, "hidden", False)
    ]


def _spellings(param: click.Parameter) -> list[str]:
    if isinstance(param, click.Argument):
        return [param.human_readable_name]
    return [*param.opts, *param.secondary_opts]


CASES = sorted(COMMAND_FILES.items())


@pytest.mark.parametrize(("path", "name"), CASES)
def test_every_option_has_a_row_with_its_default(path, name) -> None:
    rows = _rows((REFERENCES / name).read_text(), path)

    for param in _params(path):
        for flag in _spellings(param):
            assert flag in rows, f"{name}: no row for {flag}"
            assert rows[flag] == _stated_default(param), f"{name}: {flag}"


@pytest.mark.parametrize(("path", "name"), CASES)
def test_no_row_for_an_option_that_does_not_exist(path, name) -> None:
    real = {flag for param in _params(path) for flag in _spellings(param)}

    assert set(_rows((REFERENCES / name).read_text(), path)) - real == set()


def test_every_command_has_a_reference_file() -> None:
    def walk(group: click.Group, prefix: tuple[str, ...]) -> list[tuple[str, ...]]:
        found = []
        for name, command in group.commands.items():
            if isinstance(command, click.Group):
                found += walk(command, (*prefix, name))
            else:
                found.append((*prefix, name))
        return found

    assert sorted(walk(main, ())) == sorted(COMMAND_FILES)


def test_skill_md_has_frontmatter_with_name_and_trigger() -> None:
    text = (SKILL / "SKILL.md").read_text()
    frontmatter = text.split("---\n")[1]

    assert "\nname: yallhap\n" in f"\n{frontmatter}"
    assert "description: Use when" in frontmatter


def test_skill_states_the_yallhap_version() -> None:
    assert (
        f"This skill documents yallHap {yallhap.__version__}." in (SKILL / "SKILL.md").read_text()
    )


def test_skill_md_links_every_reference_file() -> None:
    text = (SKILL / "SKILL.md").read_text()

    for page in REFERENCES.glob("*.md"):
        assert f"(references/{page.name})" in text, page.name


@pytest.mark.parametrize(
    "page", [SKILL / "SKILL.md", *sorted(REFERENCES.glob("*.md"))], ids=lambda p: p.name
)
def test_links_resolve(page: Path) -> None:
    targets = re.findall(r"\]\((?!https?:|#)([^)#\s]+)", page.read_text())

    assert [t for t in targets if not (page.parent / t).exists()] == []
