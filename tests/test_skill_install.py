"""`yallhap install-skill` copies the agent skill shipped in the package (TASKS.md N1).

Ported from eveHap's installer tests, so the three tools behave alike. A refusal exits 2,
yallHap's code for a usage error, including an output path that can't be written.
"""

from __future__ import annotations

import fnmatch
import sys
from importlib import resources
from pathlib import Path

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

import pytest
from click.testing import CliRunner, Result

import yallhap
from yallhap import skill_install
from yallhap.cli import main

ROOT = Path(__file__).resolve().parent.parent
SKILL = ROOT / "src" / "yallhap" / "skill"
EXIT_USAGE = 2


def test_skill_ships_in_the_package() -> None:
    shipped = resources.files("yallhap") / "skill"
    assert (shipped / "SKILL.md").is_file()


def test_package_data_names_every_skill_file() -> None:
    """The wheel holds only what pyproject's package-data globs match."""
    globs = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["setuptools"][
        "package-data"
    ]["yallhap"]
    files = [
        p.relative_to(ROOT / "src" / "yallhap").as_posix() for p in SKILL.rglob("*") if p.is_file()
    ]
    unshipped = [f for f in files if not any(fnmatch.fnmatch(f, g) for g in globs)]
    assert unshipped == []


# ---------------------------------------------------------------- yallhap install-skill


def install(home: Path, *args: str) -> Result:
    """Run ``yallhap install-skill`` with ``home`` as the home directory."""
    env = {"HOME": str(home), "USERPROFILE": str(home)}  # Path.home() on Windows reads the second
    return CliRunner().invoke(main, ["install-skill", *args], env=env)


def tree(root: Path) -> dict[str, bytes]:
    return {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }


def test_install_skill_copies_every_file(tmp_path: Path) -> None:
    dest = tmp_path / "skills" / "yallhap"
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def test_install_skill_says_the_version_and_where(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    result = install(tmp_path, "--dest", str(dest))
    assert f"yallHap {yallhap.__version__}" in result.stdout
    assert str(dest) in result.stdout


def test_install_skill_defaults_to_claude_skills_in_home(tmp_path: Path) -> None:
    result = install(tmp_path)
    assert result.exit_code == 0, result.output
    assert (tmp_path / ".claude" / "skills" / "yallhap" / "SKILL.md").is_file()


def test_install_skill_expands_a_tilde(tmp_path: Path) -> None:
    result = install(tmp_path, "--dest", "~/elsewhere/yallhap")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "elsewhere" / "yallhap" / "SKILL.md").is_file()


def test_install_skill_fills_an_empty_directory(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    dest.mkdir()
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def old_skill(dest: Path) -> None:
    dest.mkdir()
    (dest / "SKILL.md").write_text("---\nname: yallhap\n---\nold\n", encoding="utf-8")
    (dest / "stale.md").write_text("stale", encoding="utf-8")


def test_install_skill_keeps_an_earlier_copy_without_force(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == EXIT_USAGE
    assert "--force" in result.stderr
    assert (dest / "SKILL.md").read_text(encoding="utf-8").endswith("old\n")


def test_install_skill_replaces_an_earlier_copy_with_force(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def test_install_skill_never_replaces_something_else(tmp_path: Path) -> None:
    dest = tmp_path / "notes"
    dest.mkdir()
    (dest / "mine.txt").write_text("keep", encoding="utf-8")
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == EXIT_USAGE
    assert "not a yallHap skill" in result.stderr
    assert tree(dest) == {"mine.txt": b"keep"}


def test_install_skill_refuses_a_file(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    dest.write_text("not a directory", encoding="utf-8")
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == EXIT_USAGE
    assert "not a directory" in result.stderr
    assert dest.read_text(encoding="utf-8") == "not a directory"


def test_install_skill_error_is_one_line(tmp_path: Path) -> None:
    dest = tmp_path / "yallhap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest))
    assert result.stderr.startswith("Error: ")
    assert result.stderr.count("\n") == 1


@pytest.mark.parametrize("dest", [".", ""])
def test_install_skill_replaces_the_current_directory_safely(
    dest: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``--dest .`` names the directory by its parent: the copy is staged beside it, not
    inside it, so --force leaves a whole new skill there."""
    target = tmp_path / "yallhap"
    old_skill(target)
    monkeypatch.chdir(target)
    result = install(tmp_path, "--dest", dest, "--force")
    assert result.exit_code == 0, result.output
    assert tree(target) == tree(SKILL)


def test_install_skill_refuses_a_symlink_and_leaves_its_target(tmp_path: Path) -> None:
    real = tmp_path / "real"
    old_skill(real)
    link = tmp_path / "yallhap"
    link.symlink_to(real, target_is_directory=True)
    result = install(tmp_path, "--dest", str(link), "--force")
    assert result.exit_code == EXIT_USAGE
    assert "symbolic link" in result.stderr
    assert sorted(tree(real)) == ["SKILL.md", "stale.md"]


def test_install_skill_keeps_the_old_copy_when_the_copy_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def fail(*_: object) -> int:
        raise OSError("disk full")

    monkeypatch.setattr(skill_install, "_copy_tree", fail)
    dest = tmp_path / "yallhap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == EXIT_USAGE
    assert sorted(tree(dest)) == ["SKILL.md", "stale.md"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["yallhap"]  # no staging left


def test_install_skill_restores_the_old_copy_when_the_swap_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The old copy is moved aside before the new one moves in; if that fails, the old
    copy is moved back."""
    real_rename = Path.rename

    def rename(self: Path, target: Path) -> Path:
        if Path(target).name == "yallhap" and self.name == "skill":
            raise OSError("rename failed")
        return real_rename(self, target)

    monkeypatch.setattr(Path, "rename", rename)
    dest = tmp_path / "yallhap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == EXIT_USAGE
    assert sorted(tree(dest)) == ["SKILL.md", "stale.md"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["yallhap"]


def test_install_skill_refuses_a_dest_under_a_file_plainly(tmp_path: Path) -> None:
    blocker = tmp_path / "file"
    blocker.write_text("x", encoding="utf-8")
    result = install(tmp_path, "--dest", str(blocker / "yallhap"))
    assert result.exit_code == EXIT_USAGE
    assert "is not a directory" in result.stderr
