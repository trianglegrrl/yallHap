"""
`yallhap install-skill`: copy the agent skill shipped in the package (`yallhap/skill/`)
to where Claude Code finds personal skills, or to any directory (TASKS.md N1).

Ported from eveHap's installer, so the suite's three tools behave alike.
"""

from __future__ import annotations

import os
import shutil
import sys
import tempfile
import traceback
from importlib import resources
from pathlib import Path
from typing import TYPE_CHECKING

import click

from yallhap import __version__

if TYPE_CHECKING:
    if sys.version_info >= (3, 11):
        from importlib.resources.abc import Traversable
    else:
        from importlib.abc import Traversable

#: Where Claude Code looks for a personal skill named yallhap
SKILL_DEST = "~/.claude/skills/yallhap"
#: The line of SKILL.md's frontmatter that marks a directory as this skill
SKILL_NAME_LINE = "\nname: yallhap\n"
#: yallHap's exit code for a usage error, including an output path that can't be written
EXIT_USAGE = 2


class InstallRefused(Exception):
    """The destination holds something install-skill must not replace."""


@click.command("install-skill")
@click.option(
    "--dest",
    default=SKILL_DEST,
    show_default=True,
    help="Directory to install the skill into (~ is expanded); the default is Claude "
    "Code's personal skills",
)
@click.option(
    "--force", is_flag=True, help="Replace an earlier copy of the yallHap skill at --dest"
)
def install_skill(dest: str, force: bool) -> None:
    """Install the yallHap agent skill for Claude Code and other agents.

    The skill ships inside the package and documents this version's commands, so
    reinstall it with --force after upgrading yallHap. A directory holding anything
    but a yallHap skill is never replaced. Exits 2 when it refuses or cannot write.
    """
    given = Path(dest).expanduser()
    # Absolute without following links, so that "." and "" name a directory by its
    # parent, and the copy is staged beside the target, never inside it
    target = Path(os.path.abspath(given))
    try:
        if given.is_symlink():
            raise InstallRefused(f"{target} is a symbolic link; remove it or choose another --dest")
        _check_parent(target)
        _check_target(target, force)
        count = _install(resources.files("yallhap") / "skill", target)
    except InstallRefused as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(EXIT_USAGE)
    except OSError as e:
        ctx = click.get_current_context(silent=True)
        if ctx is not None and ctx.find_root().params.get("debug"):
            traceback.print_exception(e, file=sys.stderr)
        click.echo(f"Error: could not install the skill: {_plain(e)}", err=True)
        sys.exit(EXIT_USAGE)
    click.echo(f"Installed the yallHap {__version__} skill ({count} files) to {target}")


def _plain(error: OSError) -> str:
    """`PATH: reason` for an OSError, without Python's `[Errno N]` and quotes."""
    reason = error.strerror or str(error)
    if error.filename is None:
        return reason
    return f"{os.fsdecode(error.filename)}: {reason}"


def _check_parent(target: Path) -> None:
    """Refuse the root of the file system, and a target below a file."""
    if target.parent == target:
        raise InstallRefused("cannot install into the root directory; choose another --dest")
    for ancestor in target.parents:
        if ancestor.exists() or ancestor.is_symlink():
            if not ancestor.is_dir():
                raise InstallRefused(f"{ancestor} is not a directory; choose another --dest")
            return


def _check_target(target: Path, force: bool) -> None:
    """Refuse a target that is not a directory, holds something else, or holds a
    yallHap skill when `force` is not given."""
    if target.is_symlink():
        raise InstallRefused(f"{target} is a symbolic link; remove it or choose another --dest")
    if not target.exists():
        return
    if not target.is_dir():
        raise InstallRefused(f"{target} exists and is not a directory; choose another --dest")
    if all(p.name.startswith(".") for p in target.iterdir()):  # empty, or only .DS_Store
        return
    if not _is_yallhap_skill(target):
        raise InstallRefused(
            f"{target} is not empty and not a yallHap skill; choose another --dest"
        )
    if not force:
        raise InstallRefused(f"{target} already holds a yallHap skill; use --force to replace it")


def _is_yallhap_skill(path: Path) -> bool:
    """Whether `path` holds a copy of this skill (so --force may replace it)."""
    skill_md = path / "SKILL.md"
    try:
        return skill_md.is_file() and SKILL_NAME_LINE in skill_md.read_text(
            encoding="utf-8", errors="replace"
        )
    except OSError:
        return False


def _install(source: Traversable, target: Path) -> int:
    """Copy `source` to `target` through a directory beside it; the number of files
    copied. The old copy is moved aside, the new one moved in, then the old one deleted:
    a copy or a move that fails, or Ctrl-C, leaves `target` as it was. If the old copy
    can't be moved back, it is kept and the error says where."""
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}-", dir=target.parent))
    new, old = staging / "skill", staging / "old"
    try:
        count = _copy_tree(source, new)
        if target.exists():
            target.rename(old)
        new.rename(target)
    except BaseException:
        if old.exists() and not target.exists():
            try:
                old.rename(target)
            except OSError as e:
                raise OSError(
                    f"The new skill wasn't installed, and the previous skill is at {old}"
                ) from e
        raise
    finally:
        if not old.exists() or target.exists():
            shutil.rmtree(staging, ignore_errors=True)
    return count


def _copy_tree(source: Traversable, dest: Path) -> int:
    """Copy a package resource directory to `dest`; the number of files copied."""
    dest.mkdir()
    count = 0
    for item in sorted(source.iterdir(), key=lambda p: p.name):
        if item.name == "__pycache__":
            continue
        if item.is_dir():
            count += _copy_tree(item, dest / item.name)
        else:
            (dest / item.name).write_bytes(item.read_bytes())
            count += 1
    return count
