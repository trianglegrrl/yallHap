"""Checks on the package metadata in pyproject.toml and the files shipped with it."""

from __future__ import annotations

import sys
from pathlib import Path

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

REPO = Path(__file__).parent.parent


def _pyproject() -> dict:
    return tomllib.loads((REPO / "pyproject.toml").read_text())


def test_console_script_names_differ_by_more_than_case() -> None:
    """On a case-insensitive filesystem `yallhap` and `yallHap` are one file,
    which breaks `pip install --upgrade` and `pip uninstall`."""
    scripts = _pyproject()["project"]["scripts"]
    assert list(scripts) == ["yallhap"]
    assert len({name.lower() for name in scripts}) == len(scripts)
