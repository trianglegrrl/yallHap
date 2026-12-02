"""Checks on the package metadata in pyproject.toml and the files shipped with it."""

from __future__ import annotations

import re
import subprocess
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


def _requirement_names(requirements: list[str]) -> set[str]:
    return {re.split(r"[<>=!~;\[ ]", req, maxsplit=1)[0].lower() for req in requirements}


def test_runtime_dependencies_are_the_ones_the_package_imports() -> None:
    """numpy and pandas were required (~70 MB) though classification never imports them."""
    project = _pyproject()["project"]
    assert _requirement_names(project["dependencies"]) == {
        "pysam",
        "click",
        "requests",
        "pyliftover",
    }
    assert "numpy" in _requirement_names(project["optional-dependencies"]["analysis"])


def test_cli_imports_without_the_analysis_extra() -> None:
    """The CLI and classifier must load when numpy and pandas are not installed."""
    blocked = "import sys; sys.modules['numpy'] = None; sys.modules['pandas'] = None; "
    modules = "yallhap, yallhap.cli, yallhap.classifier, yallhap.bayesian, yallhap.bam"
    done = subprocess.run(
        [sys.executable, "-c", f"{blocked}import {modules}"], capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr


def test_eigenstrat_reader_says_how_to_get_numpy() -> None:
    blocked = "import sys; sys.modules['numpy'] = None; import yallhap.eigenstrat"
    done = subprocess.run([sys.executable, "-c", blocked], capture_output=True, text=True)
    assert done.returncode != 0
    assert "pip install 'yallhap[analysis]'" in done.stderr
