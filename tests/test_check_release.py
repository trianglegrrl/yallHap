"""scripts/check_release.py: the tag and changelog checks the release workflow runs (L7)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "check_release", Path(__file__).parent.parent / "scripts" / "check_release.py"
)
assert _SPEC is not None and _SPEC.loader is not None
check_release = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(check_release)


def test_tag_must_equal_the_version() -> None:
    assert check_release.check_tag("v2.1.0", "2.1.0") is None
    assert "v2.1.1" in check_release.check_tag("v2.1.1", "2.1.0")
    assert check_release.check_tag("2.1.0", "2.1.0") is not None  # no v
    assert check_release.check_tag("v2.1.0rc1", "2.1.0") is not None


@pytest.mark.parametrize(
    "text, ok",
    [
        ("## [Unreleased]\n\n## 2.1.0 (2026-12-11)\n", True),
        ("## [Unreleased]\n", False),
        ("## 2.1.0\n", False),  # undated
        ("## 2.1.0 (soon)\n", False),
        ("## 2.1.01 (2026-12-11)\n", False),
        ("## 2.1 (2026-12-11)\n", False),
        ("## 12.1.0 (2026-12-11)\n", False),  # not a prefix match
    ],
)
def test_changelog_needs_a_dated_section(text: str, ok: bool) -> None:
    assert (check_release.check_changelog(text, "2.1.0") is None) is ok


def test_prerelease_needs_no_changelog_section() -> None:
    assert check_release.check_changelog("## [Unreleased]\n", "2.2.0rc1") is None


def test_main_reports_each_problem(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    (tmp_path / "src/yallhap").mkdir(parents=True)
    (tmp_path / "src/yallhap/__init__.py").write_text('__version__ = "3.0.0"\n')
    (tmp_path / "CHANGELOG.md").write_text("## [Unreleased]\n")
    argv = ["--root", str(tmp_path), "--changelog"]
    assert check_release.main(["--tag", "v3.0.0", *argv]) == 1
    err = capsys.readouterr().err
    assert "no '## 3.0.0" in err and "tag" not in err
    assert check_release.main(["--tag", "v3.0.1", *argv]) == 1
    assert "tag v3.0.1" in capsys.readouterr().err
    (tmp_path / "CHANGELOG.md").write_text("## 3.0.0 (2027-01-02)\n")
    assert check_release.main(["--tag", "v3.0.0", *argv]) == 0


def test_version_is_read_from_the_package() -> None:
    import yallhap

    init = Path(check_release.ROOT) / "src/yallhap/__init__.py"
    assert check_release.package_version(init.read_text()) == yallhap.__version__


@pytest.mark.parametrize(
    ("version", "where"),
    [
        ("2.1.0", "pypi"),
        ("2.2.0rc1", "testpypi"),
        ("2.2.0a1", "testpypi"),
        ("2.2.0b2", "testpypi"),
        ("2.2.0.dev3", "testpypi"),
    ],
)
def test_prereleases_route_to_testpypi(version: str, where: str) -> None:
    assert check_release.route(version) == where


def test_route_flag_prints_only_the_destination(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    (tmp_path / "src/yallhap").mkdir(parents=True)
    (tmp_path / "src/yallhap/__init__.py").write_text('__version__ = "3.0.0rc1"\n')
    assert check_release.main(["--root", str(tmp_path), "--route"]) == 0
    assert capsys.readouterr().out == "testpypi\n"
