#!/usr/bin/env python3
"""Checks a release workflow makes before it publishes (L7).

    check_release.py --tag v2.1.0          the tag names the package's version
    check_release.py --changelog           CHANGELOG.md has a dated section for the version
    check_release.py --route               print where it publishes: pypi, or testpypi for a pre-release

The version is the one written in src/yallhap/__init__.py. A pre-release version
(2.2.0rc1) needs no changelog section: its notes are the next release's.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PRERELEASE = re.compile(r"\d(a|b|rc|\.dev)\d*$")


def package_version(init_text: str) -> str:
    match = re.search(r'^__version__\s*=\s*"([^"]+)"', init_text, re.MULTILINE)
    if match is None:
        raise ValueError("no __version__ in the package's __init__.py")
    return match.group(1)


def check_tag(tag: str, version: str) -> str | None:
    """None when `tag` is `v` + `version`, else the problem."""
    if tag != f"v{version}":
        return f"tag {tag} but yallhap.__version__ is {version}"
    return None


def check_changelog(text: str, version: str) -> str | None:
    """None when a release has a `## <version> (YYYY-MM-DD)` section."""
    if PRERELEASE.search(version):
        return None
    pattern = rf"^## {re.escape(version)} \(\d{{4}}-\d{{2}}-\d{{2}}\)\s*$"
    if re.search(pattern, text, re.MULTILINE) is None:
        return f"CHANGELOG.md has no '## {version} (YYYY-MM-DD)' section"
    return None


def route(version: str) -> str:
    """PyPI for a release, TestPyPI for any pre-release (a, b, rc, dev): the rule check_changelog uses."""
    return "testpypi" if PRERELEASE.search(version) else "pypi"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tag", help="the git tag being released, e.g. v2.1.0")
    parser.add_argument("--changelog", action="store_true", help="check CHANGELOG.md")
    parser.add_argument("--route", action="store_true", help="print pypi or testpypi")
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root")
    args = parser.parse_args(argv)

    version = package_version((args.root / "src/yallhap/__init__.py").read_text())
    problems = []
    if args.tag is not None:
        problems.append(check_tag(args.tag, version))
    if args.changelog:
        problems.append(check_changelog((args.root / "CHANGELOG.md").read_text(), version))
    failed = [p for p in problems if p]
    if args.route and not failed:
        print(route(version))
        return 0
    for problem in failed:
        print(f"error: {problem}", file=sys.stderr)
    if not failed:
        print(f"ok: version {version}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
