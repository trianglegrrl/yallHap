#!/usr/bin/env python3
"""
Check that the workflows pin the version of the package they sit in.

The Nextflow module (container and conda), the Snakemake conda environment and
the Nextflow manifest name the yallHap release by number, so a release bump has
to change them too. Exits 1 and lists what differs. Run it in the release steps,
and it runs in the test suite.

This checks the numbers agree, not that the image or conda package exists: that
check belongs after the release, once the bioconda build has published it.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# file (under pipelines/), regex capturing the pinned version
PINS = {
    "nextflow/modules/yallhap.nf": [
        r"quay\.io/biocontainers/yallhap:([0-9][^-'\"\s]*)--",
        r"bioconda::yallhap=([0-9][^'\"\s]*)",
    ],
    "nextflow/nextflow.config": [r"^\s*version\s*=\s*'([^']+)'"],
    "snakemake/envs/yallhap.yaml": [r"^\s*-\s*yallhap=(\S+)\s*$"],
}


def package_version(root: Path) -> str:
    text = (root / "src" / "yallhap" / "__init__.py").read_text()
    match = re.search(r'^__version__\s*=\s*"([^"]+)"', text, re.M)
    if not match:
        raise SystemExit("no __version__ in src/yallhap/__init__.py")
    return match.group(1)


def mismatches(root: Path) -> list[str]:
    """One line per pin that is missing or names another version."""
    version = package_version(root)
    problems = []
    for name, patterns in PINS.items():
        text = (root / "pipelines" / name).read_text()
        for pattern in patterns:
            found = re.findall(pattern, text, re.M)
            if not found:
                problems.append(f"{name}: no pin matching {pattern!r}")
            problems += [
                f"{name}: pins {v}, the package is {version}" for v in found if v != version
            ]
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--root", type=Path, default=ROOT, help="repository root (default: this one)"
    )
    root = parser.parse_args().root
    problems = mismatches(root)
    for problem in problems:
        print(problem, file=sys.stderr)
    if not problems:
        print(f"pipeline pins match {package_version(root)}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
