#!/usr/bin/env python3
"""
Build the validation record for Zenodo.

The record holds what yallHap's concordance results are and how they were made:
the per-man calls and summaries in results/, with the down-sampling, simulation and
timing results beside them, the tables rendered from them in docs/validation/, the
scripts that produced them, and the documents that describe the method and the inputs.
It holds no genotype or reference data: the inputs are public and named with their
sources in VALIDATION_TESTING.md, and the reference files have their own record
(REFERENCE_DATA.md).

Usage:
    python scripts/prep_for_zenodo.py [--output-dir DIR]

Output:
    yallhap-validation-<version>.tar.gz
    yallhap-validation-<version>.sha256

The archive is the same, byte for byte, whenever it is built from the same files.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# Version of the validation record. v5 held the 2.0.0 results; v4 and earlier are
# withdrawn (ZENODO_MANIFEST.md).
VERSION = "v6"

RESULT_DIRS = ("results", "docs/validation")
SCRIPTS = (
    "download_1kg_validation.py",
    "download_gnomad_highcov.py",
    "eigenstrat_to_vcf.py",
    "lift_vcf_grch37.py",
    "validate_concordance.py",
    "score_attainable.py",
    "render_validation.py",
    "rerun_validation.sh",
    "downsample_agreement.py",
    "downsample_agreement.sh",
    "simulate_calls.py",
    "sim_tier.py",
    "branch_test_sweep.py",
    "g11_measure.py",
    "perf_record.py",
    "prep_for_zenodo.py",
)
DOCUMENTS = (
    "ZENODO_MANIFEST.md",
    "VALIDATION_TESTING.md",
    "REFERENCE_DATA.md",
    "CHANGELOG.md",
    "CITATION.cff",
    "LICENSE",
)


def bundle_files(repo: Path) -> list[str]:
    """Paths, relative to the repository, of every file in the record, sorted."""
    results = _tracked(repo)
    if results is None:
        # Not a git checkout (an unpacked sdist): everything there was tracked
        results = [
            path.relative_to(repo).as_posix()
            for directory in RESULT_DIRS
            for path in (repo / directory).rglob("*")
            if path.is_file()
        ]
    scripts = [f"scripts/{name}" for name in SCRIPTS]
    return sorted([*results, *scripts, *DOCUMENTS])


def _tracked(repo: Path) -> list[str] | None:
    """The result files git tracks, so a stray file in the checkout can't get in."""
    try:
        listing = subprocess.run(
            ["git", "ls-files", "-z", "--", *RESULT_DIRS],
            cwd=repo,
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError:
        return None
    if listing.returncode != 0:
        return None
    return [name for name in listing.stdout.split("\0") if name]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _yallhap_version(repo: Path) -> str:
    """The version in the package source, read without importing it."""
    for line in (repo / "src" / "yallhap" / "__init__.py").read_text().splitlines():
        if line.startswith("__version__"):
            return line.split("=", 1)[1].strip().strip("\"'")
    raise ValueError("no __version__ in src/yallhap/__init__.py")


def _manifest(repo: Path, files: list[str]) -> bytes:
    manifest = {
        "bundle": f"yallhap-validation-{VERSION}",
        "yallhap_version": _yallhap_version(repo),
        "files": {
            name: {"sha256": sha256(repo / name), "size": (repo / name).stat().st_size}
            for name in files
        },
    }
    return (json.dumps(manifest, indent=2) + "\n").encode()


def _add(tar: tarfile.TarFile, name: str, data: bytes) -> None:
    """Add a file with fixed metadata, so the archive depends only on names and contents."""
    info = tarfile.TarInfo(name)
    info.size = len(data)
    info.mode = 0o644
    info.mtime = 0
    tar.addfile(info, io.BytesIO(data))


def build(repo: Path, output_dir: Path) -> Path:
    """Write the archive and its .sha256 into output_dir; return the archive's path."""
    files = bundle_files(repo)
    missing = [name for name in files if not (repo / name).is_file()]
    if missing:
        raise FileNotFoundError(f"missing from {repo}: {', '.join(missing)}")

    root = f"yallhap-validation-{VERSION}"
    output_dir.mkdir(parents=True, exist_ok=True)
    archive = output_dir / f"{root}.tar.gz"
    with (
        open(archive, "wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped,
        tarfile.open(fileobj=zipped, mode="w", format=tarfile.PAX_FORMAT) as tar,
    ):
        _add(tar, f"{root}/BUNDLE.json", _manifest(repo, files))
        for name in files:
            _add(tar, f"{root}/{name}", (repo / name).read_bytes())

    (output_dir / f"{root}.sha256").write_text(f"{sha256(archive)}  {archive.name}\n")
    return archive


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build the yallHap validation record for Zenodo.",
        epilog="Contents and upload steps: ZENODO_MANIFEST.md",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path.cwd(),
        help="Where to write the archive and its checksum (default: current directory)",
    )
    args = parser.parse_args()

    try:
        archive = build(REPO, args.output_dir)
    except (OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    size_mb = archive.stat().st_size / 1e6
    print(f"{archive} ({size_mb:.1f} MB, {len(bundle_files(REPO))} files)")
    print(archive.with_name(f"yallhap-validation-{VERSION}.sha256"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
