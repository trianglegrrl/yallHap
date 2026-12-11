#!/usr/bin/env python3
"""
The VM tier's one entry script (K9, Decision 10 in docs/review/2026-12-11/TASKS-2.2.md).

  1. Gets the reference data into --data DIR (or reuses what is there; with --bundle
     NAME it first fetches that published bundle with 'yallhap download --bundle') and
     checks every file by sha256: against the manifest in DIR (BUNDLE.json, else
     MANIFEST.json, or --manifest FILE) and against the package's pinned chain
     checksums. A mismatch or a missing file fails the run before anything else runs.
  2. Runs 'pytest -m vm' (with --release, 'pytest -m "vm or release"') with
     YALLHAP_TEST_DATA set to DIR, then each registered step in STEPS.
  3. Writes a summary JSON (--out): git commit, package version, the data files'
     sha256, each step's status and duration, and the pytest outcome counts. Exits
     non-zero if anything failed.

Add a step by appending (name, argv) to STEPS; "{python}", "{repo}" and "{data}" in argv
are replaced with the interpreter, the repository root and the data directory. A step
passes when it exits 0.

Usage:
    python scripts/vm_tier.py --data ~/yallhap/data --out vm-summary.json
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import click

from yallhap import __version__
from yallhap.bundle import BUNDLE_FILE
from yallhap.checksum import file_sha256
from yallhap.liftover import CHAIN_SHA256

REPO = Path(__file__).resolve().parent.parent
DOWNLOAD_MANIFEST = "MANIFEST.json"

# The files every tier needs; a manifest that does not list them cannot vouch for the data
REQUIRED = ("yfull_tree.json", "ybrowse_snps_grch38.csv")

# Falling ceilings for the full-tree ISOGG nesting report (A9b): what
# scripts/isogg_nesting_report.py counted on YFull 14.06.0 at 2.2 (69,676 nodes). Lower
# them as A9c lands; never raise one to make a run pass.
NESTING_CEILINGS = (
    "skipped_own_label_count=47",
    "deep_minus_one_count=1",
    "tokenizer_refusals_count=0",
    "anchor_accepted_count=8",
    "runs_flagged=1",
)

# (name, argv) steps run after pytest. K6b and K11 append theirs here.
STEPS: list[tuple[str, list[str]]] = [
    (
        "isogg-nesting",
        [
            "{python}",
            "{repo}/scripts/isogg_nesting_report.py",
            "--tree",
            "{data}/yfull_tree.json",
            "--isogg-db",
            "{data}/isogg_snps_grch38.txt",
            *[arg for ceiling in NESTING_CEILINGS for arg in ("--ceiling", ceiling)],
        ],
    ),
    (
        "perf-record",
        [
            "{python}",
            "{repo}/scripts/perf_record.py",
            "--data",
            "{data}",
            "--out",
            "{repo}/perf_latest.json",
            "--workdir",
            "{repo}/perf_work",
            "--batch-samples",
            "100",
            "--baseline",
            "{repo}/results/perf/popmix-fast-c3-highcpu-44.json",
        ],
    ),
    (
        "full-tree-simulation",
        [
            "{python}",
            "{repo}/scripts/sim_tier.py",
            "--data",
            "{data}",
            "--out",
            "{repo}/results/sim_tier_batch.json",
            "--calls-out",
            "{repo}/results/sim_tier_batch.calls.tsv",
            "--golden",
            "{repo}/results/sim_tier_golden.tsv",
            "--workers",
            "12",
        ],
    ),
]


def load_expected(data_dir: Path, manifest: Path | None) -> tuple[dict[str, str], list[str]]:
    """
    The sha256 each reference file must have, and any problems with the manifest itself.

    Reads `manifest`, else BUNDLE.json, else MANIFEST.json in `data_dir`. Chains are
    also held to the checksums pinned in the package, whatever the manifest says.
    """
    path = manifest
    if path is None:
        path = next(
            (p for p in (data_dir / BUNDLE_FILE, data_dir / DOWNLOAD_MANIFEST) if p.is_file()),
            None,
        )
    if path is None:
        return {}, [f"no {BUNDLE_FILE} or {DOWNLOAD_MANIFEST} in {data_dir}, and no --manifest"]
    try:
        raw = json.loads(path.read_text())
        entries = raw["files"] if isinstance(raw.get("files"), dict) else raw
        expected = {rel: str(entry["sha256"]) for rel, entry in entries.items()}
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as e:
        return {}, [f"cannot read manifest {path}: {e!r}"]

    problems = [
        f"manifest {path.name} does not list {rel}" for rel in REQUIRED if rel not in expected
    ]
    for name, pin in CHAIN_SHA256.items():
        rel = f"liftover/{name}"
        if rel in expected and expected[rel] != pin:
            problems.append(
                f"{rel}: manifest sha256 {expected[rel][:12]} is not the pinned {pin[:12]}"
            )
        elif rel not in expected and (data_dir / rel).exists():
            expected[rel] = pin
    return expected, problems


def verify_data(data_dir: Path, manifest: Path | None = None) -> tuple[dict[str, str], list[str]]:
    """
    Check every file the manifest lists exists in `data_dir` and matches its sha256.

    Returns:
        (sha256 of each file found, problems); the run may go on only if there are none
    """
    expected, problems = load_expected(data_dir, manifest)
    found: dict[str, str] = {}
    for rel, want in sorted(expected.items()):
        path = data_dir / rel
        if not path.is_file():
            problems.append(f"{rel}: missing from {data_dir}")
            continue
        got = file_sha256(path)
        found[rel] = got
        if got != want:
            problems.append(
                f"{rel}: sha256 {got[:12]}... does not match the manifest's {want[:12]}..."
            )
    return found, problems


def git_commit(repo: Path) -> str:
    """The checked-out commit, or "unknown" outside a git checkout (e.g. a git archive)."""
    try:
        done = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True
        )
    except OSError:
        return "unknown"
    return done.stdout.strip() if done.returncode == 0 and done.stdout.strip() else "unknown"


def run_step(name: str, argv: list[str], env: dict[str, str] | None = None) -> dict[str, object]:
    """Run one command; its status, exit code, duration and the tail of its output."""
    start = time.monotonic()
    try:
        done = subprocess.run(argv, capture_output=True, text=True, cwd=REPO, env=env)
        code, output = done.returncode, done.stdout + done.stderr
    except OSError as e:
        code, output = 127, f"could not run {argv[0]}: {e}"
    return {
        "name": name,
        "status": "passed" if code == 0 else "failed",
        "returncode": code,
        "seconds": round(time.monotonic() - start, 1),
        "output_tail": output.splitlines()[-40:],
    }


def pytest_counts(junit: Path) -> dict[str, int]:
    """Outcome counts from a pytest --junitxml file; all zero if it was not written."""
    counts = {"passed": 0, "failed": 0, "errors": 0, "skipped": 0}
    try:
        root = ET.parse(junit).getroot()
    except (OSError, ET.ParseError):
        return counts
    for suite in root.iter("testsuite"):
        tests = int(suite.get("tests", 0))
        failed = int(suite.get("failures", 0))
        errors = int(suite.get("errors", 0))
        skipped = int(suite.get("skipped", 0))
        counts["failed"] += failed
        counts["errors"] += errors
        counts["skipped"] += skipped
        counts["passed"] += tests - failed - errors - skipped
    return counts


def run_tier(
    data_dir: Path,
    manifest: Path | None,
    release: bool,
    commit: str,
    steps: list[tuple[str, list[str]]],
    pytest_args: list[str],
) -> dict[str, object]:
    """Verify the data, run pytest and the steps, and return the summary."""
    started = time.monotonic()
    started_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    hashes, problems = verify_data(data_dir, manifest)
    pytest_result: dict[str, object] | None = None
    step_results: list[dict[str, object]] = []
    if not problems:
        env = {**os.environ, "YALLHAP_TEST_DATA": str(data_dir)}
        with tempfile.TemporaryDirectory() as tmp:
            junit = Path(tmp) / "pytest.xml"
            marker = "vm or release" if release else "vm"
            pytest_result = run_step(
                "pytest",
                [sys.executable, "-m", "pytest", "-m", marker, f"--junitxml={junit}", *pytest_args],
                env,
            )
            pytest_result["counts"] = pytest_counts(junit)
        # Exit 5 is "no tests collected"; it is a failure here, as any non-zero exit is
        subs = {"{python}": sys.executable, "{repo}": str(REPO), "{data}": str(data_dir)}
        for name, argv in steps:
            step_results.append(run_step(name, [_fill(a, subs) for a in argv], env))
    everything = [pytest_result, *step_results]
    return {
        "commit": commit,
        "yallhap_version": __version__,
        "python": sys.version.split()[0],
        "started": started_at,
        "seconds": round(time.monotonic() - started, 1),
        "tier": "vm+release" if release else "vm",
        "data_dir": str(data_dir),
        "data_sha256": hashes,
        "data_problems": problems,
        "pytest": pytest_result,
        "steps": step_results,
        "passed": not problems
        and all(r is not None and r["status"] == "passed" for r in everything),
    }


def _fill(arg: str, subs: dict[str, str]) -> str:
    for key, value in subs.items():
        arg = arg.replace(key, value)
    return arg


@click.command()
@click.option(
    "--data",
    "data_dir",
    required=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="Reference data directory, as 'yallhap download' writes it",
)
@click.option(
    "--bundle",
    metavar="BUNDLE",
    help="First run 'yallhap download --bundle BUNDLE' into --data, then verify against its manifest",
)
@click.option(
    "--manifest",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Manifest to verify against [default: BUNDLE.json, else MANIFEST.json in --data]",
)
@click.option("--release", is_flag=True, help="Also run the release tier's tests")
@click.option(
    "--out",
    required=True,
    type=click.Path(dir_okay=False, path_type=Path),
    help="Where to write the summary JSON",
)
@click.option("--commit", help="Commit to record [default: git HEAD of this checkout]")
@click.argument("pytest_args", nargs=-1, type=click.UNPROCESSED)
def main(
    data_dir: Path,
    bundle: str | None,
    manifest: Path | None,
    release: bool,
    out: Path,
    commit: str | None,
    pytest_args: tuple[str, ...],
) -> None:
    """Verify the reference data, run the VM tier and write a summary JSON."""
    if bundle is not None:
        fetch = [
            sys.executable,
            "-c",
            "from yallhap.cli import main; main()",
            "download",
            "--bundle",
            bundle,
            "-o",
            str(data_dir),
        ]
        step = run_step("download", fetch)
        if step["status"] != "passed":
            click.echo("\n".join(step["output_tail"]), err=True)  # type: ignore[arg-type]
            raise click.ClickException(f"download of bundle {bundle} failed")
    summary = run_tier(
        data_dir, manifest, release, commit or git_commit(REPO), STEPS, list(pytest_args)
    )
    out.write_text(json.dumps(summary, indent=2) + "\n")
    for problem in summary["data_problems"]:  # type: ignore[attr-defined]
        click.echo(f"DATA: {problem}", err=True)
    for result in [summary["pytest"], *summary["steps"]]:  # type: ignore[misc]
        if result is not None:
            click.echo(
                f"{result['status']:7} {result['seconds']:7.1f}s  {result['name']}", err=True
            )
            if result["status"] != "passed":
                click.echo("\n".join(result["output_tail"]), err=True)
    click.echo(f"summary: {out}", err=True)
    sys.exit(0 if summary["passed"] else 1)


if __name__ == "__main__":
    main()
