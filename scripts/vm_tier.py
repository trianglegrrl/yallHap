#!/usr/bin/env python3
"""
The VM tier's one entry script (K9, Decision 10 in docs/review/2026-12-11/TASKS-2.2.md).

  1. Gets the reference data into --data DIR (or reuses what is there; with --bundle
     NAME it first fetches that published bundle with 'yallhap download --bundle') and
     checks every file by sha256: against the manifest in DIR (BUNDLE.json, else
     MANIFEST.json, or --manifest FILE) and against the package's pinned chain
     checksums. A mismatch or a missing file fails the run before anything else runs.
     Each step's inputs must be listed in that manifest too, so they are sha-checked.
  2. Runs 'pytest -m vm' (with --release, 'pytest -m "vm or release"') with
     YALLHAP_TEST_DATA set to DIR, then each registered step in STEPS. A skipped test
     fails the run (an xfail does not), and so does --release with no release-marked
     test.
  3. Writes a summary JSON (--out): git commit, package version, the data files'
     sha256, each step's status and duration, and the pytest outcome counts. Exits
     non-zero if anything failed.

Add a step by appending a Step(name, argv, inputs) to STEPS. "{python}", "{repo}",
"{data}" and "{work}" in argv are replaced with the interpreter, the repository root, the
data directory and a scratch directory (--work); steps write only under {work}, never into
the committed results/. Steps see YALLHAP_COMMIT set to the recorded commit. `inputs` names
every file under {data} the step reads. A step passes when it exits 0.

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
from collections.abc import Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import NamedTuple

import click

from yallhap import __version__
from yallhap.bundle import BUNDLE_FILE
from yallhap.checksum import file_sha256
from yallhap.liftover import CHAIN_SHA256

REPO = Path(__file__).resolve().parent.parent
DOWNLOAD_MANIFEST = "MANIFEST.json"

# The files every tier needs; a manifest that does not list them cannot vouch for the data
REQUIRED = ("yfull_tree.json", "ybrowse_snps_grch38.csv")
SNP_FILES = tuple(f"ybrowse_snps_{build}.csv" for build in ("grch38", "grch37", "t2t"))


class Step(NamedTuple):
    """A command the tier runs after pytest, and the data files (under {data}) it reads."""

    name: str
    argv: list[str]
    inputs: tuple[str, ...] = ()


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

# Steps run after pytest. K6b and K11 append theirs here.
STEPS: list[Step] = [
    Step(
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
        ("yfull_tree.json", "isogg_snps_grch38.txt"),
    ),
    Step(
        "perf-record",
        [
            "{python}",
            "{repo}/scripts/perf_record.py",
            "--data",
            "{data}",
            "--out",
            "{work}/perf_latest.json",
            "--workdir",
            "{work}/perf_work",
            "--batch-samples",
            "100",
            "--baseline",
            "{repo}/results/perf/popmix-fast-c3-highcpu-44.json",
        ],
        ("yfull_tree.json", *SNP_FILES),
    ),
    Step(
        "full-tree-simulation",
        [
            "{python}",
            "{repo}/scripts/sim_tier.py",
            "--data",
            "{data}",
            "--out",
            "{work}/sim_tier_batch.json",
            "--calls-out",
            "{work}/sim_tier_batch.calls.tsv",
            "--golden",
            "{repo}/results/sim_tier_golden.tsv",
            "--workers",
            "12",
        ],
        ("yfull_tree.json", *SNP_FILES),
    ),
]

# Where a step's JSON record is copied into the summary, if the step wrote one
STEP_RECORDS = {"perf-record": "perf_latest.json"}


def load_expected(
    data_dir: Path, manifest: Path | None, steps: Sequence[Step] = ()
) -> tuple[dict[str, str], list[str]]:
    """
    The sha256 each reference file must have, and any problems with the manifest itself.

    Reads `manifest`, else BUNDLE.json, else MANIFEST.json in `data_dir`. The manifest must
    list REQUIRED and every input of `steps`. Chains are also held to the checksums pinned
    in the package, whatever the manifest says.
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

    needed = dict.fromkeys([*REQUIRED, *(rel for step in steps for rel in step.inputs)])
    problems = [
        f"manifest {path.name} does not list {rel}" for rel in needed if rel not in expected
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


def verify_data(
    data_dir: Path, manifest: Path | None = None, steps: Sequence[Step] = ()
) -> tuple[dict[str, str], list[str]]:
    """
    Check every file the manifest lists exists in `data_dir` and matches its sha256, and
    that the manifest lists every input of `steps`.

    Returns:
        (sha256 of each file found, problems); the run may go on only if there are none
    """
    expected, problems = load_expected(data_dir, manifest, steps)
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
    """
    Outcome counts from a pytest --junitxml file; all zero if it was not written.

    JUnit writes an xfail as a <skipped type="pytest.xfail">; it is counted as xfailed, not
    skipped. That is only safe because of the rules tests/test_tiers.py enforces:
      - xfail_strict is on in pyproject.toml, so an xfail that passes fails the run;
      - every vm or release xfail marker runs (no run=False), is not strict=False, and
        names the exception it expects with a raises= narrower than Exception, so it cannot
        hide a test that did not run or that fails some other way (TestTierXfails);
      - no test calls pytest's imperative xfail, which those marker checks cannot see.
    """
    counts = {"passed": 0, "failed": 0, "errors": 0, "skipped": 0, "xfailed": 0}
    try:
        root = ET.parse(junit).getroot()
    except (OSError, ET.ParseError):
        return counts
    for case in root.iter("testcase"):
        if case.find("failure") is not None:
            counts["failed"] += 1
        elif case.find("error") is not None:
            counts["errors"] += 1
        elif (skip := case.find("skipped")) is not None:
            counts["xfailed" if skip.get("type") == "pytest.xfail" else "skipped"] += 1
        else:
            counts["passed"] += 1
    return counts


def _pytest_result(argv: list[str], env: dict[str, str]) -> dict[str, object]:
    """Run pytest; a skipped test fails it, as any non-zero exit (5: none collected) does."""
    with tempfile.TemporaryDirectory() as tmp:
        junit = Path(tmp) / "pytest.xml"
        result = run_step("pytest", [*argv, f"--junitxml={junit}"], env)
        counts = pytest_counts(junit)
    result["counts"] = counts
    if counts["skipped"]:
        result["status"] = "failed"
        result["output_tail"] = [
            *result["output_tail"],  # type: ignore[misc]
            f"{counts['skipped']} vm/release test(s) skipped; a tier test must run or fail",
        ]
    return result


def _release_tests(pytest_args: list[str], env: dict[str, str]) -> dict[str, object]:
    """Whether any release-marked test is collected; --release with none fails."""
    argv = [sys.executable, "-m", "pytest", "-m", "release", "--collect-only", "-q"]
    result = run_step("release-tests", [*argv, *pytest_args], env)
    if result["returncode"] == 5:
        result["status"] = "failed"
        result["output_tail"] = [
            *result["output_tail"],  # type: ignore[misc]
            "--release collected no release-marked test; add them before V4",
        ]
    return result


def _step_record(name: str, work_dir: Path) -> object | None:
    """The JSON record a step wrote under {work}, to keep in the summary."""
    rel = STEP_RECORDS.get(name)
    if rel is None:
        return None
    try:
        record: object = json.loads((work_dir / rel).read_text())
    except (OSError, ValueError):
        return None
    return record


def run_tier(
    data_dir: Path,
    manifest: Path | None,
    release: bool,
    commit: str,
    steps: Sequence[Step],
    pytest_args: list[str],
    work_dir: Path | None = None,
) -> dict[str, object]:
    """Verify the data, run pytest and the steps, and return the summary."""
    started = time.monotonic()
    started_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    hashes, problems = verify_data(data_dir, manifest, steps)
    pytest_result: dict[str, object] | None = None
    release_result: dict[str, object] | None = None
    step_results: list[dict[str, object]] = []
    if not problems:
        env = {**os.environ, "YALLHAP_TEST_DATA": str(data_dir), "YALLHAP_COMMIT": commit}
        marker = "vm or release" if release else "vm"
        argv = [sys.executable, "-m", "pytest", "-m", marker, *pytest_args]
        pytest_result = _pytest_result(argv, env)
        if release:
            release_result = _release_tests(pytest_args, env)
        with tempfile.TemporaryDirectory() as tmp:
            work = work_dir if work_dir is not None else Path(tmp)
            work.mkdir(parents=True, exist_ok=True)
            subs = {
                "{python}": sys.executable,
                "{repo}": str(REPO),
                "{data}": str(data_dir),
                "{work}": str(work),
            }
            for step in steps:
                result = run_step(step.name, [_fill(a, subs) for a in step.argv], env)
                record = _step_record(step.name, work)
                if record is not None:
                    result["record"] = record
                step_results.append(result)
    everything = [pytest_result, *step_results]
    if release:
        everything.append(release_result)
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
        "release_tests": release_result,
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
@click.option(
    "--work",
    "work_dir",
    type=click.Path(file_okay=False, path_type=Path),
    help="Scratch directory for the steps' outputs [default: OUT's name + '-work' beside it]",
)
@click.argument("pytest_args", nargs=-1, type=click.UNPROCESSED)
def main(
    data_dir: Path,
    bundle: str | None,
    manifest: Path | None,
    release: bool,
    out: Path,
    commit: str | None,
    work_dir: Path | None,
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
        data_dir,
        manifest,
        release,
        commit or git_commit(REPO),
        STEPS,
        list(pytest_args),
        work_dir if work_dir is not None else out.parent / f"{out.stem}-work",
    )
    out.write_text(json.dumps(summary, indent=2) + "\n")
    for problem in summary["data_problems"]:  # type: ignore[attr-defined]
        click.echo(f"DATA: {problem}", err=True)
    for result in [
        summary["pytest"],
        summary["release_tests"],
        *summary["steps"],  # type: ignore[misc]
    ]:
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
