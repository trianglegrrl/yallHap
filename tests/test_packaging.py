"""Checks on the package metadata in pyproject.toml and the files shipped with it."""

from __future__ import annotations

import re
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

import yallhap
from yallhap.classifier import HaplogroupCall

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
    """pandas was required though classification never imports it; numpy holds the calls."""
    project = _pyproject()["project"]
    assert _requirement_names(project["dependencies"]) == {
        "pysam",
        "click",
        "requests",
        "pyliftover",
        "numpy",
    }


def test_cli_imports_without_pandas() -> None:
    """The CLI and classifier must load when pandas is not installed."""
    blocked = "import sys; sys.modules['pandas'] = None; "
    modules = "yallhap, yallhap.cli, yallhap.classifier, yallhap.bayesian, yallhap.bam"
    done = subprocess.run(
        [sys.executable, "-c", f"{blocked}import {modules}"], capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr


def test_licence_is_mit_everywhere_it_is_stated() -> None:
    """2.0.0 is MIT; releases up to 1.0.1 were PolyForm Noncommercial."""
    project = _pyproject()["project"]
    assert project["license"] == "MIT"
    assert project["license-files"] == ["LICENSE"]
    assert not [c for c in project["classifiers"] if c.startswith("License ::")]
    assert (REPO / "LICENSE").read_text().startswith("MIT License\n")
    assert "| **yallHap software** | MIT" in (REPO / "ZENODO_MANIFEST.md").read_text()
    assert "PolyForm" not in (REPO / "scripts" / "prep_for_zenodo.py").read_text()
    readme = (REPO / "README.md").read_text()
    assert "License-MIT" in readme
    assert "up to 1.0.1 were released under the PolyForm Noncommercial" in readme


class TestOneVersion:
    """D3: the version is written once, in yallhap/__init__.py, and everything else agrees."""

    def test_pyproject_reads_it_from_the_package(self) -> None:
        config = _pyproject()
        assert "version" not in config["project"]
        assert config["project"]["dynamic"] == ["version"]
        assert config["tool"]["setuptools"]["dynamic"]["version"] == {"attr": "yallhap.__version__"}

    def test_citation_file_names_it(self) -> None:
        citation = (REPO / "CITATION.cff").read_text()
        assert f"\nversion: {yallhap.__version__}\n" in citation

    def test_changelog_has_an_entry_for_it(self) -> None:
        changelog = (REPO / "CHANGELOG.md").read_text()
        assert f"\n## {yallhap.__version__} " in changelog

    def test_nextflow_manifest_names_it(self) -> None:
        config = (REPO / "pipelines" / "nextflow" / "nextflow.config").read_text()
        assert re.search(r"\bversion\s*=\s*'([^']+)'", config).group(1) == yallhap.__version__

    def test_results_record_it(self) -> None:
        call = HaplogroupCall(sample="S1", haplogroup="NA", confidence=0.0)
        assert call.to_dict()["yallhap_version"] == yallhap.__version__


def _tracked_files() -> list[str]:
    """Files git tracks; none outside a checkout or where git isn't installed."""
    try:
        listing = subprocess.run(
            ["git", "ls-files"], cwd=REPO, capture_output=True, text=True, check=False
        )
    except OSError:
        return []
    return listing.stdout.split() if listing.returncode == 0 else []


def test_sdist_ships_what_the_tests_read() -> None:
    """Without MANIFEST.in the sdist held the test modules but not their fixtures,
    nor the scripts, workflows and documents they check: 67 errors from the sdist."""
    tracked = _tracked_files()
    if not tracked:
        pytest.skip("not a git checkout (running from the sdist)")
    # MANIFEST.in is kept to `graft DIR` and `include FILE ...` so this can read it
    grafted: tuple[str, ...] = ()
    included: set[str] = set()
    for line in (REPO / "MANIFEST.in").read_text().splitlines():
        command, *args = line.split() or [""]
        if command == "graft":
            grafted += tuple(f"{arg}/" for arg in args)
        elif command == "include":
            included |= set(args)
    shipped = {f for f in tracked if f.startswith(grafted) or f in included}

    needed_dirs = ("tests/", "scripts/", "docs/", "pipelines/", "results/")
    needed_files = {"CHANGELOG.md", "CITATION.cff", "ZENODO_MANIFEST.md", "REFERENCE_DATA.md"}
    needed = {f for f in tracked if f.startswith(needed_dirs) or f in needed_files}

    assert needed - shipped == set()


def test_no_tool_state_is_tracked() -> None:
    assert [f for f in _tracked_files() if "/.omc/" in f or f.startswith(".omc/")] == []


def test_release_workflow_publishes_by_trusted_publishing() -> None:
    """A version tag publishes to PyPI from CI, with no stored token, and only if the
    tag is the version in the package."""
    workflow = REPO / ".github" / "workflows" / "release.yml"
    if not workflow.exists():
        pytest.skip("no .github directory (running from the sdist)")
    text = workflow.read_text()

    assert 'tags: ["v*"]' in text
    assert "id-token: write" in text
    assert "pypa/gh-action-pypi-publish@" in text
    assert "secrets." not in text and "password:" not in text
    assert "github.ref_name" in text and "check_release.py --tag" in text
    # Only a push publishes, and a pre-release goes to TestPyPI by check_release.py's rule
    assert text.count("github.event_name == 'push'") == 2
    assert "needs.build.outputs.route == 'pypi'" in text
    assert "needs.build.outputs.route == 'testpypi'" in text


def _declared_pythons() -> list[str]:
    pyproject = (REPO / "pyproject.toml").read_text()
    return re.findall(r'"Programming Language :: Python :: (3\.\d+)"', pyproject)


def _ci_workflow() -> str:
    workflow = REPO / ".github" / "workflows" / "ci.yml"
    if not workflow.exists():
        pytest.skip("no .github directory (running from the sdist)")
    return workflow.read_text()


def test_ci_tests_the_newest_declared_python_on_every_push() -> None:
    ci = _ci_workflow()
    declared = _declared_pythons()
    newest = max(declared, key=lambda v: int(v.split(".")[1]))
    fast = ci.split("  test:\n", 1)[1].split("\n  full-matrix:", 1)[0]
    assert f'python-version: "{newest}"\n            min-pins: false' in fast


def test_ci_nightly_matrix_covers_every_declared_python() -> None:
    ci = _ci_workflow()
    match = re.search(r"os: \[ubuntu-latest\]\n\s+python-version: \[([^\]]*)\]", ci)
    assert match is not None
    assert re.findall(r"3\.\d+", match.group(1)) == _declared_pythons()


MACOS_RUNNER = "runs-on: [self-hosted, macOS, ARM64, popgen-mac]"
MACOS_ONLY_WHEN = (
    "    if: github.event_name == 'workflow_dispatch' || startsWith(github.ref, 'refs/tags/v')\n"
)


def _macos_release_job(ci: str) -> str:
    return ci.split("\n  macos-release:\n", 1)[1].split("\n  dist:\n", 1)[0]


def test_ci_release_tests_macos_on_every_declared_python() -> None:
    # macOS runs in CI only for a release, so that run has to cover every version
    job = _macos_release_job(_ci_workflow())
    # the whole condition: the job runs on the owner's own Mac, so nothing may widen it
    assert [line + "\n" for line in job.splitlines() if line.lstrip().startswith("if:")] == [
        MACOS_ONLY_WHEN
    ]
    assert MACOS_RUNNER in job
    # setup-python installs with sudo on a self-hosted Mac; uv needs none
    assert "actions/setup-python" not in job
    assert "uv venv --python ${{ matrix.python-version }}" in job
    match = re.search(r"python-version: \[([^\]]*)\]", job)
    assert match is not None
    assert re.findall(r"3\.\d+", match.group(1)) == _declared_pythons()


def test_no_other_job_runs_on_macos_or_the_owners_runner() -> None:
    ci = _ci_workflow()
    workflows = sorted((REPO / ".github" / "workflows").glob("*.y*ml"))
    assert len(workflows) > 1
    for workflow in workflows:
        text = workflow.read_text()
        if workflow.name == "ci.yml":
            assert text.count(MACOS_RUNNER) == 1
            text = text.replace(_macos_release_job(ci), "")
        for line in text.splitlines():
            if not line.lstrip().startswith(("runs-on:", "os:", "- os:")):
                continue
            for word in ("self-hosted", "popgen-mac", "macos", "ARM64"):
                assert word.lower() not in line.lower(), f"{workflow.name}: {line.strip()}"


DIST_DIGEST = "(cd dist && LC_ALL=C sha256sum -- * | sha256sum | cut -d' ' -f1)"


def test_release_publishes_only_the_files_the_build_job_made() -> None:
    # The macOS tests run on the owner's own Mac before the build. The built files
    # reach the publish job through the artifact store, so the publish job checks
    # them against a digest the build job hands over directly.
    workflow = REPO / ".github" / "workflows" / "release.yml"
    if not workflow.exists():
        pytest.skip("no .github directory (running from the sdist)")
    text = workflow.read_text()
    build = text.split("\n  build:\n", 1)[1].split("\n  publish:\n", 1)[0]
    assert "      digest: ${{ steps.digest.outputs.digest }}\n" in build
    assert f'echo "digest=$({DIST_DIGEST[1:-1]})" >> "$GITHUB_OUTPUT"' in build
    assert build.index("id: digest") < build.index("actions/upload-artifact")
    for name, rest in (("publish", "\n  testpypi:\n"), ("testpypi", None)):
        job = text.split(f"\n  {name}:\n", 1)[1]
        job = job.split(rest, 1)[0] if rest else job
        assert "EXPECTED: ${{ needs.build.outputs.digest }}" in job
        assert f'test -n "$EXPECTED" && test "${DIST_DIGEST}" = "$EXPECTED"' in job
        check = job.index('= "$EXPECTED"')
        assert (
            job.index("actions/download-artifact")
            < check
            < job.index("pypa/gh-action-pypi-publish")
        )


def test_ci_checks_the_harness_declarations_at_the_pinned_commit() -> None:
    """The hk job installs harnesskit at the commit the pin file names, never from a
    branch, and runs both checks that need no artefact."""
    job = _ci_workflow().split("\n  harness:\n", 1)[1].split("\n  test:\n", 1)[0]
    assert re.findall(r"^ +(?:- )?run: (.*)$", job, re.M) == [
        'pip install "git+https://github.com/trianglegrrl/harnesskit'
        '@$(cat harness/HARNESSKIT_COMMIT)"',
        "hk bench check --imports",
        "hk log check",
    ]
    # Keys that could skip a step, or let it pass without running its command
    assert not re.search(r"^ +(?:- )?(?:if|needs|shell|continue-on-error):", job, re.M)
    pin = (REPO / "harness" / "HARNESSKIT_COMMIT").read_text().strip()
    assert re.fullmatch(r"[0-9a-f]{40}", pin)
