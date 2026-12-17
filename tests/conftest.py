"""
Pytest configuration and fixtures for yallhap tests.
"""

import contextlib
import os
import shutil
import signal
import subprocess
import time
from collections.abc import Iterator
from multiprocessing import resource_tracker
from pathlib import Path

import pytest

# Path to test fixtures
FIXTURES_DIR = Path(__file__).parent / "fixtures"

# Under --cov, pytest-cov (before version 7) starts coverage in every subprocess a test
# starts, and passes it the --cov-config file only if that exists; the default
# (.coveragerc) doesn't, so a subprocess searched its own working directory for a
# config. One started elsewhere measured without branches, and combining its data with
# the branch data failed the run. Coverage reads COVERAGE_RCFILE before searching;
# subprocesses inherit it.
os.environ.setdefault(
    "COVERAGE_RCFILE", str(Path(__file__).resolve().parent.parent / "pyproject.toml")
)

# A process a test leaves running keeps the run's stdout open, so `pytest | grep` never
# ends, though pytest has. These guards fail the test (or the session) that left one, and
# stop it. pgrep is slow on macOS, so per test it runs only after a test that called
# os.fork() (a fork pool). A process started by subprocess, a spawn pool or posix_spawn
# runs no fork hook, so one of those left running is caught only at the session's end.
PGREP = shutil.which("pgrep")
CHILD_EXIT_GRACE_S = 2.0
_forks_seen = 0


def _count_fork() -> None:
    global _forks_seen
    _forks_seen += 1


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_parent=_count_fork)


def _helper_pids() -> set[int]:
    """multiprocessing's resource tracker and forkserver: each starts once, on first use,
    and lives as long as this process."""
    pids = {getattr(resource_tracker._resource_tracker, "_pid", None)}
    with contextlib.suppress(ImportError):  # no forkserver on Windows
        from multiprocessing import forkserver

        pids.add(getattr(forkserver._forkserver, "_forkserver_pid", None))
    return {pid for pid in pids if pid is not None}


def _exited(pid: int) -> bool:
    """Reaps `pid` if it has exited (a zombie still shows in pgrep's list)."""
    try:
        done, _ = os.waitpid(pid, os.WNOHANG)
    except ChildProcessError:  # already reaped elsewhere
        return True
    return done == pid


def _child_pids(pgrep: str) -> set[int]:
    """This process's children still running, less multiprocessing's helpers."""
    out = subprocess.run(
        [pgrep, "-P", str(os.getpid())], capture_output=True, text=True, check=False
    )
    children = {int(pid) for pid in out.stdout.split()} - _helper_pids()
    return {pid for pid in children if not _exited(pid)}


def _stop_leftover_children(what: str) -> None:
    if PGREP is None:
        return
    deadline = time.monotonic() + CHILD_EXIT_GRACE_S
    left = _child_pids(PGREP)
    while left and time.monotonic() < deadline:  # a pool's workers may still be exiting
        time.sleep(0.05)
        left = _child_pids(PGREP)
    for pid in left:
        with contextlib.suppress(ProcessLookupError):
            os.kill(pid, signal.SIGKILL)
        with contextlib.suppress(ChildProcessError):
            os.waitpid(pid, 0)
    if left:
        pytest.fail(f"{what} left child processes running: {sorted(left)}", pytrace=False)


@pytest.fixture(autouse=True)
def _no_forked_process_outlives_its_test() -> Iterator[None]:
    before = _forks_seen
    yield
    if _forks_seen != before:
        _stop_leftover_children("the test")


@pytest.fixture(scope="session", autouse=True)
def _no_process_outlives_the_session() -> Iterator[None]:
    yield
    _stop_leftover_children("the session")


# Every test has a time limit (pytest-timeout), so a hang fails the run instead of
# stalling it: pyproject's `timeout` for the default run, longer for the VM and release
# tiers, whose tests load the full reference data. A test's own timeout marker wins.
DEFAULT_TIMEOUT_S = 300
TIER_TIMEOUT_S = 3600
TIER_MARKERS = ("vm", "release")


def tier_timeouts(items: list[pytest.Item]) -> None:
    for item in items:
        tier = any(item.get_closest_marker(name) for name in TIER_MARKERS)
        if tier and item.get_closest_marker("timeout") is None:
            item.add_marker(pytest.mark.timeout(TIER_TIMEOUT_S))


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    tier_timeouts(items)


@pytest.fixture
def fixtures_dir() -> Path:
    """Return path to fixtures directory."""
    return FIXTURES_DIR


@pytest.fixture
def sample_tree_dict() -> dict:
    """
    Return a minimal tree structure for testing.

    Structure:
        ROOT
        ├── A00
        │   ├── A00a
        │   └── A00b
        └── A0-T
            └── A1
                └── BT
                    └── CT
                        └── R
                            └── R1
                                └── R1b
                                    └── R-L21
    """
    return {
        'ROOT (Y-Chromosome "Adam")': ["A00", "A0-T"],
        "A00": ["A00a", "A00b"],
        "A0-T": ["A1"],
        "A1": ["BT"],
        "BT": ["CT"],
        "CT": ["R"],
        "R": ["R1"],
        "R1": ["R1b"],
        "R1b": ["R-L21"],
    }


@pytest.fixture
def sample_snps_csv(tmp_path: Path) -> Path:
    """Create a sample SNP database CSV for testing."""
    # Aliases are comma-separated, so the field is quoted.
    csv_content = """name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup
L21,"M529,S145",2887478,2655229,C,T,R-L21
M269,,2803636,2571333,G,A,R1b
M343,,2888436,2656183,G,A,R1
M207,,14524515,14279666,A,G,R
M168,,14941780,14696931,C,T,CT
"""
    csv_path = tmp_path / "snps.csv"
    csv_path.write_text(csv_content)
    return csv_path


@pytest.fixture
def sample_vcf(tmp_path: Path) -> Path:
    """Create a sample VCF for testing."""
    vcf_content = """##fileformat=VCFv4.2
##contig=<ID=chrY,length=57227415>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE1
chrY	2655229	.	C	T	100	PASS	.	GT:DP:GQ	1:30:99
chrY	2571333	.	G	A	100	PASS	.	GT:DP:GQ	1:25:99
chrY	2656183	.	G	A	100	PASS	.	GT:DP:GQ	1:28:99
"""
    vcf_path = tmp_path / "sample.vcf"
    vcf_path.write_text(vcf_content)
    return vcf_path


# The VM and release tiers (K9). Their tests carry the `vm` or `release` marker, which the
# default run excludes (pyproject addopts), and read the full reference data from the
# directory named by YALLHAP_TEST_DATA, laid out as 'yallhap download' writes it.
TEST_DATA_ENV = "YALLHAP_TEST_DATA"


def test_data() -> Path:
    """
    The reference data directory for the vm and release tiers.

    Fails, not skips: a tier that quietly ran nothing is the failure it exists to catch.
    """
    value = os.environ.get(TEST_DATA_ENV)
    if not value:
        pytest.fail(
            f"{TEST_DATA_ENV} is not set; this test needs the full reference data "
            "(run it through scripts/vm_tier.py, or set the variable to a "
            "'yallhap download' directory)",
            pytrace=False,
        )
    return Path(value)


def require_data(name: str) -> Path:
    """The path of reference file `name` (e.g. "yfull_tree.json"); fails if it is missing."""
    path = test_data() / name
    if not path.is_file():
        pytest.fail(f"{path} is missing: {TEST_DATA_ENV} must hold {name}", pytrace=False)
    return path


# Tests that read a file from the checkout's history (an earlier record, by commit or blob
# id) skip where it isn't held: an sdist, a git archive tree, a shallow clone. With this
# set to 1 (the full-clone test job), the skip is a failure instead.
REQUIRE_GIT_HISTORY = "YALLHAP_REQUIRE_GIT_HISTORY"
_REPO_ROOT = Path(__file__).resolve().parent.parent


def read_git_object(spec: str, cwd: Path = _REPO_ROOT) -> bytes:
    """The bytes of a git object (`<blob id>` or `<commit>:<path>`) in the checkout's history.

    Skips, with the reason, when git is missing or the object isn't held; fails instead
    when YALLHAP_REQUIRE_GIT_HISTORY=1.
    """
    reason = None
    if shutil.which("git") is None:
        reason = "git is not installed"
    elif (
        subprocess.run(["git", "cat-file", "-e", spec], cwd=cwd, capture_output=True).returncode
        != 0
    ):
        reason = f"{spec} is not in this tree's git history (an sdist, archive or shallow clone)"
    if reason is not None:
        if os.environ.get(REQUIRE_GIT_HISTORY) == "1":
            pytest.fail(f"{reason}, and {REQUIRE_GIT_HISTORY}=1 requires it")
        pytest.skip(reason)
    return subprocess.run(
        ["git", "cat-file", "-p", spec], cwd=cwd, capture_output=True, check=True
    ).stdout
