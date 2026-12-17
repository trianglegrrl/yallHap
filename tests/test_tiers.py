"""
The test tiers (K9): the default run leaves out the vm and release tiers, their data
helper fails rather than skips, and scripts/vm_tier.py refuses data that does not match
its manifest and writes a summary.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import conftest
import pytest

from yallhap.liftover import CHAIN_SHA256

ROOT = Path(__file__).parent.parent


def _load_vm_tier() -> ModuleType:
    spec = importlib.util.spec_from_file_location("vm_tier", ROOT / "scripts" / "vm_tier.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["vm_tier"] = module
    spec.loader.exec_module(module)
    return module


vm_tier = _load_vm_tier()


def _pytest(args: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    """Run pytest under this repo's config (addopts, markers) on files outside it."""
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-c", str(ROOT / "pyproject.toml"), "--rootdir", str(cwd)]
        + ["-p", "no:cacheprovider", *args, str(cwd)],
        capture_output=True,
        text=True,
        cwd=cwd,
        timeout=120,
    )


class TestDefaultRun:
    def test_default_run_deselects_vm_and_release_tests(self, tmp_path: Path) -> None:
        (tmp_path / "test_x.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n"
            "def test_vm(): raise AssertionError('ran')\n"
            "@pytest.mark.release\n"
            "def test_release(): raise AssertionError('ran')\n"
            "def test_fast(): pass\n"
        )
        done = _pytest(["-q"], tmp_path)
        assert done.returncode == 0, done.stdout
        assert "1 passed, 2 deselected" in done.stdout

    def test_marker_option_selects_them(self, tmp_path: Path) -> None:
        (tmp_path / "test_x.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_vm(): pass\ndef test_fast(): pass\n"
        )
        done = _pytest(["-q", "-m", "vm"], tmp_path)
        assert "1 passed, 1 deselected" in done.stdout

    def test_markers_are_registered(self, tmp_path: Path) -> None:
        (tmp_path / "test_x.py").write_text("def test_fast(): pass\n")
        done = _pytest(["--markers"], tmp_path)
        assert "@pytest.mark.vm" in done.stdout and "@pytest.mark.release" in done.stdout


class TestRequireData:
    def test_unset_variable_fails_not_skips(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.delenv(conftest.TEST_DATA_ENV, raising=False)
        with pytest.raises(pytest.fail.Exception, match="YALLHAP_TEST_DATA is not set"):
            conftest.require_data("yfull_tree.json")

    def test_empty_variable_fails(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv(conftest.TEST_DATA_ENV, "")
        with pytest.raises(pytest.fail.Exception):
            conftest.test_data()

    def test_missing_file_fails_naming_it(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        monkeypatch.setenv(conftest.TEST_DATA_ENV, str(tmp_path))
        with pytest.raises(pytest.fail.Exception, match="yfull_tree.json"):
            conftest.require_data("yfull_tree.json")

    def test_present_file_is_returned(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        (tmp_path / "yfull_tree.json").write_text("{}")
        monkeypatch.setenv(conftest.TEST_DATA_ENV, str(tmp_path))
        assert conftest.require_data("yfull_tree.json") == tmp_path / "yfull_tree.json"


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


@pytest.fixture
def data_dir(tmp_path: Path) -> Path:
    """A tiny data directory with a download-style MANIFEST.json."""
    files = {"yfull_tree.json": "tree", "ybrowse_snps_grch38.csv": "snps"}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    manifest = {name: {"sha256": _sha(text), "size": len(text)} for name, text in files.items()}
    (tmp_path / "MANIFEST.json").write_text(json.dumps(manifest))
    return tmp_path


class TestVerifyData:
    def test_matching_files_pass_and_are_hashed(self, data_dir: Path) -> None:
        hashes, problems = vm_tier.verify_data(data_dir)
        assert problems == []
        assert hashes["yfull_tree.json"] == _sha("tree")

    def test_tampered_file_fails_naming_it(self, data_dir: Path) -> None:
        (data_dir / "yfull_tree.json").write_text("tree, edited")
        _, problems = vm_tier.verify_data(data_dir)
        assert len(problems) == 1 and "yfull_tree.json" in problems[0]
        assert "does not match" in problems[0]

    def test_missing_file_fails_naming_it(self, data_dir: Path) -> None:
        (data_dir / "ybrowse_snps_grch38.csv").unlink()
        _, problems = vm_tier.verify_data(data_dir)
        assert problems == [f"ybrowse_snps_grch38.csv: missing from {data_dir}"]

    def test_manifest_that_omits_a_required_file_fails(self, data_dir: Path) -> None:
        manifest = json.loads((data_dir / "MANIFEST.json").read_text())
        del manifest["yfull_tree.json"]
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest))
        _, problems = vm_tier.verify_data(data_dir)
        assert any("does not list yfull_tree.json" in p for p in problems)

    def test_no_manifest_fails(self, tmp_path: Path) -> None:
        _, problems = vm_tier.verify_data(tmp_path)
        assert problems and "no BUNDLE.json" in problems[0]

    def test_bundle_manifest_is_read_in_preference(self, data_dir: Path) -> None:
        (data_dir / "yfull_tree.json").write_text("other tree")
        bundle = {"files": {"yfull_tree.json": {"sha256": _sha("other tree")}}}
        (data_dir / "BUNDLE.json").write_text(json.dumps(bundle))
        _, problems = vm_tier.verify_data(data_dir)
        assert problems == ["manifest BUNDLE.json does not list ybrowse_snps_grch38.csv"]

    def test_a_chain_that_is_not_the_pinned_one_fails_even_if_the_manifest_agrees(
        self, data_dir: Path
    ) -> None:
        name = "grch38-chm13v2.chain"
        (data_dir / "liftover").mkdir()
        (data_dir / "liftover" / name).write_text("reversed chain")
        manifest = json.loads((data_dir / "MANIFEST.json").read_text())
        manifest[f"liftover/{name}"] = {"sha256": _sha("reversed chain")}
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest))
        _, problems = vm_tier.verify_data(data_dir)
        assert any(CHAIN_SHA256[name][:12] in p for p in problems)

    def test_a_chain_on_disk_but_not_in_the_manifest_is_held_to_the_pin(
        self, data_dir: Path
    ) -> None:
        (data_dir / "liftover").mkdir()
        (data_dir / "liftover" / "hg19-chm13v2.chain").write_text("not the chain")
        _, problems = vm_tier.verify_data(data_dir)
        assert any("hg19-chm13v2.chain" in p and "does not match" in p for p in problems)


def _run(data_dir: Path, steps: list, pytest_args: list[str]) -> dict:
    return vm_tier.run_tier(data_dir, None, False, "abc123", steps, pytest_args)


class TestSummary:
    def test_bad_data_stops_before_anything_runs(self, data_dir: Path) -> None:
        (data_dir / "yfull_tree.json").unlink()
        summary = _run(
            data_dir, [vm_tier.Step("never", [sys.executable, "-c", "raise SystemExit(0)"])], []
        )
        assert summary["passed"] is False
        assert summary["pytest"] is None and summary["steps"] == []
        assert summary["data_problems"]

    def test_summary_shape_and_pass(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import os, pytest\n"
            "@pytest.mark.vm\n"
            "def test_sees_the_data():\n"
            "    assert os.environ['YALLHAP_TEST_DATA']\n"
            "def test_fast_is_left_out(): raise AssertionError\n"
        )
        steps = [vm_tier.Step("ok", [sys.executable, "-c", "print('{data}')"])]
        summary = _run(data_dir, steps, ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is True, summary
        assert summary["commit"] == "abc123"
        assert summary["yallhap_version"]
        assert set(summary["data_sha256"]) == {"yfull_tree.json", "ybrowse_snps_grch38.csv"}
        assert summary["pytest"]["counts"] == {
            "passed": 1,
            "failed": 0,
            "errors": 0,
            "skipped": 0,
            "xfailed": 0,
        }
        assert [s["name"] for s in summary["steps"]] == ["ok"]
        assert summary["steps"][0]["status"] == "passed"
        assert str(data_dir) in summary["steps"][0]["output_tail"][0]
        assert isinstance(summary["steps"][0]["seconds"], float)
        json.dumps(summary)

    def test_failing_step_fails_the_run(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        steps = [vm_tier.Step("bad", [sys.executable, "-c", "raise SystemExit(3)"])]
        summary = _run(data_dir, steps, ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is False
        assert summary["steps"][0]["returncode"] == 3
        assert summary["pytest"]["status"] == "passed"

    def test_failing_vm_test_fails_the_run(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_bad(): assert False\n"
        )
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is False
        assert summary["pytest"]["counts"]["failed"] == 1

    def test_no_vm_tests_collected_fails_the_run(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_none.py").write_text("def test_fast(): pass\n")
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is False
        assert summary["pytest"]["returncode"] == 5

    def test_skipped_vm_test_fails_the_run(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n"
            "def test_ok(): pass\n"
            "@pytest.mark.vm\n"
            "def test_skips(): pytest.skip('optional input missing')\n"
        )
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["pytest"]["counts"]["skipped"] == 1
        assert summary["pytest"]["status"] == "failed"
        assert summary["passed"] is False

    def test_xfailed_vm_test_is_not_counted_as_a_skip(
        self, data_dir: Path, tmp_path_factory
    ) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n"
            "def test_ok(): pass\n"
            "@pytest.mark.vm\n"
            "@pytest.mark.xfail(strict=True, raises=AssertionError)\n"
            "def test_known(): assert False\n"
        )
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["pytest"]["counts"]["skipped"] == 0
        assert summary["pytest"]["counts"]["xfailed"] == 1
        assert summary["passed"] is True, summary

    def test_release_run_with_no_release_tests_fails(
        self, data_dir: Path, tmp_path_factory
    ) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        args = ["-c", str(ROOT / "pyproject.toml"), str(tests)]
        summary = vm_tier.run_tier(data_dir, None, True, "abc123", [], args)
        assert summary["pytest"]["status"] == "passed"
        assert summary["release_tests"]["status"] == "failed"
        assert summary["passed"] is False

    def test_a_non_strict_xfail_that_passes_fails_the_run(
        self, data_dir: Path, tmp_path_factory
    ) -> None:
        """xfail_strict is on: an xfail without strict= that passes is an error, not a pass."""
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n"
            "@pytest.mark.xfail(raises=AssertionError)\n"
            "def test_fixed_now(): pass\n"
        )
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is False

    def test_no_release_tests_keeps_pytests_own_output(
        self, data_dir: Path, tmp_path_factory
    ) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        args = ["-c", str(ROOT / "pyproject.toml"), str(tests)]
        tail = vm_tier.run_tier(data_dir, None, True, "abc123", [], args)["release_tests"][
            "output_tail"
        ]
        assert tail[-1] == "--release collected no release-marked test; add them before V4"
        assert len(tail) > 1 and any("deselected" in line for line in tail)

    def test_release_run_with_a_release_test_passes(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n"
            "def test_ok(): pass\n"
            "@pytest.mark.release\n"
            "def test_release(): pass\n"
        )
        args = ["-c", str(ROOT / "pyproject.toml"), str(tests)]
        summary = vm_tier.run_tier(data_dir, None, True, "abc123", [], args)
        assert summary["release_tests"]["status"] == "passed"
        assert summary["pytest"]["counts"]["passed"] == 2
        assert summary["passed"] is True, summary

    def test_plain_vm_run_has_no_release_check(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        summary = _run(data_dir, [], ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["release_tests"] is None
        assert summary["passed"] is True

    def test_steps_get_the_commit_and_a_work_directory(
        self, data_dir: Path, tmp_path_factory
    ) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        work = tmp_path_factory.mktemp("work")
        step = vm_tier.Step(
            "env",
            [sys.executable, "-c", "import os; print(os.environ['YALLHAP_COMMIT'], '{work}')"],
        )
        summary = vm_tier.run_tier(
            data_dir,
            None,
            False,
            "abc123",
            [step],
            ["-c", str(ROOT / "pyproject.toml"), str(tests)],
            work_dir=work,
        )
        assert summary["steps"][0]["output_tail"] == [f"abc123 {work}"]

    def test_perf_record_is_kept_in_the_summary(self, data_dir: Path, tmp_path_factory) -> None:
        tests = tmp_path_factory.mktemp("vmtests")
        (tests / "test_vm_dummy.py").write_text(
            "import pytest\n@pytest.mark.vm\ndef test_ok(): pass\n"
        )
        write = "import json; open('{work}/perf_latest.json', 'w').write(json.dumps({'metrics': {'a': 1}}))"
        summary = vm_tier.run_tier(
            data_dir,
            None,
            False,
            "abc123",
            [vm_tier.Step("perf-record", [sys.executable, "-c", write])],
            ["-c", str(ROOT / "pyproject.toml"), str(tests)],
            work_dir=tmp_path_factory.mktemp("work"),
        )
        assert summary["steps"][0]["record"] == {"metrics": {"a": 1}}

    def test_registered_nesting_step_has_ceilings(self) -> None:
        steps = {step.name: step for step in vm_tier.STEPS}
        assert "isogg-nesting" in steps
        argv = steps["isogg-nesting"].argv
        assert "--ceiling" in argv and "{data}/yfull_tree.json" in argv


class TestStepInputs:
    def test_every_data_file_a_step_reads_is_one_of_its_inputs(self) -> None:
        for step in vm_tier.STEPS:
            read = {a.split("{data}/", 1)[1] for a in step.argv if "{data}/" in a}
            assert read <= set(step.inputs), step.name

    def test_steps_that_read_the_whole_data_directory_name_their_inputs(self) -> None:
        for step in vm_tier.STEPS:
            if "{data}" in step.argv:
                assert step.inputs, step.name

    def test_no_step_writes_into_the_committed_results(self) -> None:
        for step in vm_tier.STEPS:
            outputs = [
                step.argv[i + 1]
                for i, a in enumerate(step.argv[:-1])
                if a in ("--out", "--calls-out", "--workdir")
            ]
            assert all(o.startswith("{work}/") for o in outputs), (step.name, outputs)

    def test_a_step_input_the_manifest_does_not_list_fails(self, data_dir: Path) -> None:
        step = vm_tier.Step("needs-isogg", ["true"], ("isogg_snps_grch38.txt",))
        _, problems = vm_tier.verify_data(data_dir, None, [step])
        assert any("does not list isogg_snps_grch38.txt" in p for p in problems)

    def test_a_step_input_listed_but_missing_fails(self, data_dir: Path) -> None:
        manifest = json.loads((data_dir / "MANIFEST.json").read_text())
        manifest["isogg_snps_grch38.txt"] = {"sha256": _sha("isogg")}
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest))
        step = vm_tier.Step("needs-isogg", ["true"], ("isogg_snps_grch38.txt",))
        _, problems = vm_tier.verify_data(data_dir, None, [step])
        assert problems == [f"isogg_snps_grch38.txt: missing from {data_dir}"]

    def test_a_step_input_present_and_listed_is_hashed(self, data_dir: Path) -> None:
        manifest = json.loads((data_dir / "MANIFEST.json").read_text())
        manifest["isogg_snps_grch38.txt"] = {"sha256": _sha("isogg")}
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest))
        (data_dir / "isogg_snps_grch38.txt").write_text("isogg")
        step = vm_tier.Step("needs-isogg", ["true"], ("isogg_snps_grch38.txt",))
        hashes, problems = vm_tier.verify_data(data_dir, None, [step])
        assert problems == [] and hashes["isogg_snps_grch38.txt"] == _sha("isogg")


def test_commit_outside_a_checkout_is_unknown(tmp_path: Path) -> None:
    assert vm_tier.git_commit(tmp_path) == "unknown"


# A plugin that prints each collected item's xfail markers as JSON lines
_XFAIL_REPORTER = """
import json
def pytest_collection_finish(session):
    for item in session.items:
        for mark in item.iter_markers("xfail"):
            print("XFAIL " + json.dumps({
                "test": item.nodeid,
                "run": mark.kwargs.get("run", True),
                "raises": repr(mark.kwargs.get("raises")),
                "strict": mark.kwargs.get("strict"),
            }))
    print(f"COLLECTED {len(session.items)}")
"""


def _tier_xfails(paths: list[str], cwd: Path, tmp_path: Path) -> tuple[int, list[dict]]:
    (tmp_path / "xfail_reporter.py").write_text(_XFAIL_REPORTER)
    done = subprocess.run(
        [sys.executable, "-m", "pytest", "-c", str(ROOT / "pyproject.toml"), "--rootdir", str(cwd)]
        + ["-p", "no:cacheprovider", "-p", "xfail_reporter", "-m", "vm or release"]
        + ["--collect-only", "-q", *paths],
        capture_output=True,
        text=True,
        cwd=cwd,
        env={**__import__("os").environ, "PYTHONPATH": f"{tmp_path}:{ROOT / 'src'}"},
        timeout=120,
    )
    lines = done.stdout.splitlines()
    collected = [int(line.split()[1]) for line in lines if line.startswith("COLLECTED ")]
    assert collected, done.stdout + done.stderr
    marks = [json.loads(line[len("XFAIL ") :]) for line in lines if line.startswith("XFAIL ")]
    return collected[0], marks


# raises= these is no narrower than no raises= at all
_TOO_BROAD = {"None", repr(Exception), repr(BaseException)}


def _xfail_problems(marks: list[dict]) -> list[str]:
    """A vm or release xfail must run, stay strict, and name an exception narrower than Exception."""
    return [
        f"{m['test']}: xfail must run, stay strict and name a specific raises="
        for m in marks
        if m["run"] is not True or m["strict"] is False or m["raises"] in _TOO_BROAD
    ]


class TestTierXfails:
    def test_the_check_catches_a_loose_xfail(self, tmp_path: Path) -> None:
        tests = tmp_path / "t"
        tests.mkdir()
        (tests / "test_vm_loose.py").write_text(
            "import pytest\n"
            "@pytest.mark.vm\n@pytest.mark.xfail\ndef test_a(): pass\n"
            "@pytest.mark.vm\n@pytest.mark.xfail(run=False, raises=AssertionError)\n"
            "def test_b(): pass\n"
            "@pytest.mark.vm\n@pytest.mark.xfail(raises=AssertionError)\ndef test_c(): pass\n"
            "@pytest.mark.vm\n@pytest.mark.xfail(raises=Exception)\ndef test_d(): pass\n"
            "@pytest.mark.vm\n@pytest.mark.xfail(raises=BaseException)\ndef test_e(): pass\n"
            "@pytest.mark.vm\n@pytest.mark.xfail(strict=False, raises=AssertionError)\n"
            "def test_f(): pass\n"
        )
        _, marks = _tier_xfails([str(tests)], tests, tmp_path)
        flagged = {problem.split("::")[-1].split(":")[0] for problem in _xfail_problems(marks)}
        assert flagged == {"test_a", "test_b", "test_d", "test_e", "test_f"}

    def test_every_vm_and_release_xfail_runs_and_names_its_exception(self, tmp_path: Path) -> None:
        collected, marks = _tier_xfails([str(ROOT / "tests")], ROOT, tmp_path)
        assert collected > 0
        assert _xfail_problems(marks) == []


def test_no_test_calls_xfail_imperatively() -> None:
    """An imperative xfail call has no strict= or raises=, so the marker checks cannot see it."""
    call = "pytest." + "xfail("
    offenders = [
        f"{path.name}:{n}"
        for path in sorted((ROOT / "tests").glob("*.py"))
        for n, line in enumerate(path.read_text().splitlines(), 1)
        if call in line
    ]
    assert offenders == []


def test_xfail_strict_is_on() -> None:
    import tomllib

    config = tomllib.loads((ROOT / "pyproject.toml").read_text())
    assert config["tool"]["pytest"]["ini_options"]["xfail_strict"] is True


def test_subprocesses_measure_coverage_with_the_repo_config(tmp_path: Path) -> None:
    """
    A subprocess a test starts, in any directory, reads this repo's coverage config.

    Under --cov, pytest-cov (before version 7) starts coverage in subprocesses, and hands them its
    --cov-config file only if that exists; the default (.coveragerc) doesn't, so each
    searched its own working directory. One started in a temporary directory measured
    lines without branches, and combining that with the branch data failed the run
    (DataError). conftest.py points COVERAGE_RCFILE at pyproject.toml for them.
    """
    done = subprocess.run(
        [sys.executable, "-c", "import coverage; print(coverage.Coverage().config.branch)"],
        capture_output=True,
        text=True,
        cwd=tmp_path,
        timeout=60,
    )
    assert done.stdout.strip() == "True", done.stderr
