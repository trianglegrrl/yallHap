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
        summary = _run(data_dir, [("never", [sys.executable, "-c", "raise SystemExit(0)"])], [])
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
        steps = [("ok", [sys.executable, "-c", "print('{data}')"])]
        summary = _run(data_dir, steps, ["-c", str(ROOT / "pyproject.toml"), str(tests)])
        assert summary["passed"] is True, summary
        assert summary["commit"] == "abc123"
        assert summary["yallhap_version"]
        assert set(summary["data_sha256"]) == {"yfull_tree.json", "ybrowse_snps_grch38.csv"}
        assert summary["pytest"]["counts"] == {"passed": 1, "failed": 0, "errors": 0, "skipped": 0}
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
        steps = [("bad", [sys.executable, "-c", "raise SystemExit(3)"])]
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

    def test_registered_nesting_step_has_ceilings(self) -> None:
        names = [name for name, _ in vm_tier.STEPS]
        assert "isogg-nesting" in names
        argv = dict(vm_tier.STEPS)["isogg-nesting"]
        assert "--ceiling" in argv and "{data}/yfull_tree.json" in argv


def test_commit_outside_a_checkout_is_unknown(tmp_path: Path) -> None:
    assert vm_tier.git_commit(tmp_path) == "unknown"
