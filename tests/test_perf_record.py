"""Tests for scripts/perf_record.py: the baseline comparison, on synthetic records (K11)."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "perf_record.py"


@pytest.fixture(scope="module")
def perf():
    spec = importlib.util.spec_from_file_location("perf_record", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _record(**metrics: tuple[float, float]) -> dict:
    return {"metrics": {k: {"seconds": s, "rss_mb": r} for k, (s, r) in metrics.items()}}


def _status(rows: list[dict]) -> dict[str, str]:
    return {r["metric"]: r["status"] for r in rows}


def test_within_threshold_is_ok(perf):
    rows = perf.compare(_record(a=(10.0, 1000.0)), _record(a=(12.5, 1250.0)))
    assert _status(rows) == {"a.rss_mb": "ok", "a.seconds": "ok"}


def test_over_threshold_is_regression_for_time_and_rss_separately(perf):
    rows = perf.compare(_record(a=(10.0, 1000.0)), _record(a=(12.6, 1000.0)))
    assert _status(rows) == {"a.rss_mb": "ok", "a.seconds": "regression"}
    rows = perf.compare(_record(a=(10.0, 1000.0)), _record(a=(10.0, 1260.0)))
    assert _status(rows) == {"a.rss_mb": "regression", "a.seconds": "ok"}


def test_threshold_is_a_parameter(perf):
    rows = perf.compare(_record(a=(10.0, 1.0)), _record(a=(11.5, 1.0)), threshold=0.1)
    assert _status(rows)["a.seconds"] == "regression"


def test_faster_is_not_a_regression(perf):
    rows = perf.compare(_record(a=(10.0, 1000.0)), _record(a=(1.0, 10.0)))
    assert set(_status(rows).values()) == {"ok"}


def test_tiny_seconds_are_skipped_but_tiny_rss_is_not(perf):
    rows = perf.compare(_record(a=(0.01, 10.0)), _record(a=(0.05, 20.0)))
    assert _status(rows) == {"a.rss_mb": "regression", "a.seconds": "tiny"}


def test_seconds_that_grew_past_the_floor_are_compared(perf):
    rows = perf.compare(_record(a=(0.05, 1.0)), _record(a=(0.5, 1.0)))
    assert _status(rows)["a.seconds"] == "regression"


def test_a_baseline_metric_the_run_lacks_is_missing_and_a_new_one_is_new(perf):
    rows = perf.compare(_record(a=(1.0, 1.0)), _record(b=(1.0, 1.0)))
    assert _status(rows) == {
        "a.rss_mb": "missing",
        "a.seconds": "missing",
        "b.rss_mb": "new",
        "b.seconds": "new",
    }


INPUTS = {"tree_sites": 100, "batch_samples": 10, "region": [1, 2]}
MACHINE = {"machine_type": "c3-highcpu-44"}


def _full(skipped: dict | None = None, inputs: dict | None = None, **metrics) -> dict:
    return {
        **_record(**metrics),
        "inputs": INPUTS if inputs is None else inputs,
        "machine": MACHINE,
        "skipped": skipped or {},
    }


def test_gate_passes_a_clean_run(perf):
    base, cur = _full(a=(1.0, 1.0)), _full(a=(1.0, 1.0))
    assert perf.gate_failures(cur, perf.compare(base, cur)) == []


def test_gate_fails_a_metric_the_run_skipped(perf):
    base = _full(a=(1.0, 1.0), b=(1.0, 1.0))
    cur = _full(skipped={"b": "killed by signal 9 (out of memory?)"}, a=(1.0, 1.0))
    failures = perf.gate_failures(cur, perf.compare(base, cur))
    assert any("b" in f and "out of memory" in f for f in failures)


def test_gate_fails_a_baseline_metric_missing_from_the_run(perf):
    base = _full(a=(1.0, 1.0), b=(1.0, 1.0))
    cur = _full(a=(1.0, 1.0))
    failures = perf.gate_failures(cur, perf.compare(base, cur))
    assert any("b.seconds" in f for f in failures)


def test_gate_does_not_fail_a_metric_missing_only_from_the_baseline(perf):
    base, cur = _full(a=(1.0, 1.0)), _full(a=(1.0, 1.0), b=(1.0, 1.0))
    assert perf.gate_failures(cur, perf.compare(base, cur)) == []


def test_gate_fails_a_regression(perf):
    base, cur = _full(a=(10.0, 1.0)), _full(a=(20.0, 1.0))
    failures = perf.gate_failures(cur, perf.compare(base, cur))
    assert any("a.seconds" in f for f in failures)


@pytest.mark.parametrize(
    "change",
    [
        {"inputs": {**INPUTS, "tree_sites": 101}},
        {"inputs": {**INPUTS, "batch_samples": 1000}},
        {"inputs": {**INPUTS, "region": [1, 3]}},
        {"machine": {"machine_type": "e2-standard-4"}},
    ],
)
def test_different_inputs_or_machine_are_a_mismatch(perf, change):
    base = _full(a=(1.0, 1.0))
    cur = {**_full(a=(1.0, 1.0)), **change}
    assert perf.mismatches(base, cur)


def test_same_inputs_and_machine_are_no_mismatch(perf):
    assert perf.mismatches(_full(a=(1.0, 1.0)), _full(a=(2.0, 2.0))) == []


def test_table_names_each_metric_and_status(perf):
    table = perf.format_table(perf.compare(_record(a=(10.0, 1.0)), _record(a=(20.0, 1.0))))
    assert "a.seconds" in table and "regression" in table and "2.00" in table


def _cli(tmp_path: Path, baseline: dict, children: str, *args: str):
    """
    Run the command line with run_child replaced by `children`, an expression of `args`
    (the child's argv) that returns (json, rss, error). No measuring is done.
    """
    base = tmp_path / "base.json"
    base.write_text(json.dumps(baseline))
    code = f"""
import importlib.util, json, sys
spec = importlib.util.spec_from_file_location("perf_record", {str(SCRIPT)!r})
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
PREP = {{"tree_sites": 100, "region": [1, 2]}}
m.run_child = lambda args, timeout: (
    (PREP, 0.0, "") if args[0] == "_prepare" else ({children})
)
m.machine_info = lambda: {{"machine_type": "c3-highcpu-44"}}
m.metric_names = lambda: ["a", "b"]
sys.argv = ["perf_record.py", "--data", {str(tmp_path)!r}, "--out", {str(tmp_path / "o.json")!r},
            "--batch-samples", "10", "--baseline", {str(base)!r}] + sys.argv[1:]
m.main()
"""
    return subprocess.run([sys.executable, "-c", code, *args], capture_output=True, text=True)


def test_run_exits_1_on_regression(tmp_path):
    """The command line fails on a regression and passes without one."""
    base = _full(a=(10.0, 1000.0))
    ok = _cli(tmp_path, base, '{"seconds": 11.0}, 1000.0, ""', "--only", "a")
    assert ok.returncode == 0, ok.stderr
    bad = _cli(tmp_path, base, '{"seconds": 13.0}, 1000.0, ""', "--only", "a")
    assert bad.returncode == 1
    assert "a.seconds" in bad.stdout + bad.stderr


def test_run_exits_1_when_a_child_crashes(tmp_path):
    base = _full(a=(10.0, 1000.0), b=(10.0, 1000.0))
    children = (
        '(None, 0.0, "killed by signal 9 (out of memory?)") if args[1] == "b"'
        ' else ({"seconds": 10.0}, 1000.0, "")'
    )
    done = _cli(tmp_path, base, children)
    assert done.returncode == 1
    assert "b" in done.stderr and "out of memory" in done.stderr


def test_run_exits_1_when_every_child_crashes(tmp_path):
    base = _full(a=(10.0, 1000.0), b=(10.0, 1000.0))
    done = _cli(tmp_path, base, 'None, 0.0, "FileNotFoundError: ybrowse_snps_grch37.csv"')
    assert done.returncode == 1


def test_run_exits_1_when_a_baseline_metric_is_not_run(tmp_path):
    base = _full(a=(10.0, 1000.0), b=(10.0, 1000.0))
    done = _cli(tmp_path, base, '{"seconds": 10.0}, 1000.0, ""', "--only", "a")
    assert done.returncode == 1
    assert "b.seconds" in done.stdout + done.stderr


def test_unknown_only_name_is_refused_before_anything_runs(tmp_path):
    done = _cli(tmp_path, _full(a=(10.0, 1000.0)), 'None, 0.0, "ran"', "--only", "no_such_metric")
    assert done.returncode == 2
    assert "no_such_metric" in done.stderr
    assert not (tmp_path / "o.json").exists()


def test_run_refuses_a_baseline_from_other_inputs(tmp_path):
    base = _full(inputs={**INPUTS, "batch_samples": 1000}, a=(10.0, 1000.0))
    done = _cli(tmp_path, base, '{"seconds": 10.0}, 1000.0, ""', "--only", "a")
    assert done.returncode == 1
    assert "batch_samples" in done.stderr


def test_allow_mismatch_compares_with_a_warning(tmp_path):
    base = _full(inputs={**INPUTS, "batch_samples": 1000}, a=(10.0, 1000.0))
    done = _cli(tmp_path, base, '{"seconds": 10.0}, 1000.0, ""', "--only", "a", "--allow-mismatch")
    assert done.returncode == 0, done.stderr
    assert "batch_samples" in done.stderr and "warning" in done.stderr.lower()


def _machine(**fields) -> dict:
    return {**_full(a=(1.0, 1.0)), "machine": fields}


def test_without_a_machine_type_cores_system_and_arch_must_match(perf):
    base = _machine(machine_type=None, cpu_count=8, system="Linux", arch="x86_64")
    same = _machine(machine_type=None, cpu_count=8, system="Linux", arch="x86_64")
    assert perf.mismatches(base, same) == []
    for change in ({"cpu_count": 4}, {"system": "Darwin"}, {"arch": "arm64"}):
        fields = {"machine_type": None, "cpu_count": 8, "system": "Linux", "arch": "x86_64"}
        assert perf.mismatches(base, _machine(**{**fields, **change})), change


def test_a_kernel_update_is_not_a_mismatch(perf):
    """platform.platform() names the kernel and libc; only the OS and CPU type must match."""
    fields = {"machine_type": None, "cpu_count": 8, "system": "Linux", "arch": "x86_64"}
    base = _machine(**fields, platform="Linux-6.8.0-1015-gcp-x86_64-with-glibc2.39")
    cur = _machine(**fields, platform="Linux-7.0.0-1018-gcp-x86_64-with-glibc2.39")
    assert perf.mismatches(base, cur) == []


def test_with_a_machine_type_cores_system_and_arch_are_not_compared(perf):
    base = _machine(machine_type="c3-highcpu-44", cpu_count=44, system="Linux", arch="x86_64")
    cur = _machine(machine_type="c3-highcpu-44", cpu_count=44, system="Linux", arch="aarch64")
    assert perf.mismatches(base, cur) == []


def test_machine_info_records_system_and_arch(perf, monkeypatch):
    import platform

    def offline(*_args, **_kwargs):
        raise OSError("no metadata server")

    monkeypatch.setattr(perf.urllib.request, "urlopen", offline)
    info = perf.machine_info()
    assert info["machine_type"] is None
    assert info["system"] == platform.system() and info["arch"] == platform.machine()
