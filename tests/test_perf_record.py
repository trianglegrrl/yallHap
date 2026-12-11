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


def test_metric_in_one_record_only_is_missing_not_a_failure(perf):
    rows = perf.compare(_record(a=(1.0, 1.0)), _record(b=(1.0, 1.0)))
    assert set(_status(rows).values()) == {"missing"}


def test_table_names_each_metric_and_status(perf):
    table = perf.format_table(perf.compare(_record(a=(10.0, 1.0)), _record(a=(20.0, 1.0))))
    assert "a.seconds" in table and "regression" in table and "2.00" in table


def test_run_exits_1_on_regression(tmp_path):
    """The command line fails on a regression and passes without one; no measuring is done."""
    base = tmp_path / "base.json"
    base.write_text(json.dumps(_record(a=(10.0, 1000.0))))
    code = f"""
import importlib.util, json, sys
spec = importlib.util.spec_from_file_location("perf_record", {str(SCRIPT)!r})
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.run_child = lambda args, timeout: (
    ({{"x": 1}}, 0.0, "") if args[0] == "_prepare"
    else ({{"seconds": SECONDS}}, 1000.0, "")
)
SECONDS = float(sys.argv[1])
m.machine_info = lambda: {{}}
sys.argv = ["perf_record.py", "--data", {str(tmp_path)!r}, "--out", {str(tmp_path / "o.json")!r},
            "--baseline", {str(base)!r}, "--only", "a"] + sys.argv[2:]
m.main()
"""
    ok = subprocess.run([sys.executable, "-c", code, "11"], capture_output=True, text=True)
    assert ok.returncode == 0, ok.stderr
    bad = subprocess.run([sys.executable, "-c", code, "13"], capture_output=True, text=True)
    assert bad.returncode == 1
    assert "a.seconds" in bad.stdout + bad.stderr
