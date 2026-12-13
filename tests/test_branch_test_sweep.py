"""scripts/branch_test_sweep.py writes the B6c sweep's results file itself."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).parent.parent
_SPEC = importlib.util.spec_from_file_location(
    "branch_test_sweep", REPO / "scripts" / "branch_test_sweep.py"
)
assert _SPEC is not None and _SPEC.loader is not None
sweep = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sweep)

CELLS = {"udg": {"heuristic": {"exact": 1}}}


def test_add_run_keeps_the_other_runs(tmp_path: Path) -> None:
    out = tmp_path / "s.json"
    sweep.add_run(out, "aaa", "first", CELLS, "2026-12-13")
    sweep.add_run(out, "bbb", "second", {"udg": {"heuristic": {"exact": 2}}}, "2026-12-14")
    document = json.loads(out.read_text())
    assert document["runs"]["aaa"] == {"note": "first", "date": "2026-12-13", "cells": CELLS}
    assert document["runs"]["bbb"]["note"] == "second"
    assert {k: v for k, v in document.items() if k != "runs"} == sweep.DESCRIPTION


def test_the_description_says_where_the_runs_ran() -> None:
    assert sweep.DESCRIPTION["run_on"] == "popmix-fast, run from a git archive of each commit"


def test_the_committed_file_is_what_the_script_writes(tmp_path: Path) -> None:
    committed = json.loads((REPO / "results/simulation/b6c_branch_sweep.json").read_text())
    out = tmp_path / "s.json"
    for commit, run in committed["runs"].items():
        sweep.add_run(out, commit, run["note"], run["cells"], run["date"])
    assert json.loads(out.read_text()) == committed
