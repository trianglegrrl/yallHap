"""
Tests for scripts/render_validation.py: published tables come from the results JSON.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "render_validation.py"


def _load():
    spec = importlib.util.spec_from_file_location("render_validation", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _result(exact: float, ancestor: float) -> dict:
    rates = {
        "exact": exact,
        "ancestor": ancestor,
        "descendant": 0.0,
        "incompatible": 1.0 - exact - ancestor,
        "no_call": 0.0,
        "on_lineage": exact + ancestor,
    }
    return {
        "n": 10,
        "rates": rates,
        "ci95": {k: [max(0.0, v - 0.1), min(1.0, v + 0.1)] for k, v in rates.items()},
        "median_ancestor_depth_deficit": -4,
    }


ATTAINABLE = {
    "results": "aadr",
    "metric": "relation of the call to the deepest node on the label's path with a called site",
    "label_equals_attainable": 6,
    "label_deeper_than_attainable": 4,
    "median_levels_label_below_attainable": 0,
    "results_by_config": {
        "heuristic": _result(0.3, 0.6),
        "bayes_uniform": _result(0.7, 0.2),
    },
}


class TestRenderAttainable:
    """The attainable-node summary renders as its own table."""

    def test_one_row_per_config_with_names_and_rates(self) -> None:
        text = _load().render_attainable(ATTAINABLE)
        assert "| Heuristic | 30.0% (20.0–40.0) | 60.0% |" in text
        assert "| Bayesian, uniform prior | 70.0% (60.0–80.0) | 20.0% |" in text

    def test_states_how_often_the_label_is_out_of_reach(self) -> None:
        text = _load().render_attainable(ATTAINABLE)
        assert "4 of 10" in text
        # levels short are shown as positive counts, not the stored negative depth deficit
        assert "| 4 |" in text
        assert "-4" not in text

    def test_short_by_is_a_dash_where_there_is_no_ancestor_call(self) -> None:
        none = {**_result(0.9, 0.0), "median_ancestor_depth_deficit": None}
        text = _load().render_attainable(
            {**ATTAINABLE, "results_by_config": {"bayes_uniform": none}}
        )
        assert "None" not in text
        assert "| – |" in text

    def test_flags_a_summary_scored_before_the_sister_branch_fix(self) -> None:
        text = _load().render_attainable(ATTAINABLE)
        assert "predate" in text

    def test_no_flag_once_rescored(self) -> None:
        rescored = {
            **ATTAINABLE,
            "metric": ATTAINABLE["metric"] + "; a call off the label's lineage is incompatible",
        }
        assert "predate" not in _load().render_attainable(rescored)
