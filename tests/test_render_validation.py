"""
Tests for scripts/render_validation.py: published tables come from the results JSON.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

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


def _calls(posterior_relation: list[tuple[str, str]]) -> list[dict]:
    return [
        {"bayes_uniform.posterior": p, "bayes_uniform.relation": r, "heuristic.posterior": ""}
        for p, r in posterior_relation
    ]


class TestRenderReliability:
    """Agreement with the labels, by the reported posterior (G5)."""

    def test_counts_and_shares_per_bin(self) -> None:
        calls = _calls(
            [("0.9995", "exact")] * 3 + [("0.9995", "incompatible")] + [("0.30", "exact")]
        )
        text = _load().render_reliability(calls)
        assert (
            "| Bayesian, uniform prior | ≥ 0.999 | 4 | 75.0% (30.1–95.4) | 25.0% (4.6–69.9) |"
            in text
        )
        assert (
            "| Bayesian, uniform prior | < 0.5 | 1 | 100.0% (20.7–100.0) | 0.0% (0.0–79.3) |"
            in text
        )

    def test_a_bin_edge_belongs_to_the_higher_bin(self) -> None:
        text = _load().render_reliability(_calls([("0.999", "exact"), ("0.9", "exact")]))
        assert "| ≥ 0.999 | 1 |" in text
        assert "| 0.9–0.99 | 1 |" in text

    def test_skips_a_configuration_with_no_posterior_and_men_without_a_call(self) -> None:
        text = _load().render_reliability(_calls([("", "no_call"), ("0.95", "exact")]))
        assert "Heuristic" not in text
        assert "| 0.9–0.99 | 1 |" in text

    def test_says_agreement_not_accuracy(self) -> None:
        text = _load().render_reliability(_calls([("0.95", "exact")]))
        assert "agreement with the published labels" in text
        assert "not accuracy" in text


class TestFrozenReliability:
    """The posterior table's counts can be kept in a file beside calls.tsv."""

    CALLS = [("0.9995", "exact")] * 3 + [("0.9995", "incompatible")] + [("0.30", "ancestor")]

    def _write(self, folder: Path, rows: list[tuple[str, str]]) -> Path:
        path = folder / "calls.tsv"
        header = "sample\tbayes_uniform.posterior\tbayes_uniform.relation\theuristic.posterior"
        lines = [f"S{i}\t{p}\t{r}\t" for i, (p, r) in enumerate(rows)]
        path.write_text("\n".join([header, *lines]) + "\n")
        return path

    def test_counts_per_configuration_and_bin(self) -> None:
        counts = _load().reliability_counts(_calls(self.CALLS))
        assert counts == {
            "n_rows": 5,
            "configs": {
                "bayes_uniform": {
                    "< 0.5": {"men": 1, "exact": 0, "incompatible": 0},
                    "≥ 0.999": {"men": 4, "exact": 3, "incompatible": 1},
                }
            },
        }

    def test_the_table_from_counts_is_the_table_from_the_rows(self) -> None:
        script = _load()
        calls = _calls(self.CALLS)
        assert script.render_reliability_counts(
            script.reliability_counts(calls)
        ) == script.render_reliability(calls)

    def test_without_a_frozen_file_the_rows_are_counted(self, tmp_path: Path) -> None:
        script = _load()
        path = self._write(tmp_path, self.CALLS)
        assert script.load_reliability(path, 5) == script.reliability_counts(_calls(self.CALLS))

    def test_frozen_counts_stand_in_for_rows_the_summary_counts_but_the_file_lacks(
        self, tmp_path: Path
    ) -> None:
        script = _load()
        frozen = script.reliability_counts(_calls(self.CALLS))
        path = self._write(tmp_path, self.CALLS[:2])
        (tmp_path / script.FROZEN_RELIABILITY).write_text(json.dumps(frozen))
        assert script.load_reliability(path, 5) == frozen

    def test_a_file_with_every_man_is_counted_whatever_is_frozen(self, tmp_path: Path) -> None:
        """A re-run written beside old frozen counts shows its own posteriors."""
        script = _load()
        old = script.reliability_counts(_calls(self.CALLS))
        (tmp_path / script.FROZEN_RELIABILITY).write_text(json.dumps(old))
        rerun = [("0.95", "exact")] * 5
        path = self._write(tmp_path, rerun)

        counts = script.load_reliability(path, 5)

        assert counts == script.reliability_counts(_calls(rerun))
        assert "| 0.9–0.99 | 5 |" in script.render_reliability_counts(counts)

    def test_a_shorter_run_with_a_summary_as_short_is_counted(self, tmp_path: Path) -> None:
        script = _load()
        old = script.reliability_counts(_calls(self.CALLS))
        (tmp_path / script.FROZEN_RELIABILITY).write_text(json.dumps(old))
        path = self._write(tmp_path, self.CALLS[:3])
        assert script.load_reliability(path, 3)["n_rows"] == 3

    def test_rows_summary_and_frozen_counts_that_disagree_are_an_error(
        self, tmp_path: Path
    ) -> None:
        script = _load()
        frozen = script.reliability_counts(_calls(self.CALLS))
        (tmp_path / script.FROZEN_RELIABILITY).write_text(json.dumps(frozen))
        path = self._write(tmp_path, self.CALLS[:2])
        with pytest.raises(click.ClickException) as error:
            script.load_reliability(path, 4)
        for number in ("2 rows", "4 men", "5 rows"):
            assert number in error.value.message

    def test_short_rows_and_no_frozen_counts_are_an_error(self, tmp_path: Path) -> None:
        path = self._write(tmp_path, self.CALLS[:2])
        with pytest.raises(click.ClickException) as error:
            _load().load_reliability(path, 5)
        assert "2 rows" in error.value.message and "5 men" in error.value.message

    def test_freezing_records_the_rows_counted_and_the_run(self, tmp_path: Path) -> None:
        script = _load()
        path = self._write(tmp_path, self.CALLS)
        frozen = script.freeze_reliability(path, run_commit="abc123")
        assert frozen["n_rows"] == 5
        assert frozen["run_commit"] == "abc123"
        assert "calls_commit" not in frozen
        assert frozen["calls_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
        assert frozen["configs"] == script.reliability_counts(_calls(self.CALLS))["configs"]
        assert "S0" not in json.dumps(frozen)

    def test_the_command_freezes_with_the_summary_s_own_commit(self, tmp_path: Path) -> None:
        """Not HEAD: the checkout a re-run is frozen in need not hold the file counted."""
        script = _load()
        results = Path(__file__).parent.parent / "results" / "1kg_phase3"
        for name in ("summary.json", "calls.tsv"):
            shutil.copy(results / name, tmp_path / name)
        summary = json.loads((tmp_path / "summary.json").read_text())

        result = CliRunner().invoke(
            script.main,
            [
                str(tmp_path / "summary.json"),
                "--calls",
                str(tmp_path / "calls.tsv"),
                "--freeze-reliability",
            ],
        )

        assert result.exit_code == 0, result.output
        frozen = json.loads((tmp_path / script.FROZEN_RELIABILITY).read_text())
        assert frozen["run_commit"] == summary["commit"]
        assert frozen["n_rows"] == summary["n_samples"]

    def test_the_command_does_not_freeze_a_file_that_rows_were_taken_out_of(
        self, tmp_path: Path
    ) -> None:
        script = _load()
        results = Path(__file__).parent.parent / "results" / "1kg_phase3"
        shutil.copy(results / "summary.json", tmp_path / "summary.json")
        rows = (results / "calls.tsv").read_text().splitlines(keepends=True)
        (tmp_path / "calls.tsv").write_text("".join(rows[:-1]))

        result = CliRunner().invoke(
            script.main,
            [
                str(tmp_path / "summary.json"),
                "--calls",
                str(tmp_path / "calls.tsv"),
                "--freeze-reliability",
            ],
        )

        assert result.exit_code != 0
        assert "freeze from the full calls.tsv" in result.output
        assert not (tmp_path / script.FROZEN_RELIABILITY).exists()


def _comparison(**extra: float) -> dict:
    return {
        "first": "bayes_uniform",
        "second": "heuristic",
        "measure": "exact",
        "only_first": 30,
        "only_second": 10,
        "difference": 0.02,
        "p_holm": 0.001,
        **extra,
    }


def _summary(comparison: dict) -> dict:
    rates = dict.fromkeys(("exact", "ancestor", "descendant", "incompatible", "no_call"), 0.0)
    rates["on_lineage"] = 0.0
    cell = {"n": 1, "rates": rates, "ci95": {"exact": [0.0, 0.0], "on_lineage": [0.0, 0.0]}}
    return {
        "dataset": "d",
        "label_source": "l",
        "reference": {},
        "yallhap_version": "2.2.0",
        "git_sha": "abc",
        "created": "now",
        "runtime_seconds": 1,
        "n_samples": 1,
        "exclusions": {},
        "metric": "m",
        "results": {"heuristic": {"all": cell, "by_chrY_call_density": {"0%-1%": cell}}},
        "comparisons": [comparison],
    }


class TestRenderComparisons:
    """Each paired comparison shows its 95% interval, or a dash where the summary has none (C6b)."""

    def test_interval_in_points(self) -> None:
        text = _load().render(_summary(_comparison(difference_low=0.011, difference_high=0.029)))
        assert "| +2.0 pp | +1.1 to +2.9 pp | 0.001 |" in text

    def test_dash_when_the_summary_has_no_interval(self) -> None:
        text = _load().render(_summary(_comparison()))
        assert "| +2.0 pp | – | 0.001 |" in text

    def test_dash_when_the_interval_is_none(self) -> None:
        text = _load().render(_summary(_comparison(difference_low=None, difference_high=None)))
        assert "| +2.0 pp | – | 0.001 |" in text


class TestReferenceLines:
    """The header names the YBrowse file a run read and says it can't be fetched again (V4)."""

    SHA = "8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92"

    def _lines(self, reference: dict) -> str:
        return "\n".join(_load().reference_lines(reference))

    def test_a_file_with_its_download_date(self) -> None:
        text = self._lines(
            {
                "bundle": None,
                "tree_sha256": "98c6d8e0642533c0" + "0" * 48,
                "files": {
                    "yfull_tree.json": {"sha256": "98c6d8e0642533c0" + "0" * 48},
                    "ybrowse_snps_grch38.csv": {
                        "sha256": self.SHA,
                        "downloaded": "2026-12-14T14:05:39+00:00",
                    },
                },
            }
        )
        assert "- Reference bundle: none (tree sha256 `98c6d8e06425`)" in text
        assert (
            f"- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `{self.SHA}`, fetched 2026-12-14"
            in text
        )
        assert "can't be fetched again" in text
        assert "`yallhap download` fetches whatever YBrowse serves" in text

    def test_an_older_summary_without_dates(self) -> None:
        text = self._lines(
            {
                "bundle": "2026.10",
                "tree_sha256": "98c6d8e0642533c0" + "0" * 48,
                "snp_db_sha256": {
                    "ybrowse_snps_grch37.csv": self.SHA,
                    "ybrowse_snps_grch38.csv": None,
                },
            }
        )
        assert "- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)" in text
        assert f"`ybrowse_snps_grch37.csv`: sha256 `{self.SHA}`, download date not recorded" in text
        assert "ybrowse_snps_grch38.csv" not in text

    def test_names_the_runs_bundle_in_the_fetch_sentence(self) -> None:
        text = self._lines(
            {
                "bundle": "2027.01",
                "tree_sha256": "98c6d8e0642533c0" + "0" * 48,
                "snp_db_sha256": {"ybrowse_snps_grch37.csv": self.SHA},
            }
        )
        assert "`yallhap download --bundle 2027.01` fetches whatever YBrowse serves" in text
