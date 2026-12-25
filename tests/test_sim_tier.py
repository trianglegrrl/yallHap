"""
scripts/sim_tier.py: the full-tree simulation tier's gates, calibration maths and CLI (K6b).

The gate and calibration logic is checked on synthetic counts; one small
end-to-end run on the minitree fixture checks the wiring (summary, calls TSV,
golden diff, exit code).
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from conftest import read_git_object
from minitree import MINITREE_DIR

SCRIPTS = Path(__file__).parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
_SPEC = importlib.util.spec_from_file_location("sim_tier", SCRIPTS / "sim_tier.py")
assert _SPEC is not None and _SPEC.loader is not None
sim_tier = importlib.util.module_from_spec(_SPEC)
sys.modules["sim_tier"] = sim_tier  # the worker pool pickles functions by module name
_SPEC.loader.exec_module(sim_tier)

ZERO = dict.fromkeys(("exact", "ancestor", "descendant", "incompatible", "no_call"), 0)


def _counts(**kwargs: int) -> dict[str, int]:
    return {**ZERO, **kwargs}


def _cells(**overrides: dict[str, int]) -> dict[str, dict[str, int]]:
    """Cells that pass every gate, with some replaced."""
    good = {
        "b|modern_full|Bayesian": _counts(exact=100),
        "b|modern_full|Bayesian, ancient": _counts(exact=100),
        "b|modern_full|Heuristic": _counts(exact=90, ancestor=10),
        "b|modern_full|Heuristic, ancient": _counts(exact=95, ancestor=5),
        "b|udg|Heuristic, ancient": _counts(exact=50, incompatible=1, ancestor=49),
        "b|udg|Bayesian, ancient": _counts(exact=50, ancestor=50),
    }
    good.update(
        {k.replace("__", "|").replace("_ancient", ", ancient"): v for k, v in overrides.items()}
    )
    return good


def _failed(cells: dict[str, dict[str, int]]) -> set[str]:
    return {g["name"] for g in sim_tier.evaluate_gates(cells) if g["passed"] is False}


def test_good_cells_pass_every_gate() -> None:
    gates = sim_tier.evaluate_gates(_cells())
    assert len(gates) == 5
    assert all(g["passed"] for g in gates)


def test_bayesian_exact_gate_sits_at_99_percent() -> None:
    at = _cells(**{"b__modern_full__Bayesian": _counts(exact=99, ancestor=1)})
    below = _cells(**{"b__modern_full__Bayesian": _counts(exact=98, ancestor=2)})
    assert _failed(at) == set()
    assert _failed(below) == {"bayesian_exact_at_full_coverage"}


def test_off_lineage_gate_sits_at_2_percent() -> None:
    at = _cells(**{"b__udg__Heuristic_ancient": _counts(exact=98, incompatible=2)})
    above = _cells(**{"b__udg__Heuristic_ancient": _counts(exact=97, incompatible=3)})
    assert _failed(at) == set()
    assert _failed(above) == {"off_lineage:udg:Heuristic, ancient"}


def test_off_lineage_counts_incompatible_only() -> None:
    cells = _cells(**{"b__udg__Heuristic_ancient": _counts(ancestor=50, descendant=50)})
    assert _failed(cells) == set()


def test_ancient_below_plain_at_full_coverage_fails() -> None:
    cells = _cells(**{"b__modern_full__Heuristic_ancient": _counts(exact=80, ancestor=20)})
    assert _failed(cells) == {"ancient_not_below:Heuristic"}


@pytest.mark.parametrize(("engine", "allowed"), [("Heuristic", 2), ("Bayesian", 8)])
def test_ancient_may_trail_plain_by_so_many_exact_calls_in_100(engine: str, allowed: int) -> None:
    name = f"ancient_not_below:{engine}"

    def cells(short: int) -> dict:
        exact = {f"b__modern_full__{engine}": _counts(exact=100)}
        ancient = {f"b__modern_full__{engine}_ancient": _counts(exact=100 - short, ancestor=short)}
        return _cells(**exact, **ancient)

    assert _failed(cells(allowed)) == set()
    assert _failed(cells(allowed + 1)) == {name}
    gate = next(g for g in sim_tier.evaluate_gates(cells(allowed)) if g["name"] == name)
    assert gate["measured"] == pytest.approx(-allowed / 100)
    assert gate["threshold"] == -sim_tier.ANCIENT_EXACT_SHORTFALL[engine] == -allowed / 100


def test_ancient_equal_to_plain_passes() -> None:
    cells = _cells(**{"b__modern_full__Heuristic_ancient": _counts(exact=90, ancestor=10)})
    assert _failed(cells) == set()


def test_gates_are_per_build_and_skip_cells_not_run() -> None:
    cells = {**_cells(), "other|modern_full|Bayesian": _counts(exact=50, incompatible=50)}
    gates = sim_tier.evaluate_gates(cells)
    assert {g["build"] for g in gates if g["passed"] is False} == {"other"}


def test_tally_counts_relations_per_cell() -> None:
    rows = [
        ("b", "s", "0", "A", "c", "A", "exact"),
        ("b", "s", "1", "A", "c", "B", "incompatible"),
        ("b", "s", "2", "A", "c", "A", "exact"),
    ]
    assert sim_tier.tally(rows) == {"b|s|c": _counts(exact=2, incompatible=1)}


def test_golden_diff_reports_changed_and_missing_calls() -> None:
    rows = [("b", "s", "0", "A", "c", "A", "exact"), ("b", "s", "1", "A", "c", "B", "ancestor")]
    same = [rows[0]]
    changed = [("b", "s", "0", "A", "c", "Z", "exact")]
    missing = [("b", "s", "9", "A", "c", "A", "exact")]
    assert sim_tier.diff_golden(rows, same) == []
    assert len(sim_tier.diff_golden(rows, changed)) == 1
    assert sim_tier.diff_golden(rows, missing)[0].startswith("missing")


def test_golden_subset_keeps_the_first_men_of_every_cell() -> None:
    rows = [("b", "s", str(i), "A", "c", "A", "exact") for i in range(60)]
    assert len(sim_tier.golden_subset(rows, 50)) == 50
    assert sim_tier.golden_subset(rows, 50)[-1][2] == "49"


def test_perfectly_calibrated_bins_have_zero_ece() -> None:
    pairs = [(0.75, True)] * 3 + [(0.75, False)]
    assert sim_tier.expected_calibration_error(sim_tier.reliability_bins(pairs)) == pytest.approx(0)


def test_overconfident_calls_have_ece_equal_to_the_gap() -> None:
    pairs = [(0.95, True)] * 5 + [(0.95, False)] * 5
    assert sim_tier.expected_calibration_error(sim_tier.reliability_bins(pairs)) == pytest.approx(
        0.45
    )


def test_over_and_underconfidence_do_not_cancel() -> None:
    pairs = [(0.95, False)] * 2 + [(0.05, True)] * 2
    assert sim_tier.expected_calibration_error(sim_tier.reliability_bins(pairs)) == pytest.approx(
        0.95
    )


def test_bins_put_confidence_one_in_the_last_bin_and_weight_by_count() -> None:
    bins = sim_tier.reliability_bins([(1.0, True), (0.05, False), (0.05, False)])
    assert [b["n"] for b in bins] == [2, 0, 0, 0, 0, 0, 0, 0, 0, 1]
    assert bins[-1]["accuracy"] == 1.0
    # ECE: (2 * |0.05 - 0| + 1 * |1 - 1|) / 3
    assert sim_tier.expected_calibration_error(bins) == pytest.approx(0.1 / 3)


def test_ece_of_no_calls_is_zero() -> None:
    assert sim_tier.expected_calibration_error(sim_tier.reliability_bins([])) == 0.0


def test_incompatible_at_threshold_includes_the_boundary() -> None:
    triples = [(0.99, "incompatible"), (0.99, "exact"), (0.98, "incompatible"), (1.0, "exact")]
    got = sim_tier.incompatible_at(triples, 0.99)
    assert (got["n"], got["incompatible"]) == (3, 1)
    assert got["rate"] == pytest.approx(1 / 3)


def test_grid_cell_ignores_no_calls_in_calibration() -> None:
    cell = sim_tier.grid_cell_summary([(0.0, "no_call"), (1.0, "exact"), (1.0, "ancestor")])
    assert cell["no_call"] == 1
    assert cell["ece_exact"] == pytest.approx(0.5)
    assert cell["ece_on_lineage"] == pytest.approx(0)


def _grid_cell(rate_n: int, wrong: int, ece: float) -> dict:
    return {
        "incompatible_at": {
            "0.99": {"n": rate_n, "incompatible": wrong, "rate": wrong / rate_n if rate_n else 0.0}
        },
        "ece_on_lineage": ece,
    }


def test_grid_gate_fails_on_incompatible_above_1_percent_at_99() -> None:
    cells = {"b|k|Bayesian": _grid_cell(100, 2, 0.0), "b|k|Heuristic": _grid_cell(100, 50, 0.0)}
    gates = sim_tier.evaluate_grid_gates(cells, None)
    per_cell = [g for g in gates if g["name"] == "incompatible_at_0.99"]
    assert [(g["cell"], g["passed"]) for g in per_cell] == [("b|k|Bayesian", False)]


def _gate(gates: list[dict], name: str) -> list[tuple[str, bool]]:
    return [(g["cell"], g["passed"]) for g in gates if g["name"] == name]


def test_one_confident_call_off_lineage_in_19_passes_its_cell() -> None:
    """A cell of 19 confident calls can't reach 1% with one call, so one call is not a failure."""
    cells = {"b|f0.1_gq99|Bayesian": _grid_cell(19, 1, 0.0)}
    gates = sim_tier.evaluate_grid_gates(cells, None)
    assert _gate(gates, "incompatible_at_0.99") == [("b|f0.1_gq99|Bayesian", True)]


def test_two_confident_calls_off_lineage_fail_a_small_cell() -> None:
    cells = {"b|f0.1_gq99|Bayesian": _grid_cell(19, 2, 0.0)}
    gates = sim_tier.evaluate_grid_gates(cells, None)
    assert _gate(gates, "incompatible_at_0.99") == [("b|f0.1_gq99|Bayesian", False)]
    assert sim_tier.MIN_INCOMPATIBLE_AT_99_IN_A_CELL == 2


def test_two_calls_within_1_percent_pass_a_large_cell() -> None:
    cells = {"b|f1_gq99|Bayesian": _grid_cell(200, 2, 0.0)}
    assert _gate(sim_tier.evaluate_grid_gates(cells, None), "incompatible_at_0.99") == [
        ("b|f1_gq99|Bayesian", True)
    ]


CONFIGURATIONS = [(gq, c) for gq in ("99", "None") for c in ("Bayesian", "Bayesian, ancient")]


def _complete(cells: dict) -> dict:
    """cells plus a clean cell of each pooled configuration, so none is missing."""
    clean = {f"b|clean_gq{gq}|{c}": _grid_cell(40, 0, 0.0) for gq, c in CONFIGURATIONS}
    return {**clean, **cells}


def _pooled(gates: list[dict]) -> dict[str, bool]:
    return dict(_gate(gates, "pooled_incompatible_at_0.99"))


def _pooled_cells(wrong_per_cell: int, n_per_cell: int = 40, cells: int = 20) -> dict:
    """Cells of one configuration, each under the per-cell floor."""
    return {
        f"b|f{i}_gq99|Bayesian": _grid_cell(n_per_cell, wrong_per_cell, 0.0) for i in range(cells)
    }


def test_a_pooled_rate_above_1_percent_fails_the_configuration() -> None:
    """20 cells of 40 confident calls with one wrong each: every cell passes, 2.5% pooled fails."""
    gates = sim_tier.evaluate_grid_gates(_complete(_pooled_cells(1)), None)
    assert all(ok for _, ok in _gate(gates, "incompatible_at_0.99"))
    assert _pooled(gates) == {
        "b|pooled_gq99|Bayesian": False,
        "b|pooled_gq99|Bayesian, ancient": True,
        "b|pooled_gqNone|Bayesian": True,
        "b|pooled_gqNone|Bayesian, ancient": True,
    }


def test_a_pooled_rate_within_1_percent_passes() -> None:
    cells = {**_pooled_cells(0), "b|f99_gq99|Bayesian": _grid_cell(19, 1, 0.0)}
    gates = sim_tier.evaluate_grid_gates(_complete(cells), None)
    assert all(g["passed"] for g in gates)


def test_pooled_gate_is_one_sided_binomial_at_the_named_p() -> None:
    """The pooled count fails when P(X >= k) under 1% is below POOLED_P_VALUE."""
    n, k = 800, 14
    tail = sim_tier.binomial_tail(k, n, sim_tier.MAX_INCOMPATIBLE_AT_99)
    cells = _complete({"b|f1_gq99|Bayesian": _grid_cell(n - 40, k, 0.0)})
    pooled = [
        g
        for g in sim_tier.evaluate_grid_gates(cells, None)
        if g["cell"] == "b|pooled_gq99|Bayesian"
    ]
    assert (pooled[0]["incompatible"], pooled[0]["n"]) == (k, n)
    assert pooled[0]["p_value"] == pytest.approx(tail)
    assert pooled[0]["passed"] is (tail >= sim_tier.POOLED_P_VALUE)
    assert sim_tier.POOLED_P_VALUE == 0.05


def test_pooled_gate_keeps_configurations_apart() -> None:
    cells = {
        **{f"b|f{i}_gq99|Bayesian": _grid_cell(40, 1, 0.0) for i in range(20)},
        **{f"b|f{i}_gqNone|Bayesian, ancient": _grid_cell(40, 0, 0.0) for i in range(20)},
    }
    pooled = _pooled(sim_tier.evaluate_grid_gates(_complete(cells), None))
    assert pooled["b|pooled_gq99|Bayesian"] is False
    assert pooled["b|pooled_gqNone|Bayesian, ancient"] is True


@pytest.mark.parametrize("gq, config", CONFIGURATIONS)
def test_a_missing_configuration_fails_its_pooled_gate(gq, config) -> None:
    cells = {k: v for k, v in _complete({}).items() if k != f"b|clean_gq{gq}|{config}"}
    pooled = _pooled(sim_tier.evaluate_grid_gates(cells, None))
    assert pooled[f"b|pooled_gq{gq}|{config}"] is False
    assert sum(not ok for ok in pooled.values()) == 1


def test_a_configuration_with_no_confident_calls_fails_its_pooled_gate() -> None:
    cells = _complete({"b|clean_gq99|Bayesian": _grid_cell(0, 0, 0.0)})
    assert _pooled(sim_tier.evaluate_grid_gates(cells, None))["b|pooled_gq99|Bayesian"] is False


def test_each_cell_gate_records_its_count_and_the_floor() -> None:
    gates = sim_tier.evaluate_grid_gates(
        _complete({"b|f1_gq99|Bayesian": _grid_cell(19, 1, 0.0)}), None
    )
    record = next(g for g in gates if g["cell"] == "b|f1_gq99|Bayesian")
    assert (record["incompatible"], record["min_incompatible"]) == (1, 2)


def test_grid_gate_fails_when_ece_rises_past_the_baseline() -> None:
    cells = _complete({"b|k_gq99|Bayesian": _grid_cell(100, 0, 0.10)})
    ok = sim_tier.evaluate_grid_gates(cells, {"b|k_gq99|Bayesian": {"ece_on_lineage": 0.095}})
    worse = sim_tier.evaluate_grid_gates(cells, {"b|k_gq99|Bayesian": {"ece_on_lineage": 0.05}})
    assert all(g["passed"] for g in ok)
    assert [g["name"] for g in worse if not g["passed"]] == ["ece_not_regressed"]


def test_help_lists_the_data_out_and_grid_options() -> None:
    result = CliRunner().invoke(sim_tier.main, ["--help"])
    assert result.exit_code == 0
    for option in ("--data", "--out", "--grid", "--golden"):
        assert option in result.output


def _data_dir(tmp_path: Path) -> Path:
    """A --data directory made of the minitree fixture, under the names the tier reads."""
    data = tmp_path / "data"
    data.mkdir()
    shutil.copy(MINITREE_DIR / "tree.json", data / "yfull_tree.json")
    shutil.copy(MINITREE_DIR / "snps_grch38.csv", data / "ybrowse_snps_grch38.csv")
    return data


def test_a_small_run_writes_summary_and_calls_and_matches_its_own_golden(tmp_path: Path) -> None:
    data, out, golden = _data_dir(tmp_path), tmp_path / "s.json", tmp_path / "golden.tsv"
    args = [
        "--data",
        str(data),
        "--out",
        str(out),
        "--builds",
        "grch38",
        "--men",
        "4",
        "--workers",
        "1",
        "--golden",
        str(golden),
    ]
    first = CliRunner().invoke(sim_tier.main, [*args, "--update-golden"])
    summary = json.loads(out.read_text())
    assert summary["cells"] and summary["golden"]["changed"] == 0
    assert summary["commit"] and "wall_seconds" in summary
    assert len(sim_tier.read_calls(out.with_suffix(".calls.tsv"))) == 4 * 4 * 4
    assert golden.exists()
    assert first.exit_code in (0, 1)  # gates may fail on a 4-man sample
    again = CliRunner().invoke(sim_tier.main, args)
    assert json.loads(out.read_text())["golden"]["changed"] == 0
    assert again.exit_code == first.exit_code


def test_a_changed_golden_call_fails_the_run(tmp_path: Path) -> None:
    data, out, golden = _data_dir(tmp_path), tmp_path / "s.json", tmp_path / "golden.tsv"
    args = [
        "--data",
        str(data),
        "--out",
        str(out),
        "--builds",
        "grch38",
        "--men",
        "3",
        "--workers",
        "1",
        "--golden",
        str(golden),
    ]
    CliRunner().invoke(sim_tier.main, [*args, "--update-golden"])
    lines = golden.read_text().splitlines()
    cols = lines[1].split("\t")
    cols[5] = "NOT_A_NODE"
    golden.write_text("\n".join([lines[0], "\t".join(cols), *lines[2:]]) + "\n")
    result = CliRunner().invoke(sim_tier.main, args)
    assert result.exit_code == 1
    assert json.loads(out.read_text())["golden"]["changed"] == 1


def test_reference_names_each_file_read_with_its_checksum_and_download(tmp_path: Path) -> None:
    data = _data_dir(tmp_path)
    snps = data / "ybrowse_snps_grch38.csv"
    manifest = {
        "ybrowse_snps_grch38.csv": {
            "sha256": sim_tier.file_sha256(snps),
            "downloaded": "2026-12-14T14:05:39+00:00",
            "url": "https://ybrowse.org/gbrowse2/gff/snps_hg38.csv",
        },
        # the tree's record is stale: the summary must not vouch for its date
        "yfull_tree.json": {"sha256": "0" * 64, "downloaded": "2026-10-28T16:13:37+00:00"},
    }
    (data / "MANIFEST.json").write_text(json.dumps(manifest))
    reference = sim_tier.reference_files(data, ["grch38"])
    assert set(reference) == {"yfull_tree.json", "ybrowse_snps_grch38.csv"}
    assert reference["ybrowse_snps_grch38.csv"] == {
        "sha256": sim_tier.file_sha256(snps),
        "size": snps.stat().st_size,
        "downloaded": "2026-12-14T14:05:39+00:00",
        "source": "https://ybrowse.org/gbrowse2/gff/snps_hg38.csv",
    }
    tree = reference["yfull_tree.json"]
    assert tree["sha256"] == sim_tier.file_sha256(data / "yfull_tree.json")
    assert tree["downloaded"] is None and tree["source"] is None


def test_reference_without_a_download_manifest_still_has_checksums(tmp_path: Path) -> None:
    reference = sim_tier.reference_files(_data_dir(tmp_path), ["grch38"])
    assert all(len(e["sha256"]) == 64 and e["downloaded"] is None for e in reference.values())


def test_a_run_records_its_reference_files(tmp_path: Path) -> None:
    data, out = _data_dir(tmp_path), tmp_path / "s.json"
    args = ["--data", str(data), "--out", str(out), "--builds", "grch38", "--men", "2"]
    CliRunner().invoke(sim_tier.main, [*args, "--workers", "1"])
    reference = json.loads(out.read_text())["reference"]
    assert set(reference) == {"yfull_tree.json", "ybrowse_snps_grch38.csv"}


@pytest.mark.vm
def test_a_small_run_on_the_real_tree_and_chain_of_grch38(tmp_path: Path) -> None:
    """20 men on the full YFull tree: every cell is filled and the summary is written."""
    from conftest import require_data

    data = require_data("yfull_tree.json").parent
    require_data("ybrowse_snps_grch38.csv")
    out = tmp_path / "s.json"
    CliRunner().invoke(
        sim_tier.main,
        [
            "--data",
            str(data),
            "--out",
            str(out),
            "--builds",
            "grch38",
            "--men",
            "20",
            "--workers",
            "2",
        ],
    )
    summary = json.loads(out.read_text())
    assert len(summary["cells"]) == 16
    assert all(sum(c.values()) == 20 for c in summary["cells"].values())


def _noise_of_man_zero(tmp_path: Path, seed: int) -> list[list[float]]:
    """The first draws of man 0's noise in a batch cell and a grid cell, at this --seed."""
    data = tmp_path / "data"
    sim_tier._STATE["grch38"] = sim_tier._load(
        data if data.exists() else _data_dir(tmp_path), "grch38"
    )
    target = sim_tier._STATE["grch38"]["candidates"][0]
    draws: list[list[float]] = []
    real = sim_tier.simulate

    def recording(sites, path, f, flip, damage, rng, *rest):  # type: ignore[no-untyped-def]
        twin = copy.deepcopy(rng)
        draws.append([twin.random() for _ in range(20)])
        return real(sites, path, f, flip, damage, rng, *rest)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(sim_tier, "simulate", recording)
        try:
            sim_tier._batch_chunk(("grch38", "udg", 0, [target], seed))
            grid_key = "f0.1_e0.01_d0_gqNone"
            sim_tier._grid_chunk(("grch38", grid_key, 0.1, 0.01, 0.0, None, 0, [target], seed))
        finally:
            del sim_tier._STATE["grch38"]
    return draws


def test_the_seed_sets_each_mans_noise_and_reproduces_it(tmp_path: Path) -> None:
    seven = _noise_of_man_zero(tmp_path, 7)
    again = _noise_of_man_zero(tmp_path, 7)
    eight = _noise_of_man_zero(tmp_path, 8)
    assert seven == again
    assert len(seven) == len(eight) == 2
    assert all(a != b for a, b in zip(seven, eight, strict=True))


@pytest.mark.parametrize(
    "failure",
    [OSError("git not found"), sim_tier.subprocess.CalledProcessError(128, ["git"])],
    ids=["no-git", "not-a-repository"],
)
def test_commit_comes_from_yallhap_commit_when_git_cannot_name_one(monkeypatch, failure) -> None:
    """A run from a git archive has no repository, so the commit is taken from the environment."""

    def no_git(*_args, **_kwargs):
        raise failure

    monkeypatch.setattr(sim_tier.subprocess, "run", no_git)
    monkeypatch.setenv("YALLHAP_COMMIT", "058d234 (git archive)")
    assert sim_tier._commit() == "058d234 (git archive)"
    monkeypatch.delenv("YALLHAP_COMMIT")
    assert sim_tier._commit() == "unknown"


def _git(*args: str, cwd: Path) -> str:
    return sim_tier.subprocess.run(
        ["git", *args], cwd=cwd, capture_output=True, text=True, check=True
    ).stdout.strip()


def _copy_of_sim_tier(root: Path):
    """sim_tier.py loaded from root/scripts, as in a git archive unpacked at root."""
    (root / "scripts").mkdir(parents=True)
    shutil.copy(SCRIPTS / "sim_tier.py", root / "scripts" / "sim_tier.py")
    spec = importlib.util.spec_from_file_location("sim_tier_copy", root / "scripts" / "sim_tier.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _outer_repository(path: Path) -> str:
    path.mkdir()
    _git("init", "-q", cwd=path)
    (path / "f").write_text("x")
    _git("add", "f", cwd=path)
    _git(
        "-c",
        "user.name=t",
        "-c",
        "user.email=t@example.invalid",
        "-c",
        "commit.gpgsign=false",
        "commit",
        "-qm",
        "x",
        cwd=path,
    )
    return _git("rev-parse", "HEAD", cwd=path)


@pytest.mark.skipif(shutil.which("git") is None, reason="needs git")
def test_an_archive_inside_another_checkout_does_not_record_its_head(tmp_path, monkeypatch) -> None:
    """git walks up from the script's directory into an outer repository, whatever cwd is, so
    its answer counts only when that repository's top level is the script's own checkout."""
    outer_head = _outer_repository(tmp_path / "outer")
    copy = _copy_of_sim_tier(tmp_path / "outer" / "archive")
    monkeypatch.setenv("YALLHAP_COMMIT", "058d234 (git archive)")
    assert copy._commit() == "058d234 (git archive)"
    monkeypatch.delenv("YALLHAP_COMMIT")
    assert copy._commit() == "unknown" != outer_head


@pytest.mark.skipif(shutil.which("git") is None, reason="needs git")
def test_git_wins_over_yallhap_commit_in_the_scripts_own_checkout(tmp_path, monkeypatch) -> None:
    checkout = tmp_path / "checkout"
    copy = _copy_of_sim_tier(checkout)
    _git("init", "-q", cwd=checkout)
    _git("add", "scripts", cwd=checkout)
    _git(
        "-c",
        "user.name=t",
        "-c",
        "user.email=t@example.invalid",
        "-c",
        "commit.gpgsign=false",
        "commit",
        "-qm",
        "x",
        cwd=checkout,
    )
    monkeypatch.setenv("YALLHAP_COMMIT", "from the environment")
    assert copy._commit() == _git("rev-parse", "HEAD", cwd=checkout)


def test_a_grid_run_with_no_cells_fails() -> None:
    gates = sim_tier.evaluate_grid_gates({}, None)
    assert gates
    assert not any(g["passed"] for g in gates)


def test_a_build_asked_for_but_missing_from_the_cells_fails() -> None:
    """The pooled gates are made for every build the run was given, not only those it produced."""
    pooled = _pooled(sim_tier.evaluate_grid_gates(_complete({}), None, builds=["b", "c"]))
    assert [cell for cell, ok in pooled.items() if not ok] == [
        f"c|pooled_gq{gq}|{c}" for gq, c in CONFIGURATIONS
    ]


def test_every_grid_gate_record_can_be_printed() -> None:
    """main prints each gate's measured value and threshold, so every record carries both."""
    for gates in (
        sim_tier.evaluate_grid_gates({}, None),
        sim_tier.evaluate_grid_gates(_complete({}), None, builds=["b", "c"]),
    ):
        for g in gates:
            assert {"name", "measured", "threshold", "passed"} <= g.keys(), g


GRID_RECORD = SCRIPTS.parent / "results" / "sim_tier_grid.json"


def _grid_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *extra: str):
    """A --grid run whose cells are the committed record's, without simulating anyone."""
    cells = json.loads(GRID_RECORD.read_text())["cells"]
    monkeypatch.setattr(sim_tier, "run_grid", lambda *_args, **_kwargs: copy.deepcopy(cells))
    out = tmp_path / "grid.json"
    args = ["--data", str(_data_dir(tmp_path)), "--out", str(out), "--grid", "--builds", "grch38"]
    result = CliRunner().invoke(sim_tier.main, [*args, *extra])
    return result, (json.loads(out.read_text()) if out.exists() else None)


def test_a_grid_run_gates_ece_against_the_committed_record_by_default(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    result, summary = _grid_run(tmp_path, monkeypatch)
    assert result.exit_code == 0, result.output
    ece = [g for g in summary["gates"] if g["name"] == "ece_not_regressed"]
    assert len(ece) == sum(1 for k in summary["cells"] if "|Bayesian" in k) == 216
    baseline = summary["grid_baseline"]
    assert baseline["file"] == "results/sim_tier_grid.json"
    assert baseline["sha256"] == sim_tier.file_sha256(GRID_RECORD)
    assert baseline["commit"] == json.loads(GRID_RECORD.read_text())["commit"]
    blob = subprocess.run(
        ["git", "hash-object", str(GRID_RECORD)], capture_output=True, text=True
    ).stdout.strip()
    if blob:
        assert baseline["git_blob"] == blob


def test_a_grid_run_without_a_baseline_must_say_so(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    result, summary = _grid_run(tmp_path, monkeypatch, "--no-grid-baseline")
    assert result.exit_code == 0, result.output
    assert summary["grid_baseline"] is None
    assert not [g for g in summary["gates"] if g["name"] == "ece_not_regressed"]


def test_a_baseline_and_the_opt_out_together_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    result, _ = _grid_run(
        tmp_path, monkeypatch, "--grid-baseline", str(GRID_RECORD), "--no-grid-baseline"
    )
    assert result.exit_code != 0 and "--no-grid-baseline" in result.output


def _same_gates(recorded: list[dict], made: list[dict]) -> None:
    # floats to 1e-12: the binomial tail's last digits differ across Python and SciPy versions
    assert len(recorded) == len(made)
    for r, m in zip(recorded, made, strict=True):
        assert set(r) == set(m)
        for key, value in m.items():
            if isinstance(value, float):
                assert r[key] == pytest.approx(value, rel=1e-12, abs=1e-15), key
            else:
                assert r[key] == value, key


def test_the_committed_grid_gates_are_the_scripts_against_its_baseline() -> None:
    """results/sim_tier_grid.json's gates are evaluate_grid_gates of its cells against the
    baseline it names, ECE gates included (Decision 26).

    This catches a gate edited alone. Cells and gates edited together stay consistent
    here; only a re-run catches that.
    """
    grid = json.loads(GRID_RECORD.read_text())
    named = grid["grid_baseline"]
    if named.get("self"):
        baseline = grid["cells"]
    else:
        text = read_git_object(named["git_blob"])
        assert hashlib.sha256(text).hexdigest() == named["sha256"]
        baseline = json.loads(text)["cells"]
    gates = sim_tier.evaluate_grid_gates(grid["cells"], baseline, builds=[grid["build"]])
    _same_gates(grid["gates"], gates)
    ece = [g for g in gates if g["name"] == "ece_not_regressed"]
    assert len(ece) == sum(1 for k in grid["cells"] if "|Bayesian" in k) == 216
    assert grid["passed"] is all(g["passed"] for g in gates)


def test_a_rebaselined_grid_keeps_every_gate_it_failed_against_the_previous() -> None:
    grid = json.loads(GRID_RECORD.read_text())
    rebaselined = grid.get("rebaselined")
    assert rebaselined is not None or not grid["grid_baseline"].get("self")
    if rebaselined is None:
        return
    assert {"reason", "previous_commit", "reference", "reproduced_on_previous_files"} <= set(
        rebaselined
    )
    failed = rebaselined["failed_against_previous"]
    for g in failed:
        assert g["name"] == "ece_not_regressed" and not g["passed"]
        assert g["cell"].endswith("|Bayesian")
        assert g["measured"] == grid["cells"][g["cell"]]["ece_on_lineage"]
        assert g["threshold"] == pytest.approx(g["previous_ece"] + sim_tier.ECE_TOLERANCE)
    total = len(grid["gates"])
    assert rebaselined["failed_count"] == f"{len(failed)} of {total}"


def test_a_rebaselined_grid_failed_exactly_those_gates_against_the_previous_record() -> None:
    """Recomputed from the previous record in the checkout's history: the gates the cells
    fail against it are exactly those recorded."""
    grid = json.loads(GRID_RECORD.read_text())
    rebaselined = grid.get("rebaselined")
    if rebaselined is None:
        return
    failed, total = rebaselined["failed_against_previous"], len(grid["gates"])
    text = read_git_object(rebaselined["previous_git_blob"])
    assert hashlib.sha256(text).hexdigest() == rebaselined["previous_sha256"]
    previous = json.loads(text)
    assert previous["commit"] == rebaselined["previous_commit"]
    again = sim_tier.evaluate_grid_gates(grid["cells"], previous["cells"], builds=[grid["build"]])
    assert len(again) == total
    expected = [
        {**g, "previous_ece": previous["cells"][g["cell"]]["ece_on_lineage"]}
        for g in again
        if not g["passed"]
    ]
    _same_gates(failed, expected)
