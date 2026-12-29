"""
scripts/check_mutation.py fails the nightly mutation run on a regression (K4).

It reads mutmut's .meta files, so these tests write small ones and check each
way the comparison can fail, and that an unchanged run passes.
"""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "check_mutation.py"
spec = importlib.util.spec_from_file_location("check_mutation", SCRIPT)
assert spec is not None and spec.loader is not None
check_mutation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check_mutation)

KILLED, SURVIVED = 1, 0


def _module(codes: dict[str, int | None], tmp_path: Path, source: str = "x = 1\n") -> dict:
    """What read_module returns for a module whose mutants have these exit codes."""
    meta = tmp_path / "m.py.meta"
    meta.write_text(json.dumps({"exit_code_by_key": codes}))
    src = tmp_path / "m.py"
    src.write_text(source)
    return check_mutation.read_module(meta, src)


def test_counts_killed_survivors_per_function_and_unchecked(tmp_path: Path) -> None:
    got = _module(
        {
            "p.m.x_f__mutmut_1": KILLED,
            "p.m.x_f__mutmut_2": SURVIVED,
            "p.m.x_g__mutmut_1": 36,  # a timeout counts as killed
            "p.m.x_g__mutmut_2": 5,  # no test reaches it: survives
            "p.m.x_g__mutmut_3": None,
        },
        tmp_path,
    )
    assert (got["killed"], got["total"]) == (2, 5)
    assert got["survivors_by_function"] == {"p.m.x_f": 1, "p.m.x_g": 1}
    assert got["unchecked"] == ["p.m.x_g__mutmut_3"]


def test_unchanged_run_passes(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": KILLED, "p.m.x_f__mutmut_2": SURVIVED}, tmp_path)
    assert check_mutation.compare({"m.py": base}, {"m.py": base}) == []


def test_fewer_kills_fails(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": KILLED, "p.m.x_g__mutmut_1": KILLED}, tmp_path)
    worse = _module({"p.m.x_f__mutmut_1": KILLED, "p.m.x_g__mutmut_1": SURVIVED}, tmp_path)
    problems = check_mutation.compare({"m.py": base}, {"m.py": worse})
    assert any("kill rate fell" in p for p in problems)


def test_a_mutant_flipping_to_or_from_suspicious_is_not_a_regression(tmp_path: Path) -> None:
    # Two cli.py runs on the same code: killed -> 35, and 35 -> survived (K4 re-review)
    base = _module(
        {
            "p.m.x_f__mutmut_1": KILLED,
            "p.m.x_f__mutmut_2": KILLED,
            "p.m.x_g__mutmut_1": 35,
            "p.m.x_g__mutmut_2": KILLED,
        },
        tmp_path,
    )
    flipped = _module(
        {
            "p.m.x_f__mutmut_1": 35,
            "p.m.x_f__mutmut_2": KILLED,
            "p.m.x_g__mutmut_1": SURVIVED,
            "p.m.x_g__mutmut_2": KILLED,
        },
        tmp_path,
    )
    problems = check_mutation.compare({"m.py": check_mutation._entry(base)}, {"m.py": flipped})

    assert [p for p in problems if "cap" not in p] == []


def test_a_real_drop_still_fails_with_mutants_left_out(tmp_path: Path) -> None:
    base = _module({f"p.m.x_f__mutmut_{i}": KILLED for i in range(10)}, tmp_path)
    worse = _module(
        {**{f"p.m.x_f__mutmut_{i}": KILLED for i in range(8)}, "p.m.x_f__mutmut_8": 35}
        | {"p.m.x_f__mutmut_9": SURVIVED},
        tmp_path,
    )
    problems = check_mutation.compare({"m.py": check_mutation._entry(base)}, {"m.py": worse})

    assert any("new surviving mutant" in p for p in problems)


def test_new_survivor_in_a_function_fails_even_when_the_rate_holds(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": SURVIVED, "p.m.x_g__mutmut_1": KILLED}, tmp_path)
    moved = _module(
        {"p.m.x_f__mutmut_1": KILLED, "p.m.x_g__mutmut_1": SURVIVED}, tmp_path, "x = 2\n"
    )
    problems = check_mutation.compare({"m.py": base}, {"m.py": moved})
    assert problems == [
        "m.py: new surviving mutant in p.m.x_g (1 survive, baseline 0; file changed since the baseline)"
    ]


def test_mutant_numbers_shifting_is_not_a_new_survivor(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": KILLED, "p.m.x_f__mutmut_2": SURVIVED}, tmp_path)
    shifted = _module({"p.m.x_f__mutmut_1": SURVIVED, "p.m.x_f__mutmut_2": KILLED}, tmp_path)
    assert check_mutation.compare({"m.py": base}, {"m.py": shifted}) == []


def test_missing_module_and_unchecked_mutants_fail(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": KILLED}, tmp_path)
    partial = _module({"p.m.x_f__mutmut_1": KILLED, "p.m.x_f__mutmut_2": None}, tmp_path)
    problems = check_mutation.compare({"m.py": base, "n.py": base}, {"m.py": partial})
    assert problems == [
        "m.py: 1 mutants were not checked",
        "m.py: kill rate fell from 100.0% (1/1) to 50.0% (1/2)",
        "n.py: in the baseline but not in this run",
    ]


def test_provisional_module_is_only_checked_for_completeness(tmp_path: Path) -> None:
    provisional = {
        "killed": 0,
        "total": 1,
        "survivors_by_function": {},
        "source_sha256": "",
        "provisional": True,
    }
    run = _module({"p.m.x_f__mutmut_1": SURVIVED}, tmp_path)
    assert check_mutation.compare({"m.py": provisional}, {"m.py": run}) == []
    assert check_mutation.compare({"m.py": provisional}, {}) == [
        "m.py: in the baseline but not in this run"
    ]


def test_suspicious_and_crashed_mutants_are_left_out_of_killed_and_total(tmp_path: Path) -> None:
    got = _module(
        {
            **{f"p.m.x_f__mutmut_{i}": KILLED for i in range(100)},
            "p.m.x_g__mutmut_1": 35,  # suspicious
            "p.m.x_g__mutmut_2": -11,  # segfault
        },
        tmp_path,
    )
    assert (got["killed"], got["total"]) == (100, 100)
    assert got["excluded"] == ["p.m.x_g__mutmut_1", "p.m.x_g__mutmut_2"]
    assert got["survivors_by_function"] == {}
    # 2 of 102 is within the cap
    assert check_mutation.compare({"m.py": got}, {"m.py": got}) == []


def test_too_many_suspicious_mutants_fail_and_are_listed(tmp_path: Path) -> None:
    codes = {f"p.m.x_f__mutmut_{i}": KILLED for i in range(10)}
    codes["p.m.x_g__mutmut_1"] = 35
    got = _module(codes, tmp_path)
    problems = check_mutation.compare({"m.py": got}, {"m.py": got})
    assert problems == ["m.py: 1 mutants ended suspicious or crashed (cap 2%): p.m.x_g__mutmut_1"]


def test_a_module_with_no_usable_result_fails_without_dividing_by_zero(tmp_path: Path) -> None:
    base = _module({"p.m.x_f__mutmut_1": KILLED}, tmp_path)
    empty = _module({"p.m.x_f__mutmut_1": 35}, tmp_path)
    problems = check_mutation.compare({"m.py": base}, {"m.py": empty})
    assert "m.py: no mutant gave a usable result" in problems


def test_a_module_not_in_the_baseline_fails(tmp_path: Path) -> None:
    run = _module({"p.m.x_f__mutmut_1": KILLED}, tmp_path)
    assert check_mutation.compare({}, {"new.py": run}) == [
        "new.py: in this run but not in the baseline (run with --update)"
    ]


def _passing_control(tests_dir: Path) -> dict:
    helpers = check_mutation.helper_hashes(tests_dir)
    return {"functions_run": 1, "helpers": helpers, "failures": []}


def _run_main(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *extra: str,
    codes: dict[str, int] | None = None,
    control: dict | None = None,
    no_control: bool = False,
) -> int:
    mutants = tmp_path / "mutants"
    (mutants / "src" / "yallhap").mkdir(parents=True)
    (mutants / "src" / "yallhap" / "a.py.meta").write_text(
        json.dumps({"exit_code_by_key": codes or {"p.a.x_f__mutmut_1": KILLED}})
    )
    tests = tmp_path / "tests"
    tests.mkdir(exist_ok=True)
    if not no_control:
        content = {**_passing_control(tests), **(control or {})}
        (mutants / "control.json").write_text(json.dumps(content))
    source = tmp_path / "src"
    source.mkdir(exist_ok=True)
    (source / "a.py").write_text("x = 1\n")
    argv = ["--baseline", str(tmp_path / "base.json"), "--mutants-dir", str(mutants)]
    argv += ["--tests-dir", str(tests)]
    monkeypatch.setattr("sys.argv", ["check_mutation", *argv, "--source-dir", str(source), *extra])
    return check_mutation.main()


def test_update_keeps_modules_that_were_not_in_the_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    other = {"killed": 3, "total": 4, "survivors_by_function": {}, "source_sha256": "z"}
    (tmp_path / "base.json").write_text(json.dumps({"other.py": other}))
    assert _run_main(tmp_path, monkeypatch, "--update") == 0
    written = json.loads((tmp_path / "base.json").read_text())
    assert sorted(written) == ["a.py", "other.py"]
    assert written["other.py"] == other
    assert "excluded" not in written["a.py"] and "unchecked" not in written["a.py"]


def test_provisional_run_prints_the_would_be_baseline_entry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    provisional = {"killed": 0, "total": 1, "survivors_by_function": {}, "provisional": True}
    (tmp_path / "base.json").write_text(json.dumps({"a.py": {**provisional, "source_sha256": ""}}))
    assert _run_main(tmp_path, monkeypatch) == 0
    out = capsys.readouterr().out
    entry = json.loads(out[out.index("{") : out.rindex("}") + 1])
    assert entry["a.py"]["killed"] == 1 and "provisional" not in entry["a.py"]


FAILED_CONTROL = {
    "failures": [
        {
            "function": "p.a.x_f",
            "tests_in_group": 2,
            "test": "tests/test_a.py::test_x",
            "exit_code": 1,
        }
    ],
}
FAILURE = (
    "p.a.x_f fails on unmutated code when its 2 tests run together in a frozen fork, "
    "at tests/test_a.py::test_x (exit 1), so its kills cannot be trusted"
)


def test_the_52cd896_inflated_kills_pass_the_comparison_but_fail_the_control(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # 52cd896: a test failed on unmutated code under mutmut's frozen forks, so all 40
    # mutants of one function counted as killed, seven of them survivors in truth
    keys = [f"p.a.x_f__mutmut_{i}" for i in range(40)]
    honest = _module({k: SURVIVED if i < 7 else KILLED for i, k in enumerate(keys)}, tmp_path)
    inflated = dict.fromkeys(keys, KILLED)
    base = {"a.py": check_mutation._entry(honest)}
    (tmp_path / "base.json").write_text(json.dumps(base))
    # Kills only rose, which is all the comparison with the baseline can see
    assert check_mutation.compare(base, {"a.py": _module(inflated, tmp_path)}) == []

    assert _run_main(tmp_path, monkeypatch, codes=inflated, control=FAILED_CONTROL) == 1

    assert f"FAIL control: {FAILURE}" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("control", "message"),
    [
        (None, "no control results"),
        ({"functions_run": 0}, "the control ran no functions"),
        (FAILED_CONTROL, FAILURE),
        ({"helpers": {"conftest.py": "old"}}, "conftest.py changed since this mutants/"),
    ],
)
@pytest.mark.parametrize("mode", [(), ("--update",)], ids=["compare", "update"])
def test_without_a_passing_control_nothing_is_trusted(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    control: dict | None,
    message: str,
    mode: tuple[str, ...],
) -> None:
    before = json.dumps(
        {"a.py": {"killed": 1, "total": 1, "survivors_by_function": {}, "source_sha256": "z"}}
    )
    (tmp_path / "base.json").write_text(before)

    code = _run_main(tmp_path, monkeypatch, *mode, control=control, no_control=control is None)

    assert code == 1
    err = capsys.readouterr().err
    assert message in err
    assert "rm -rf mutants" in err
    assert (tmp_path / "base.json").read_text() == before


def test_a_control_older_than_the_run_fails(tmp_path: Path) -> None:
    meta = tmp_path / "src" / "yallhap" / "a.py.meta"
    meta.parent.mkdir(parents=True)
    meta.write_text("{}")
    control = tmp_path / "control.json"
    control.write_text(json.dumps(_passing_control(tmp_path / "tests")))
    os.utime(control, (1, 1))

    (problem,) = check_mutation.control_problems(tmp_path, tmp_path / "tests")

    assert "older than the mutation run" in problem


def test_helper_hashes_cover_conftest_and_modules_that_are_not_tests(tmp_path: Path) -> None:
    for name in ("conftest.py", "helper.py", "test_a.py", "fixtures/data.vcf"):
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_text("x")
    (tmp_path / "__pycache__").mkdir()
    (tmp_path / "__pycache__" / "helper.pyc").write_text("x")

    got = check_mutation.helper_hashes(tmp_path)

    assert sorted(got) == ["conftest.py", "fixtures/data.vcf", "helper.py"]


def test_the_first_control_over_a_mutants_directory_fixes_the_helpers(tmp_path: Path) -> None:
    # mutmut keeps its cached verdicts when only conftest.py or a helper changes, so a
    # fixed fixture must not be approved over the old kills
    tests, mutants = tmp_path / "tests", tmp_path / "mutants"
    tests.mkdir()
    mutants.mkdir()
    (tests / "conftest.py").write_text("x = 1\n")
    first = check_mutation.recorded_helpers(mutants, tests)

    (tests / "conftest.py").write_text("x = 2\n")

    assert check_mutation.recorded_helpers(mutants, tests) == first
    assert check_mutation.helper_hashes(tests) != first


def test_a_mutant_killed_by_the_memory_guard_is_counted_and_named(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    codes = {"p.a.x_f__mutmut_1": KILLED, "p.a.x_f__mutmut_2": -12}
    got = _module(codes, tmp_path)
    assert (got["killed"], got["total"], got["excluded"]) == (2, 2, [])
    assert got["out_of_memory"] == ["p.a.x_f__mutmut_2"]
    assert "out_of_memory" not in check_mutation._entry(got)
    (tmp_path / "base.json").write_text(json.dumps({"a.py": check_mutation._entry(got)}))

    assert _run_main(tmp_path, monkeypatch, codes=codes) == 0

    out = capsys.readouterr().out
    assert "killed by the memory limit, not by a test, in a.py: p.a.x_f__mutmut_2" in out


WORKFLOW = SCRIPT.parent.parent / ".github" / "workflows" / "mutation.yml"


def _workflow_block(start: str) -> str:
    """From the line holding `start` to the next step or job."""
    if not WORKFLOW.exists():
        pytest.skip("no .github directory (running from the sdist)")
    rest = WORKFLOW.read_text().split(start, 1)[1]
    return rest.split("\n      - ", 1)[0]


def test_the_nightly_bounds_mutant_memory_and_says_when_mutmut_did_not_finish() -> None:
    mutate = _workflow_block("- name: Mutate")
    assert "scripts/mutation_memory_guard.py --limit-mb" in mutate
    assert "finished=true" in mutate
    assert "::error::" in mutate
    for step in ("- name: Control", "- name: Compare with the baseline"):
        assert "if: ${{ !cancelled() }}" in _workflow_block(step), step
    report = WORKFLOW.read_text().split("\n  finished:\n", 1)[1]
    assert "needs: mutmut" in report
    assert "if: ${{ !cancelled() }}" in report
    assert "needs.mutmut.outputs.finished != 'true'" in report
    assert "::error::mutmut did not finish" in report


def test_committed_baseline_is_well_formed() -> None:
    path = SCRIPT.parent.parent / ".github" / "mutation-baseline.json"
    if not path.exists():
        pytest.skip("no .github directory (running from the sdist)")
    baseline = json.loads(path.read_text())
    # One entry per module mutmut mutates, so a module added to source_paths has a baseline
    import tomllib

    config = tomllib.loads((path.parent.parent / "pyproject.toml").read_text())["tool"]["mutmut"]
    assert sorted(baseline) == sorted(Path(p).name for p in config["source_paths"])
    for name, module in baseline.items():
        if module.get("provisional"):
            continue
        assert 0 < module["killed"] <= module["total"], name
        assert (
            sum(module["survivors_by_function"].values()) <= module["total"] - module["killed"]
        ), name


def test_mutmut_copies_every_top_level_doc() -> None:
    # Tests read the top-level docs; mutmut runs them from mutants/, which holds only
    # what also_copy names, so a doc missing there fails every nightly run
    import tomllib

    root = Path(__file__).resolve().parents[1]
    also_copy = tomllib.loads((root / "pyproject.toml").read_text())["tool"]["mutmut"]["also_copy"]
    docs = sorted(p.name for p in [*root.glob("*.md"), *root.glob("*.cff")])

    assert [d for d in docs if d not in also_copy] == []
