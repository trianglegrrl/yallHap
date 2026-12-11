"""
scripts/check_mutation.py fails the nightly mutation run on a regression (K4).

It reads mutmut's .meta files, so these tests write small ones and check each
way the comparison can fail, and that an unchanged run passes.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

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


def test_committed_baseline_is_well_formed() -> None:
    baseline = json.loads((SCRIPT.parent.parent / ".github" / "mutation-baseline.json").read_text())
    assert sorted(baseline) == ["bayesian.py", "classifier.py", "cli.py", "scoring.py"]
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
    try:
        import tomllib
    except ModuleNotFoundError:  # Python 3.10
        import tomli as tomllib

    root = Path(__file__).resolve().parents[1]
    also_copy = tomllib.loads((root / "pyproject.toml").read_text())["tool"]["mutmut"]["also_copy"]
    docs = sorted(p.name for p in [*root.glob("*.md"), *root.glob("*.cff")])

    assert [d for d in docs if d not in also_copy] == []
