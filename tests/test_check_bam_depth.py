"""
scripts/check_bam_depth.py: the rule of METHOD_LOG.md entry 8 that judges a minimum of 3
reads for well-covered BAM files on the second set of men, read from an export of the
`bam-check` analysis.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "check_bam_depth.py"
if not SCRIPT.is_file():
    pytest.skip("no scripts/ (running from the sdist)", allow_module_level=True)


def _load():
    spec = importlib.util.spec_from_file_location("check_bam_depth", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


check = _load()

# (truth, config suffix, against): the cells the rule reads for a depth
CELLS = (
    ("check-depth-vs-released", "", "check-d10"),
    ("check-vcf-calls", "", ""),
    ("check-thin-vs-released", "-thin-well", "check-d10-thin-well"),
    ("check-thin-vs-full", "-thin-well", "check-d10"),
)
COLUMNS = ("config", "truth", "repetition", "against", "above", "below", "conflict", "no_call")
FULL = "check-thin-vs-full"


def _export(
    tmp_path: Path,
    changes: dict | None = None,
    met: dict | None = None,
    lost: dict | None = None,
) -> Path:
    """An export in which every depth passes, but for `changes`: (depth, truth,
    repetition) -> {column: count}; `met`: depth -> the word of its conflicts criterion;
    `lost`: depth -> calls of full files lost under it. At 10 reads, 6 thinned copies are
    above their man's full-file call and 1 has no call."""
    changes, met, lost = changes or {}, met or {}, lost or {}
    rows = []
    for depth in (1, 2, 3):
        for truth, suffix, against in CELLS:
            for repetition in (1, 2):
                counts = {"above": 0, "below": 5, "conflict": 0, "no_call": 0}
                counts |= changes.get((depth, truth, repetition), {})
                rows.append(
                    {
                        "config": f"check-d{depth}{suffix}",
                        "truth": truth,
                        "repetition": repetition,
                        "against": against,
                        **counts,
                    }
                )
    for repetition in (1, 2):
        counts = {"above": 6, "below": 0, "conflict": 0, "no_call": 1}
        counts |= changes.get((10, FULL, repetition), {})
        rows.append(
            {
                "config": "check-d10-thin-well",
                "truth": FULL,
                "repetition": repetition,
                "against": "check-d10",
                **counts,
            }
        )
    text = "\t".join(COLUMNS) + "\n"
    text += "".join("\t".join(str(row.get(c, "")) for c in COLUMNS) + "\n" for row in rows)
    (tmp_path / "accuracy.tsv").write_text(text)
    criteria = "criterion\tmeasure\ta\tb\trepetition\ta_only\tmet\n"
    for repetition in (1, 2):
        for suffix, measure in (("", "conflicts"), ("", "no-call"), ("-thin-well", "no-call")):
            word = met.get(3, "True") if measure == "conflicts" else "True"
            gone = lost.get(3, 0) if (measure, suffix) == ("no-call", "") else 0
            criteria += (
                f"1\t{measure}\tcheck-d3{suffix}\tcheck-d10{suffix}\t{repetition}\t{gone}\t{word}\n"
            )
    (tmp_path / "criteria.tsv").write_text(criteria)
    return tmp_path


def test_a_depth_within_every_limit_passes(tmp_path: Path) -> None:
    found = check.decide(_export(tmp_path))
    assert found.passed
    assert found.depths[3].broken == []


@pytest.mark.parametrize(
    ("truth", "column"),
    [
        ("check-depth-vs-released", "conflict"),
        ("check-depth-vs-released", "above"),
        ("check-vcf-calls", "conflict"),
        ("check-thin-vs-full", "conflict"),
    ],
)
def test_one_man_over_a_hard_limit_in_one_repetition_fails_the_depth(
    tmp_path: Path, truth: str, column: str
) -> None:
    found = check.decide(_export(tmp_path, {(3, truth, 2): {column: 1}}))
    assert found.depths[3].broken == [f"{truth}: {column} 1 (repetition 2)"]
    assert not found.passed


def test_as_many_copies_above_the_full_call_as_at_ten_reads_passes(tmp_path: Path) -> None:
    """At 10 reads 6 copies are above and 1 has no call: 7 in all."""
    both = {(3, FULL, r): {"above": 7} for r in (1, 2)}
    assert check.decide(_export(tmp_path, both)).passed


def test_one_more_copy_above_the_full_call_than_at_ten_reads_fails(tmp_path: Path) -> None:
    found = check.decide(_export(tmp_path, {(3, FULL, 1): {"above": 8}}))
    assert found.depths[3].broken == [
        f"{FULL}: 8 copies above the full-file call or without a call, "
        "7 at 10 reads (repetition 1)"
    ]
    assert not found.passed


def test_a_copy_without_a_call_counts_as_above_the_full_call(tmp_path: Path) -> None:
    found = check.decide(_export(tmp_path, {(3, FULL, 2): {"above": 5, "no_call": 3}}))
    assert not found.passed
    assert "8 copies above" in found.depths[3].broken[0]


def test_a_copy_shallower_than_itself_at_ten_reads_is_no_limit(tmp_path: Path) -> None:
    """The limit the first set broke. The owner replaced it with the count against the
    full file (entry 8); it is still reported."""
    both = {(3, "check-thin-vs-released", r): {"above": 4} for r in (1, 2)}
    found = check.decide(_export(tmp_path, both))
    assert found.passed
    assert "4 shallower than the same copy at 10 reads" in check.report(found)


def test_a_call_of_a_full_file_lost_fails_the_depth(tmp_path: Path) -> None:
    found = check.decide(_export(tmp_path, lost={3: 1}))
    assert found.depths[3].broken == [
        "lost calls: 1 with a call at 10 reads and none under check-d3"
    ]


def test_a_criterion_that_is_not_met_fails_the_depth(tmp_path: Path) -> None:
    found = check.decide(_export(tmp_path, met={3: "False"}))
    assert found.depths[3].broken == ["criterion: check-d3 against check-d10 is not met"]
    assert not check.decide(_export(tmp_path, met={3: ""})).passed  # could not be judged


def test_depths_one_and_two_are_reported_and_do_not_decide(tmp_path: Path) -> None:
    changes = {(depth, "check-vcf-calls", 1): {"conflict": 2} for depth in (1, 2)}
    found = check.decide(_export(tmp_path, changes))
    assert found.passed
    text = check.report(found)
    assert "depth 1 (reported, not judged): " in text
    assert "check-vcf-calls: conflict 2 (repetition 1)" in text
    assert "depth 3 (judged): " in text


def test_a_missing_row_is_an_error_and_not_a_pass(tmp_path: Path) -> None:
    export = _export(tmp_path)
    table = export / "accuracy.tsv"
    kept = [
        line
        for line in table.read_text().splitlines()
        if not line.startswith(f"check-d10-thin-well\t{FULL}\t2")
    ]
    table.write_text("\n".join(kept) + "\n")
    with pytest.raises(ValueError, match=f"check-d10-thin-well on {FULL}, repetition 2"):
        check.decide(export)


def test_a_criteria_table_without_the_no_call_rows_is_an_error(tmp_path: Path) -> None:
    export = _export(tmp_path)
    table = export / "criteria.tsv"
    kept = [line for line in table.read_text().splitlines() if "no-call\tcheck-d3-thin" not in line]
    table.write_text("\n".join(kept) + "\n")
    with pytest.raises(ValueError, match="no no-call row for check-d3-thin-well"):
        check.decide(export)


def test_a_criteria_table_without_one_repetition_is_an_error(tmp_path: Path) -> None:
    """Entry 8 says "in either repetition": half a table must not pass."""
    export = _export(tmp_path)
    table = export / "criteria.tsv"
    kept = [line for line in table.read_text().splitlines() if "\t2\t0\tTrue" not in line]
    table.write_text("\n".join(kept) + "\n")
    with pytest.raises(ValueError, match="against check-d10, repetition 2"):
        check.decide(export)


def test_the_report_gives_the_count_against_the_full_file_at_both_depths(tmp_path: Path) -> None:
    both = {(3, FULL, r): {"above": 2} for r in (1, 2)}
    text = check.report(check.decide(_export(tmp_path, both)))
    assert "2 copies above the full-file call or without a call (7 at 10 reads)" in text


def test_the_report_gives_the_verdict(tmp_path: Path) -> None:
    assert "verdict: 3 reads is within every limit" in check.report(check.decide(_export(tmp_path)))
    failed = check.decide(_export(tmp_path, {(3, "check-vcf-calls", 1): {"conflict": 1}}))
    assert "verdict: 3 reads is out; BAM input keeps its 10 reads" in check.report(failed)


def test_the_command_prints_the_report_and_fails_on_a_bad_export(tmp_path: Path, capsys) -> None:
    assert check.main([str(_export(tmp_path))]) == 0
    assert "verdict:" in capsys.readouterr().out
    (tmp_path / "accuracy.tsv").unlink()
    assert check.main([str(tmp_path)]) == 1
    assert "check_bam_depth:" in capsys.readouterr().err
