"""
scripts/choose_bam_depth.py: the rule of METHOD_LOG.md entry 6 that chooses the minimum
read depth for well-covered BAM files, read from an export of the `bam-choose` analysis.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "choose_bam_depth.py"
if not SCRIPT.is_file():
    pytest.skip("no scripts/ (running from the sdist)", allow_module_level=True)


def _load():
    spec = importlib.util.spec_from_file_location("choose_bam_depth", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


choose = _load()

# (truth, config suffix, against suffix): the four limits of entry 6, in its order
CELLS = (
    ("bam-depth-vs-released", "", "bam-d10"),
    ("bam-vcf-calls", "", ""),
    ("bam-thin-vs-released", "-thin-well", "bam-d10-thin-well"),
    ("bam-thin-vs-full", "-thin-well", "bam-d10"),
)
COLUMNS = ("config", "truth", "repetition", "against", "above", "below", "conflict")


def _export(
    tmp_path: Path,
    changes: dict | None = None,
    met: dict | None = None,
    lost: dict | None = None,
) -> Path:
    """An export in which every depth passes with 5 deeper calls, but for `changes`:
    (depth, truth, repetition) -> {column: count}; `met`: depth -> the word of its
    conflicts criterion; `lost`: (depth, config suffix) -> calls lost under that depth."""
    changes, met, lost = changes or {}, met or {}, lost or {}
    rows = []
    for depth in (1, 2, 3):
        for truth, suffix, against in CELLS:
            for repetition in (1, 2):
                counts = {"above": 0, "below": 5, "conflict": 0}
                counts |= changes.get((depth, truth, repetition), {})
                rows.append(
                    {
                        "config": f"bam-d{depth}{suffix}",
                        "truth": truth,
                        "repetition": repetition,
                        "against": against,
                        **counts,
                    }
                )
    rows.append({"config": "bam-d10", "truth": "bam-vcf-calls", "repetition": 1, "conflict": 0})
    text = "\t".join(COLUMNS) + "\n"
    text += "".join("\t".join(str(row.get(c, "")) for c in COLUMNS) + "\n" for row in rows)
    (tmp_path / "accuracy.tsv").write_text(text)
    criteria = "criterion\tmeasure\ta\tb\trepetition\ta_only\tmet\n"
    for depth in (1, 2, 3):
        for repetition in (1, 2):
            for suffix, measure in (("", "conflicts"), ("", "no-call"), ("-thin-well", "no-call")):
                word = met.get(depth, "True") if measure == "conflicts" else "True"
                gone = lost.get((depth, suffix), 0) if measure == "no-call" else 0
                criteria += (
                    f"{depth}\t{measure}\tbam-d{depth}{suffix}\tbam-d10{suffix}"
                    f"\t{repetition}\t{gone}\t{word}\n"
                )
    (tmp_path / "criteria.tsv").write_text(criteria)
    return tmp_path


def test_the_depth_with_the_most_deeper_calls_is_chosen(tmp_path: Path) -> None:
    both = {r: {"below": 9} for r in (1, 2)}
    export = _export(
        tmp_path, {(2, "bam-depth-vs-released", r): counts for r, counts in both.items()}
    )
    assert choose.decide(export).chosen == 2


def test_a_tie_goes_to_the_larger_depth(tmp_path: Path) -> None:
    assert choose.decide(_export(tmp_path)).chosen == 3


def test_the_smaller_count_of_two_repetitions_is_used(tmp_path: Path) -> None:
    export = _export(
        tmp_path,
        {
            (1, "bam-depth-vs-released", 1): {"below": 9},
            (1, "bam-depth-vs-released", 2): {"below": 4},
        },
    )
    found = choose.decide(export)
    assert found.depths[1].deeper == 4 and found.chosen == 3


@pytest.mark.parametrize(
    ("truth", "column"),
    [
        ("bam-depth-vs-released", "conflict"),
        ("bam-depth-vs-released", "above"),
        ("bam-vcf-calls", "conflict"),
        ("bam-thin-vs-released", "above"),
        ("bam-thin-vs-full", "conflict"),
    ],
)
def test_one_man_over_a_limit_in_one_repetition_puts_a_depth_out(
    tmp_path: Path, truth: str, column: str
) -> None:
    export = _export(
        tmp_path,
        {(3, truth, 2): {column: 1}, (3, "bam-depth-vs-released", 1): {"below": 50}},
    )
    found = choose.decide(export)
    assert found.depths[3].broken == [f"{truth}: {column} 1 (repetition 2)"]
    assert found.chosen == 2


def test_a_thinned_copy_above_the_full_call_is_no_limit(tmp_path: Path) -> None:
    """Fewer reads can support only a shallower call than the full file's."""
    export = _export(tmp_path, {(3, "bam-thin-vs-full", 1): {"above": 30}})
    assert choose.decide(export).chosen == 3


def test_a_thinned_copy_on_another_lineage_than_itself_at_ten_is_no_limit(tmp_path: Path) -> None:
    """The owner's limits for a thinned copy are the full file's lineage and the copy's
    own depth at 10 reads. A looser depth may correct a copy that 10 reads got wrong."""
    export = _export(tmp_path, {(3, "bam-thin-vs-released", 1): {"conflict": 4}})
    found = choose.decide(export)
    assert found.depths[3].broken == [] and found.chosen == 3


@pytest.mark.parametrize("suffix", ["", "-thin-well"])
def test_one_call_lost_puts_a_depth_out_even_where_the_totals_match(
    tmp_path: Path, suffix: str
) -> None:
    """`hk` compares the totals of no-calls, so one call lost and one gained is met."""
    found = choose.decide(_export(tmp_path, lost={(3, suffix): 1}))
    assert found.depths[3].broken == [
        f"lost calls: 1 with a call at 10 reads and none under bam-d3{suffix}"
    ]
    assert found.chosen == 2


def test_a_criteria_table_without_the_no_call_rows_is_an_error(tmp_path: Path) -> None:
    export = _export(tmp_path)
    table = export / "criteria.tsv"
    kept = [line for line in table.read_text().splitlines() if "no-call\tbam-d2-thin" not in line]
    table.write_text("\n".join(kept) + "\n")
    with pytest.raises(ValueError, match="no no-call row for bam-d2-thin-well"):
        choose.decide(export)


def test_a_criterion_that_is_not_met_puts_a_depth_out(tmp_path: Path) -> None:
    found = choose.decide(_export(tmp_path, met={3: "False"}))
    assert found.depths[3].broken == ["criterion: bam-d3 against bam-d10 is not met"]
    assert found.chosen == 2
    assert choose.decide(_export(tmp_path, met={3: ""})).chosen == 2  # could not be judged


def test_with_every_depth_out_the_rule_stays_at_ten(tmp_path: Path) -> None:
    changes = {(depth, "bam-vcf-calls", 1): {"conflict": 2} for depth in (1, 2, 3)}
    found = choose.decide(_export(tmp_path, changes))
    assert found.chosen is None
    assert "keeps its 10 reads" in choose.report(found)


def test_a_missing_row_is_an_error_and_not_a_pass(tmp_path: Path) -> None:
    export = _export(tmp_path)
    table = export / "accuracy.tsv"
    kept = [
        line
        for line in table.read_text().splitlines()
        if not line.startswith("bam-d2-thin-well\tbam-thin-vs-full\t2")
    ]
    table.write_text("\n".join(kept) + "\n")
    with pytest.raises(ValueError, match="bam-d2-thin-well on bam-thin-vs-full, repetition 2"):
        choose.decide(export)


def test_the_report_names_the_choice_and_every_count(tmp_path: Path) -> None:
    text = choose.report(choose.decide(_export(tmp_path)))
    assert "chosen: 3" in text
    assert "depth 1: 5 deeper calls, within every limit" in text
