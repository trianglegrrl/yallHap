"""
The figures on docs/validation/father_son.md equal the export of the `pairs` analysis.

The page is written by hand from results/father_son/pairs/, what `hk bench export` wrote
for the scored run. Every table row on it is compared with the export row it names, for
both repetitions, and the counts quoted in sentences are compared with their source.
"""

from __future__ import annotations

import csv
import json
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
EXPORT = REPO / "results" / "father_son" / "pairs"
PAGE = REPO / "docs" / "validation" / "father_son.md"
HARNESS = REPO / "harness"
if not (EXPORT.is_dir() and PAGE.is_file()):
    pytest.skip("no results/father_son or no page", allow_module_level=True)
# The sdist carries results/ and docs/ but not harness/ (MANIFEST.in).
needs_harness = pytest.mark.skipif(not HARNESS.is_dir(), reason="no harness/ (the sdist)")

CONFIGS = (
    "pairs-yallhap-heuristic",
    "pairs-yallhap-bayesian",
    "pairs-yhaplo",
    "pairs-haplogrouper",
    "pairs-yleaf",
)
COUNTS = {
    "Pairs": "n",
    "Same": "same",
    "Above": "above",
    "Below": "below",
    "Conflict": "conflict",
    "No call": "no_call",
    "Unplaceable": "unplaceable",
}


def _table(name: str) -> list[dict[str, str]]:
    with open(EXPORT / name, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _export() -> dict:
    return json.loads((EXPORT / "export.json").read_text(encoding="utf-8"))


def _text() -> str:
    return " ".join(PAGE.read_text(encoding="utf-8").split())


def _page_rows(first_column_after: str) -> list[dict[str, str]]:
    """The rows of the page's table whose second column is `first_column_after`."""
    rows, header = [], None
    for line in PAGE.read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            header = None
            continue
        cells = [cell.strip().strip("`") for cell in line.strip("|").split("|")]
        if header is None:
            header = cells
        elif not set(cells[0]) <= {"-"} and header[1] == first_column_after:
            rows.append(dict(zip(header, cells, strict=True)))
    return rows


def _accuracy(config: str, column: str) -> str:
    values = {row[column] for row in _table("accuracy.tsv") if row["config"] == config}
    assert len(values) == 1, (config, column, values)  # the two repetitions agree
    return values.pop()


def test_the_export_is_the_scored_run_of_pairs_under_its_lock() -> None:
    export = _export()
    assert export["analysis"] == export["lock"] == "pairs"
    assert export["results"] == "scored"
    assert export["changed_since_lock"] == []
    assert export["flagged"] == export["excluded"] == export["cannot_read"] == []
    text = _text()
    version = export["harnesskit"]["version"]
    assert f"[harnesskit](https://github.com/trianglegrrl/harnesskit) {version} under" in text
    assert export["started"].startswith("2027-01-01")
    assert "`harness/locks/pairs.json`, on 1 January 2027." in text
    rows = _table("accuracy.tsv")
    assert {(row["config"], row["repetition"]) for row in rows} == {
        (config, rep) for config in CONFIGS for rep in ("1", "2")
    }
    assert {(row["truth"], row["tree"], row["failed"]) for row in rows} == {
        ("father-son", "yfull-14.06.0", "0")
    }
    assert "Every call is compared as a node of YFull 14.06.0." in text


def test_every_row_of_the_result_table_equals_the_export_in_both_repetitions() -> None:
    rows = _page_rows("Pairs")
    assert [row["Configuration"] for row in rows] == list(CONFIGS)
    for row in rows:
        config = row["Configuration"]
        for shown, column in COUNTS.items():
            assert row[shown] == _accuracy(config, column), (config, shown)
        assert row["Mean depth"] == f"{float(_accuracy(config, 'detail')):.2f}", config


def test_the_sentences_about_conflicts_and_calls_equal_the_export() -> None:
    text = _text()
    for config in CONFIGS:
        assert _accuracy(config, "conflict") == "0"
        assert _accuracy(config, "no_call") == "0"
    assert "No configuration put a pair on two lineages, and none left a man without a call" in text
    unplaceable = {config: _accuracy(config, "unplaceable") for config in CONFIGS}
    assert unplaceable == {**dict.fromkeys(CONFIGS, "0"), "pairs-yhaplo": "5"}
    assert "The five pairs yhaplo's calls could not be placed for" in text
    pairs = {_accuracy(config, "n") for config in CONFIGS}
    assert pairs == {"309"}
    assert text.startswith("# Father and son at full coverage: 309 pairs, five configurations")
    assert "309 father-son pairs of 617 men" in text
    assert "- 309 independent observations: one father is in two pairs." in text


@needs_harness
def test_the_men_on_the_page_are_the_men_of_the_pair_list() -> None:
    lines = (HARNESS / "data" / "pairs.pairs.tsv").read_text(encoding="utf-8").splitlines()
    men = {man for line in lines for man in line.split("\t")}
    assert (len(lines), len(men)) == (309, 617)
    assert len({line.split("\t")[0] for line in lines}) == 308  # one father has two sons
    listed = (HARNESS / "data" / "pairs.samples").read_text(encoding="utf-8").split()
    assert set(listed) == men
    text = _text()
    assert "309 father-son pairs of 617 men" in text
    assert "all 617 men are among the men" in text
    assert "One father has two sons, so he is in two pairs." in text


def test_the_pass_mark_section_equals_the_criteria() -> None:
    rows = _table("criteria.tsv")
    assert {row["criterion"] for row in rows} == {"1", "2", "3", "4", "5", "6"}
    assert len(rows) == 24  # six criteria, two measures, two repetitions
    assert {(row["verdict"], row["met"], row["a_value"], row["b_value"]) for row in rows} == {
        ("met", "True", "0", "0")
    }
    assert {row["measure"] for row in rows} == {"pair-conflicts", "no-call"}
    placed = {(row["b"], row["both_placed"]) for row in rows}
    assert placed == {
        ("pairs-yhaplo", "304"),
        ("pairs-haplogrouper", "309"),
        ("pairs-yleaf", "309"),
    }
    assert {criterion["verdict"] for criterion in _export()["criteria"]} == {"met"}
    text = _text()
    assert "Six criteria were set before the run (entry 9)." in text
    assert "All six were met, with 0 against 0 in every comparison of both repetitions" in text
    assert "placed 304 pairs in each comparison with yhaplo and 309 in the others" in text


def test_the_shuffle_sentence_equals_the_export() -> None:
    (check,) = _export()["shuffle_check"]
    assert check["shuffled"] == "pair partners"
    assert check["floor"] == 0.5
    assert check["conflicts"] == check["compared"]
    shuffled = sum(int(_accuracy(config, "n")) for config in CONFIGS)
    sentence = (
        f"All {check['compared']:,} pairs that could be compared were, over the first "
        f"repetition of the five configurations, against a floor of {check['floor']}. Of the "
        f"{shuffled:,} shuffled pairs, {shuffled - check['compared']} of yhaplo's could not "
        "be placed."
    )
    assert sentence in _text()


def test_every_row_of_the_time_table_equals_the_export() -> None:
    rows = _page_rows("Threads")
    exported = {row["config"]: row for row in _table("performance.tsv")}
    assert [row["Configuration"] for row in rows] == list(CONFIGS) == list(exported)
    for row in rows:
        source = exported[row["Configuration"]]
        assert source["repetitions"] == "2"
        assert row["Threads"] == source["threads"]
        assert row["Wall time (s)"] == f"{float(source['wall_s']):.1f}"
        assert row["Peak memory (MiB)"] == f"{float(source['peak_mb']):,.0f}"


@needs_harness
def test_the_versions_on_the_page_are_the_declared_ones() -> None:
    with open(HARNESS / "bench.toml", "rb") as handle:
        tools = {tool["id"]: tool["version"] for tool in tomllib.load(handle)["tool"]}
    text = _text()
    assert f"yallHap {tools['yallhap-pairs']} (the wheel from PyPI)" in text
    assert f"with the released yallHap {tools['yallhap-pairs']}." in text
    assert f"yhaplo {tools['yhaplo-pairs']}," in text
    assert f"HaploGrouper at commit `{tools['haplogrouper-pairs'][:7]}`" in PAGE.read_text("utf-8")
    assert f"Yleaf {tools['yleaf']}," in text


def test_the_validation_index_links_the_page() -> None:
    index = (REPO / "docs" / "validation" / "README.md").read_text(encoding="utf-8")
    assert "[father_son.md](father_son.md)" in index
