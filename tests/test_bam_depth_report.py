"""
The figures on docs/validation/bam_depth.md and in the changelog equal the exports.

The page is written by hand from results/bam_depth/, the `hk bench export` of the three
analyses of issue 12. Every table row on it is compared with the export row it names, for
both repetitions, and the counts quoted in sentences are compared with their source.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
EXPORTS = REPO / "results" / "bam_depth"
PAGE = REPO / "docs" / "validation" / "bam_depth.md"
if not (EXPORTS.is_dir() and PAGE.is_file()):
    pytest.skip("no results/bam_depth or no page (running from the sdist)", allow_module_level=True)

ANALYSES = ("bam-choose", "bam-choose-shallow", "bam-check")
COLUMNS = {
    "Files": "n",
    "Same": "same",
    "Above": "above",
    "Below": "below",
    "Exact": "exact",
    "Deeper": "deeper",
    "Shallower": "shallower",
    "Conflict": "conflict",
    "No call": "no_call",
}


def _accuracy() -> dict[tuple[str, str, str], dict[str, str]]:
    """Export rows by (configuration, truth, repetition), over the three analyses."""
    found: dict[tuple[str, str, str], dict[str, str]] = {}
    for analysis in ANALYSES:
        with open(EXPORTS / analysis / "accuracy.tsv", newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = (row["config"], row["truth"], row["repetition"])
                assert key not in found, key
                found[key] = row
    return found


def _page_rows() -> list[dict[str, str]]:
    rows, header = [], None
    for line in PAGE.read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            header = None
            continue
        cells = [cell.strip().strip("`") for cell in line.strip("|").split("|")]
        if header is None:
            header = cells
        elif not set(cells[0]) <= {"-"}:
            rows.append(dict(zip(header, cells, strict=True)))
    return rows


def _count(config: str, truth: str, column: str) -> int:
    values = {_accuracy()[config, truth, rep][column] for rep in ("1", "2")}
    assert len(values) == 1, (config, truth, column, values)
    return int(values.pop())


def test_every_table_row_equals_its_export_row_in_both_repetitions() -> None:
    rows = _page_rows()
    assert len(rows) == 32
    for row in rows:
        for shown, column in COLUMNS.items():
            if shown in row:
                expected = _count(row["Configuration"], row["Comparison"], column)
                assert int(row[shown]) == expected, (row, shown)


def test_every_export_row_of_a_compared_truth_is_on_the_page() -> None:
    shown = {(row["Configuration"], row["Comparison"]) for row in _page_rows()}
    assert shown == {(config, truth) for config, truth, _ in _accuracy()}


def test_the_counts_in_sentences_equal_the_exports() -> None:
    text = " ".join(PAGE.read_text(encoding="utf-8").split())
    first = ("bam-thin-vs-full", "bam-thin-vs-released")
    assert f"for {_count('bam-d3-thin-well', first[1], 'above')} of 509 copies" in text
    assert (
        f"At 10 reads, {_count('bam-d10-thin-well', first[0], 'above')} of the 509 copies fell "
        f"short of their man's full-file call; at 3 reads, "
        f"{_count('bam-d3-thin-well', first[0], 'above')} did."
    ) in text
    assert _count("check-d10-thin-well", "check-thin-vs-full", "above") == 37
    assert _count("check-d3-thin-well", "check-thin-vs-full", "above") == 0
    assert "At 10 reads, 37 of the 476 copies fell short" in text
    assert "at 3 reads, none did" in text
    assert f"The {_count('check-d3-thin-well', 'check-thin-vs-full', 'below')} copies" in text
    assert _count("bam-d10-thin-shallow", "bam-shallow-vs-full", "n") == 391
    for config, n in (("bam-d3-thin-well", 509), ("check-d3-thin-well", 476)):
        truth = "bam-thin-vs-full" if config.startswith("bam") else "check-thin-vs-full"
        assert _count(config, truth, "n") == n
        assert _count(config, truth, "conflict") == 0
        assert _count(config, truth, "no_call") == 0


def test_the_changelog_quotes_the_same_counts() -> None:
    text = " ".join((REPO / "CHANGELOG.md").read_text(encoding="utf-8").split())
    match = re.search(
        r"of (\d+) well-covered copies, (\d+) got a shallower call at 3 reads than the same "
        r"copy at 10\..*?of (\d+) well-covered copies, (\d+) fell short of their man's "
        r"full-file call at 10 reads and none at 3",
        text,
    )
    assert match is not None
    assert [int(g) for g in match.groups()] == [
        _count("bam-d3-thin-well", "bam-thin-vs-released", "n"),
        _count("bam-d3-thin-well", "bam-thin-vs-released", "above"),
        _count("check-d3-thin-well", "check-thin-vs-full", "n"),
        _count("check-d10-thin-well", "check-thin-vs-full", "above"),
    ]
    assert _count("check-d3-thin-well", "check-thin-vs-full", "above") == 0
