"""
scripts/make_bam_sets.py: the sample lists, thinning tables, pairs and labels of one set
of men for the BAM depth test (issue 12), from the fetch record and the coverage count.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "make_bam_sets.py"
if not SCRIPT.is_file():
    pytest.skip("no scripts/ (running from the sdist)", allow_module_level=True)


def _load():
    spec = importlib.util.spec_from_file_location("make_bam_sets", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


sets = _load()
COVER = "file\tsites_with_reads\tsites_10_or_more\tshare\twell_covered\n"


def _write(tmp_path: Path, well: dict[str, str], labels: str = "A\tR-L21\nB\tI-DF29\nC\tJ-M172\n"):
    """Three men fetched in rank order B, A, C (C failed once), and their coverage."""
    (tmp_path / "fetch.tsv").write_text(
        "1\tB\tok\t10.0\t5\t2026-12-31T00:00:00Z\n"
        "2\tA\tok\t10.0\t5\t2026-12-31T00:00:00Z\n"
        "3\tX\tfailed\t1.0\t0\t2026-12-31T00:00:00Z\n"
        "4\tC\tok\t10.0\t5\t2026-12-31T00:00:00Z\n"
    )
    (tmp_path / "coverage.tsv").write_text(
        COVER + "".join(f"{name}\t100\t60\t0.6000\t{flag}\n" for name, flag in well.items())
    )
    (tmp_path / "calls.tsv").write_text(
        "sample\theuristic.call\n" + labels.replace("\t", "\t") + "Z\tQ-M242\n"
    )
    return sets.build(
        fetch=tmp_path / "fetch.tsv",
        coverage=tmp_path / "coverage.tsv",
        calls=tmp_path / "calls.tsv",
        column="heuristic.call",
        levels=(50, 25),
        seed=7,
    )


def _all(names: tuple[str, ...], flags: str) -> dict[str, str]:
    """Coverage rows for each man and each of his two copies; flags are y or n in that order."""
    files = [f"{man}{suffix}" for man in names for suffix in ("", "-t50", "-t25")]
    return {name: {"y": "yes", "n": "no"}[flag] for name, flag in zip(files, flags, strict=True)}


def test_the_files_are_split_by_whether_they_are_well_covered(tmp_path: Path) -> None:
    made = _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"))
    assert made["full-well.samples"] == "A\nB\n"
    assert made["full-shallow.samples"] == "C\n"
    assert made["thin-well.samples"] == "A-t50\n"
    assert made["thin-shallow.samples"] == "A-t25\nB-t25\nB-t50\n"


def test_a_thinned_copy_of_a_man_who_is_not_well_covered_is_left_out(tmp_path: Path) -> None:
    """His full file is reported and not judged, so there is nothing to compare a copy with."""
    made = _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"))
    listed = "".join(text for name, text in made.items() if name != "thin-all.table.tsv")
    assert "C-t" not in listed
    assert "C-t50\tC\t0.5\t7\n" in made["thin-all.table.tsv"]  # made, so that it can be counted


def test_the_thinning_tables_give_name_source_share_and_seed(tmp_path: Path) -> None:
    made = _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"))
    assert made["thin-well.table.tsv"] == "A-t50\tA\t0.5\t7\n"
    assert (
        made["thin-shallow.table.tsv"] == "A-t25\tA\t0.25\t7\nB-t25\tB\t0.25\t7\nB-t50\tB\t0.5\t7\n"
    )
    assert made["thin-all.table.tsv"].count("\n") == 6  # every fetched man, for the count


def test_the_pairs_name_a_file_and_the_file_it_is_compared_with(tmp_path: Path) -> None:
    made = _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"))
    assert made["full-well.pairs.tsv"] == "A\tA\nB\tB\n"
    assert made["thin-well.same.pairs.tsv"] == "A-t50\tA-t50\n"
    assert made["thin-well.full.pairs.tsv"] == "A-t50\tA\n"
    assert made["thin-shallow.full.pairs.tsv"] == "A-t25\tA\nB-t25\tB\nB-t50\tB\n"


def test_the_labels_are_the_vcf_calls_of_the_well_covered_men(tmp_path: Path) -> None:
    made = _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"))
    assert made["full-well.labels.tsv"] == "A\tR-L21\nB\tI-DF29\n"


def test_a_man_without_a_coverage_row_or_a_vcf_call_is_an_error(tmp_path: Path) -> None:
    flags = _all(("A", "B", "C"), "yyn" "ynn" "nnn")
    del flags["B-t25"]
    with pytest.raises(ValueError, match="no coverage row for 1 file"):
        _write(tmp_path, flags)
    with pytest.raises(ValueError, match="no call in the table for 1 man"):
        _write(tmp_path, _all(("A", "B", "C"), "yyn" "ynn" "nnn"), labels="A\tR-L21\nC\tJ-M172\n")


def test_an_empty_list_is_not_written(tmp_path: Path) -> None:
    """`hk` refuses a file with no rows, so a group with no file has no file."""
    made = _write(tmp_path, _all(("A", "B", "C"), "yyy" "yyy" "yyy"))
    assert "full-shallow.samples" not in made and "thin-shallow.samples" not in made
    assert "thin-shallow.table.tsv" not in made
