"""
The father-son pairs of the `pairs` analysis (scripts/make_pairs.py), and that the two
committed lists are what the script writes from the committed pedigree and the released
table of 2,220 men.
"""

from __future__ import annotations

import hashlib
import importlib.util
import sys
from collections import Counter
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

DATA = HARNESS / "data"
PEDIGREE = DATA / "1kGP.3202_samples.pedigree_info.txt"
MEN = REPO / "results" / "downsample_agreement" / "calls.tsv"
HEADER = "sampleID fatherID motherID sex\n"


def _load():
    spec = importlib.util.spec_from_file_location("make_pairs", REPO / "scripts" / "make_pairs.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside tracked code: a scored run refuses stray files
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


make_pairs = _load()


def _pedigree(tmp_path: Path, rows: list[str]) -> Path:
    path = tmp_path / "pedigree.txt"
    path.write_text(HEADER + "".join(f"{row}\n" for row in rows))
    return path


# --- the rule ---------------------------------------------------------------------------


def test_a_pair_is_a_son_and_his_father_both_in_the_list(tmp_path: Path) -> None:
    pedigree = _pedigree(
        tmp_path,
        [
            "F1 0 0 1",  # a founder: no father
            "S1 F1 M1 1",  # kept
            "D1 F1 M1 2",  # a daughter
            "S2 F2 M2 1",  # his father is not in the list
            "S3 F1 M1 1",  # he is not in the list
        ],
    )
    rows = make_pairs.read_pedigree(pedigree)
    assert make_pairs.pairs(rows, {"F1", "S1", "S2", "D1"}) == (("F1", "S1"),)


def test_pairs_are_in_the_order_of_the_pedigree_and_fathers_first(tmp_path: Path) -> None:
    pedigree = _pedigree(tmp_path, ["S2 F1 0 1", "S1 F1 0 1", "S0 F0 0 1"])
    found = make_pairs.pairs(make_pairs.read_pedigree(pedigree), {"F0", "F1", "S0", "S1", "S2"})
    assert found == (("F1", "S2"), ("F1", "S1"), ("F0", "S0"))


def test_the_men_are_every_man_of_a_pair_once_and_sorted() -> None:
    assert make_pairs.men((("F1", "S2"), ("F1", "S1"), ("A", "S0"))) == (
        "A",
        "F1",
        "S0",
        "S1",
        "S2",
    )


@pytest.mark.parametrize(
    "text",
    [
        "sample father mother sex\nS1 F1 0 1\n",  # another header
        HEADER + "S1 F1 0\n",  # a short row
        HEADER + "S1 F1 0 1 extra\n",  # a long row
        HEADER + "S1 F1 0 3\n",  # a sex that is neither 1 nor 2
        HEADER + "S1 F1 0 1\nS1 F2 0 1\n",  # one person twice
        HEADER,  # no rows
    ],
)
def test_a_pedigree_that_is_not_in_the_format_is_refused(tmp_path: Path, text: str) -> None:
    path = tmp_path / "pedigree.txt"
    path.write_text(text)
    with pytest.raises(ValueError):
        make_pairs.read_pedigree(path)


def test_a_pedigree_with_another_checksum_is_refused(tmp_path: Path) -> None:
    pedigree = _pedigree(tmp_path, ["S1 F1 0 1"])
    with pytest.raises(ValueError, match="sha256"):
        make_pairs.check_sha256(pedigree, "0" * 64)
    make_pairs.check_sha256(pedigree, hashlib.sha256(pedigree.read_bytes()).hexdigest())


def test_the_list_of_men_needs_a_sample_column(tmp_path: Path) -> None:
    table = tmp_path / "calls.tsv"
    table.write_text("name\tcall\nS1\tR\n")
    with pytest.raises(ValueError, match="sample"):
        make_pairs.read_men(table)


def test_an_existing_output_is_not_overwritten(tmp_path: Path) -> None:
    out = tmp_path / "pairs.tsv"
    out.write_text("kept\n")
    code = make_pairs.main(
        [
            "--pedigree",
            str(PEDIGREE),
            "--men",
            str(MEN),
            "--pairs",
            str(out),
            "--samples",
            str(tmp_path / "samples"),
        ]
    )
    assert code == 1 and out.read_text() == "kept\n"


# --- the committed files ----------------------------------------------------------------


def test_the_committed_pedigree_is_the_published_file() -> None:
    assert hashlib.sha256(PEDIGREE.read_bytes()).hexdigest() == make_pairs.PEDIGREE_SHA256
    assert make_pairs.PEDIGREE_SHA256.startswith("0f9cfcba")
    assert make_pairs.PEDIGREE_SHA256.endswith("7a20f9")


def test_the_released_table_holds_2220_men() -> None:
    assert len(make_pairs.read_men(MEN)) == 2220


def test_the_committed_lists_are_what_the_script_writes(tmp_path: Path) -> None:
    pairs_out, samples_out = tmp_path / "pairs.tsv", tmp_path / "samples"
    arguments = ["--pedigree", str(PEDIGREE), "--men", str(MEN)]
    arguments += ["--pairs", str(pairs_out), "--samples", str(samples_out)]
    assert make_pairs.main(arguments) == 0
    assert pairs_out.read_bytes() == (DATA / "pairs.pairs.tsv").read_bytes()
    assert samples_out.read_bytes() == (DATA / "pairs.samples").read_bytes()


def test_the_counts_are_the_preprints() -> None:
    """309 pairs of 617 men: the pedigree gives 310 sons a father, one of those fathers
    (NA19226) is not among the 2,220 men, and one father has two sons."""
    rows = make_pairs.read_pedigree(PEDIGREE)
    with_father = [row for row in rows if row.sex == "1" and row.father != "0"]
    listed = make_pairs.read_men(MEN)
    assert len(with_father) == 310 and all(row.sample in listed for row in with_father)
    assert [row.father for row in with_father if row.father not in listed] == ["NA19226"]
    lines = (DATA / "pairs.pairs.tsv").read_text().splitlines()
    found = [tuple(line.split("\t")) for line in lines]
    assert len(found) == 309 and all(len(pair) == 2 for pair in found)
    samples = (DATA / "pairs.samples").read_text().splitlines()
    assert len(samples) == 617 and samples == sorted(set(samples))
    assert set(samples) == {man for pair in found for man in pair}
    assert len({son for _, son in found}) == 309
    twice = [father for father, count in Counter(f for f, _ in found).items() if count > 1]
    assert len(twice) == 1 and Counter(f for f, _ in found)[twice[0]] == 2
    assert not {father for father, _ in found} & {son for _, son in found}
