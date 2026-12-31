"""
The ranking of men for the BAM depth test (scripts/draw_bam_men.py), and that the two
committed rankings are what it writes from the scored tables.
"""

from __future__ import annotations

import hashlib
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

SEED = "yallhap-issue-12"
SETS = {
    "bam-choose": REPO / "results" / "gnomad_v312_1kg" / "calls.tsv",
    "bam-check": REPO / "results" / "gnomad_v312_hgdp" / "calls.tsv",
}


def _load():
    spec = importlib.util.spec_from_file_location(
        "draw_bam_men", REPO / "scripts" / "draw_bam_men.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside tracked code: a scored run refuses stray files
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


ranking = _load()


def test_the_order_is_by_the_hash_of_seed_tab_id() -> None:
    ids = [f"S{n}" for n in range(40)]
    by_hash = sorted(ids, key=lambda name: hashlib.sha256(f"seed\t{name}".encode()).hexdigest())
    assert ranking.order(ids, "seed") == tuple(by_hash)


def test_the_order_does_not_depend_on_the_order_given() -> None:
    ids = [f"S{n}" for n in range(40)]
    assert ranking.order(ids, "seed") == ranking.order(reversed(ids), "seed")


def test_the_order_changes_with_the_seed() -> None:
    ids = [f"S{n}" for n in range(40)]
    assert ranking.order(ids, "one") != ranking.order(ids, "two")


def test_a_repeated_id_is_refused() -> None:
    with pytest.raises(ValueError, match="more than once: b"):
        ranking.order(["a", "b", "b"], "seed")


@pytest.mark.parametrize("name", ["", " a", "a "])
def test_an_empty_or_padded_id_is_refused(name: str) -> None:
    with pytest.raises(ValueError, match="empty or has white space"):
        ranking.order(["x", name], "seed")


@pytest.mark.parametrize(("count", "listed"), [(0, 2), (3, 2), (2, 4)])
def test_a_count_or_length_that_cannot_be_met_is_refused(
    tmp_path: Path, count: int, listed: int
) -> None:
    with pytest.raises(ValueError, match="need 1 <= count <= listed <= 3"):
        ranking.write_order(("a", "b", "c"), count, listed, tmp_path / "out.tsv")
    assert not (tmp_path / "out.tsv").exists()


def test_a_table_without_a_sample_column_fails_with_a_message(tmp_path: Path, capsys) -> None:
    table = tmp_path / "calls.tsv"
    table.write_text("id\tcall\nA\tR\n", encoding="utf-8")
    out = tmp_path / "out.tsv"
    code = ranking.main(
        ["--calls", str(table), "--seed", SEED, "--count", "1", "--listed", "1", "--out", str(out)]
    )
    assert code == 1 and not out.exists()
    assert "no column named sample" in capsys.readouterr().err


@pytest.mark.parametrize("name", sorted(SETS))
def test_the_committed_ranking_is_what_the_script_writes(name: str, tmp_path: Path) -> None:
    out = tmp_path / "rank.tsv"
    code = ranking.main(
        ["--calls", str(SETS[name]), "--seed", SEED, "--count", "100", "--listed", "150"]
        + ["--out", str(out)]
    )
    assert code == 0
    committed = (HARNESS / "data" / f"{name}.rank.tsv").read_text(encoding="utf-8")
    assert out.read_text(encoding="utf-8") == committed
    lines = committed.splitlines()
    assert lines[0] == "rank\tsample" and len(lines) == 151
    assert [line.split("\t")[0] for line in lines[1:]] == [str(n) for n in range(1, 151)]


def test_the_two_sets_share_no_man() -> None:
    def men(name: str) -> set[str]:
        lines = (HARNESS / "data" / f"{name}.rank.tsv").read_text(encoding="utf-8").splitlines()
        return {line.split("\t")[1] for line in lines[1:]}

    assert men("bam-choose").isdisjoint(men("bam-check"))
