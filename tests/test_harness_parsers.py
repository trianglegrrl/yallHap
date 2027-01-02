"""
The harness's parsers (harness/parsers.py) and its tree mapping (harness/mapping.py).

`hk` calls a parser with a tool's output and scores what it returns, so a parser that
accepts a cut file would turn a failed run into a result. Each parser has fixtures cut
inside a row and at the end of a row. The outputs are in tests/fixtures/harness: the
yallHap rows follow docs/output.md, the yhaplo rows are as yhaplo 2.1.18 wrote them for
1000 Genomes men, and the HaploGrouper rows are made up around the two columns read.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import sys
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

FIXTURES = Path(__file__).parent / "fixtures" / "harness"
MINITREE = Path(__file__).parent / "fixtures" / "minitree" / "tree.json"
FOUR = ("S1", "S2", "S3", "S4")
YHAPLO_FOUR = ("HG02982", "NA19919", "NA12003", "HG00429")


def _load(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(f"harness_{name}", HARNESS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside the harness's code: a scored run refuses stray files there
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


parsers = _load("parsers")
mapping = _load("mapping")


# --- yallHap ----------------------------------------------------------------------------


def test_yallhap_rows() -> None:
    rows = parsers.read_yallhap(FIXTURES / "yallhap_batch.tsv")
    assert rows == [
        ("S1", "call", "R-L21"),
        ("S2", "call", "I-DF29"),
        ("S3", "no-call", None),
        ("S4", "no-call", None),
    ]


def test_yallhap_header_is_the_one_the_package_writes() -> None:
    """The parser's copy of the header must follow yallhap.cli_batch.BATCH_COLUMNS."""
    from yallhap.cli_batch import BATCH_COLUMNS

    assert list(parsers.YALLHAP_COLUMNS) == BATCH_COLUMNS


@pytest.mark.parametrize("name", ["yallhap_batch_cut.tsv", "yallhap_batch_error.tsv"])
def test_yallhap_refuses_a_cut_file_and_a_failed_input(name: str) -> None:
    with pytest.raises(parsers.OutputError):
        parsers.read_yallhap(FIXTURES / name)


def test_yallhap_cut_at_the_end_of_a_row_is_caught_by_the_sample_list() -> None:
    rows = parsers.read_yallhap(FIXTURES / "yallhap_batch_short.tsv")
    assert len(rows) == 3
    with pytest.raises(parsers.OutputError, match="1 missing"):
        parsers.complete(rows, FOUR)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("input\tstatus", "file\tstatus"),  # another header
        ("S1\tR-L21\tok", "S1\tNA\tok"),  # a call without a haplogroup
        ("S3\tNA\tlow_evidence", "S3\tR-L21\tlow_evidence"),  # a haplogroup without a call
        ("\tok\tS2", "\tfine\tS2"),  # a status the documentation does not list
        ("\tok\tS1\t", "\tok\t\t"),  # no sample
    ],
)
def test_yallhap_refuses_rows_that_contradict_themselves(
    tmp_path: Path, old: str, new: str
) -> None:
    text = (FIXTURES / "yallhap_batch.tsv").read_text()
    assert old in text
    changed = tmp_path / "out.tsv"
    changed.write_text(text.replace(old, new, 1))
    with pytest.raises(parsers.OutputError):
        parsers.read_yallhap(changed)


def test_yallhap_names_the_failed_input() -> None:
    with pytest.raises(parsers.OutputError, match="error for an input file"):
        parsers.read_yallhap(FIXTURES / "yallhap_batch_error.tsv")


def test_yallhap_refuses_a_file_cut_just_before_its_last_line_break(tmp_path: Path) -> None:
    """Every row has all its columns; only the missing line break shows the cut."""
    text = (FIXTURES / "yallhap_batch.tsv").read_text()
    cut = tmp_path / "out.tsv"
    cut.write_text(text.removesuffix("\n"))
    with pytest.raises(parsers.OutputError, match="last line"):
        parsers.read_yallhap(cut)


def test_yallhap_refuses_a_row_with_a_column_missing(tmp_path: Path) -> None:
    lines = (FIXTURES / "yallhap_batch.tsv").read_text().splitlines()
    lines[2] = lines[2].rsplit("\t", 1)[0]
    short = tmp_path / "out.tsv"
    short.write_text("\n".join(lines) + "\n")
    with pytest.raises(parsers.OutputError, match="line 3: 16 columns"):
        parsers.read_yallhap(short)


def test_yallhap_refuses_an_empty_file(tmp_path: Path) -> None:
    empty = tmp_path / "out.tsv"
    empty.write_text("")
    with pytest.raises(parsers.OutputError):
        parsers.read_yallhap(empty)


# --- yhaplo -----------------------------------------------------------------------------


def test_yhaplo_rows_and_the_root_call() -> None:
    """A call of plain `A` is the root of yhaplo's tree: no branch was reached."""
    rows = parsers.read_yhaplo(FIXTURES / "yhaplo_out")
    assert rows == [
        ("HG02982", "call", "A0-V153"),
        ("NA19919", "call", "E-CTS8030"),
        ("NA12003", "call", "I-Z79"),
        ("HG00429", "no-call", None),
    ]
    assert parsers.complete(rows, YHAPLO_FOUR) == rows


def test_yhaplo_refuses_a_file_cut_inside_a_row() -> None:
    with pytest.raises(parsers.OutputError):
        parsers.read_yhaplo(FIXTURES / "yhaplo_cut")


def test_yhaplo_cut_at_the_end_of_a_row_is_caught_by_the_sample_list(tmp_path: Path) -> None:
    """yhaplo's output has no header and no footer: only the count shows a short file."""
    whole = (FIXTURES / "yhaplo_out" / "haplogroups.pilot.txt").read_text().splitlines(True)
    (tmp_path / "haplogroups.pilot.txt").write_text("".join(whole[:2]))
    rows = parsers.read_yhaplo(tmp_path)
    assert len(rows) == 2
    with pytest.raises(parsers.OutputError, match="2 missing"):
        parsers.complete(rows, YHAPLO_FOUR)


@pytest.mark.parametrize("row", ["S1  R-L21  R-L21", "S1  R-L21  R-L21  R1b  extra"])
def test_yhaplo_refuses_a_row_that_does_not_have_four_fields(tmp_path: Path, row: str) -> None:
    (tmp_path / "haplogroups.pilot.txt").write_text(f"{row}\n")
    with pytest.raises(parsers.OutputError, match="line 1"):
        parsers.read_yhaplo(tmp_path)


def test_yhaplo_refuses_a_file_cut_just_before_its_last_line_break(tmp_path: Path) -> None:
    (tmp_path / "haplogroups.pilot.txt").write_text("S1  R-L21  R-L21  R1b1a2a1a2c")
    with pytest.raises(parsers.OutputError, match="last line"):
        parsers.read_yhaplo(tmp_path)


def test_yhaplo_needs_exactly_one_haplogroups_file(tmp_path: Path) -> None:
    with pytest.raises(parsers.OutputError, match="2 files"):
        parsers.read_yhaplo(FIXTURES / "yhaplo_two")
    with pytest.raises(parsers.OutputError, match="0 files"):
        parsers.read_yhaplo(tmp_path)


def test_yhaplo_refuses_an_empty_file(tmp_path: Path) -> None:
    (tmp_path / "haplogroups.pilot.txt").write_text("")
    with pytest.raises(parsers.OutputError):
        parsers.read_yhaplo(tmp_path)


# --- HaploGrouper -----------------------------------------------------------------------


def test_haplogrouper_rows_and_the_root_call() -> None:
    rows = parsers.read_haplogrouper(FIXTURES / "haplogrouper.txt")
    assert rows == [
        ("S1", "call", "R1b1a1b1a1a2c1a"),
        ("S2", "call", "I1a"),
        ("S3", "no-call", None),
        ("S4", "call", "E1b1a1a1"),
    ]


@pytest.mark.parametrize("name", ["haplogrouper_cut.txt", "haplogrouper_no_column.txt"])
def test_haplogrouper_refuses_a_cut_file_and_a_missing_column(name: str) -> None:
    with pytest.raises(parsers.OutputError):
        parsers.read_haplogrouper(FIXTURES / name)


def test_haplogrouper_refuses_a_row_with_a_column_missing(tmp_path: Path) -> None:
    out = tmp_path / "out.txt"
    out.write_text("ID\tHaplogroup\tmismatchLoci\nS1\tI1a\t\nS2\tI1a\n")
    with pytest.raises(parsers.OutputError, match="line 3: 2 columns"):
        parsers.read_haplogrouper(out)


def test_haplogrouper_refuses_a_file_cut_just_before_its_last_line_break(tmp_path: Path) -> None:
    out = tmp_path / "out.txt"
    out.write_text("ID\tHaplogroup\nS1\tI1a")
    with pytest.raises(parsers.OutputError, match="last line"):
        parsers.read_haplogrouper(out)


def test_haplogrouper_columns_are_found_by_name(tmp_path: Path) -> None:
    out = tmp_path / "out.txt"
    out.write_text("extra\tHaplogroup\tID\nx\tI1a\tS2\n")
    assert parsers.read_haplogrouper(out) == [("S2", "call", "I1a")]


def test_haplogrouper_refuses_a_row_without_a_haplogroup(tmp_path: Path) -> None:
    out = tmp_path / "out.txt"
    out.write_text("ID\tHaplogroup\nS1\t\n")
    with pytest.raises(parsers.OutputError):
        parsers.read_haplogrouper(out)


# --- the sample list --------------------------------------------------------------------


def test_complete_names_what_is_wrong_by_count_only() -> None:
    """An id that is not declared may be another person's: it is counted, not quoted."""
    rows = [("S1", "call", "X"), ("S1", "call", "X"), ("OTHER", "no-call", None)]
    with pytest.raises(parsers.OutputError) as caught:
        parsers.complete(rows, FOUR)
    message = str(caught.value)
    assert "3 missing" in message and "1 repeated" in message and "1 not in the list" in message
    assert "OTHER" not in message


def test_the_declared_parsers_check_against_the_pilots_sample_list(tmp_path: Path) -> None:
    """The functions bench.toml names refuse an output that lacks a declared man."""
    samples = (HARNESS / "data" / "pilot.samples").read_text().split()
    assert parsers.expected_samples() == tuple(samples)

    folder = tmp_path / "out"
    folder.mkdir()
    lines = [f"{name}  R-L21  R-L21  R1b1a2a1a2c\n" for name in samples]
    (folder / "haplogroups.pilot.txt").write_text("".join(lines))
    assert len(parsers.parse_yhaplo(folder)) == 100

    (folder / "haplogroups.pilot.txt").write_text("".join(lines[:-1]))
    with pytest.raises(parsers.OutputError, match="1 missing"):
        parsers.parse_yhaplo(folder)

    for parse, name in (
        (parsers.parse_yallhap, "yallhap_batch.tsv"),
        (parsers.parse_haplogrouper, "haplogrouper.txt"),
    ):
        with pytest.raises(parsers.OutputError, match="100 missing"):
            parse(FIXTURES / name)
    shutil.copytree(FIXTURES / "yhaplo_out", tmp_path / "copy")
    with pytest.raises(parsers.OutputError, match="100 missing"):
        parsers.parse_yhaplo(tmp_path / "copy")


def test_parsers_do_not_change_the_output(tmp_path: Path) -> None:
    source = FIXTURES / "yallhap_batch.tsv"
    copy = tmp_path / "out.tsv"
    shutil.copy(source, copy)
    parsers.read_yallhap(copy)
    assert copy.read_bytes() == source.read_bytes()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out.tsv"]


# --- the mapping ------------------------------------------------------------------------


def test_mapping_returns_what_hk_asks_for() -> None:
    parent, node_of = mapping.yfull(MINITREE)
    assert parent["A00"] == mapping.ROOT and parent["I-DF29"] == "I-L121"
    assert mapping.ROOT not in parent
    assert callable(node_of)


def test_a_call_is_placed_by_node_name_first() -> None:
    _, node_of = mapping.yfull(MINITREE)
    assert node_of("I-DF29") == "I-DF29"
    assert node_of("F3") == "F3"
    assert node_of("E*") == "E*"
    assert node_of(" I-L121 ") == "I-L121"


def test_then_by_a_snp_that_one_node_lists() -> None:
    """S438 is a synonym of DF29 on I-DF29; PF1938 is on E-P147."""
    _, node_of = mapping.yfull(MINITREE)
    assert node_of("I-S438") == "I-DF29"
    assert node_of("E-PF1938") == "E-P147"


def test_the_snp_is_what_follows_the_last_hyphen() -> None:
    """A0-T is a node, and L985 is a SNP of A1 below it."""
    _, node_of = mapping.yfull(MINITREE)
    assert node_of("A0-T-L985") == "A1"


def test_a_snp_under_another_clade_than_the_name_says_is_not_placed() -> None:
    _, node_of = mapping.yfull(MINITREE)
    assert node_of("E-S438") is None  # S438 is under I, and the tree has a node E
    assert node_of("IJ-S438") == "I-DF29"  # I-DF29 is below IJ


def test_names_the_tree_cannot_place() -> None:
    _, node_of = mapping.yfull(MINITREE)
    for name in ("R1b1a1b1a1a2c1a", "I-NOSUCHSNP", "", "-", "I-", "NA", "S438"):
        assert node_of(name) is None, name


def _tree(tmp_path: Path, root: dict) -> Path:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(root))
    return path


def test_a_snp_on_two_nodes_is_not_placed(tmp_path: Path) -> None:
    tree = {
        "id": "",
        "snps": "",
        "children": [
            {"id": "A", "snps": "M1, M9/P9", "children": []},
            {"id": "B", "snps": "M2, P9", "children": []},
        ],
    }
    parent, node_of = mapping.yfull(_tree(tmp_path, tree))
    assert parent == {"A": mapping.ROOT, "B": mapping.ROOT}
    assert node_of("A-M1") == "A"
    assert node_of("A-M9") == "A"
    assert node_of("A-P9") is None


def test_a_tree_with_a_repeated_node_name_is_refused(tmp_path: Path) -> None:
    tree = {
        "id": "",
        "snps": "",
        "children": [{"id": "A", "snps": ""}, {"id": "A", "snps": ""}],
    }
    with pytest.raises(ValueError, match="more than once"):
        mapping.yfull(_tree(tmp_path, tree))


def test_a_file_that_is_not_a_tree_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="children"):
        mapping.yfull(_tree(tmp_path, {"A": ["B"]}))


def test_a_deep_tree_is_read(tmp_path: Path) -> None:
    """400 levels: as deep as the json module reads on Python 3.11, whose limit is 1,000
    nested calls and which spends two on each level (the node and its list of children)."""
    node: dict = {"id": "N400", "snps": "S400"}
    for depth in range(399, 0, -1):
        node = {"id": f"N{depth}", "snps": f"S{depth}", "children": [node]}
    parent, node_of = mapping.yfull(_tree(tmp_path, {"id": "", "snps": "", "children": [node]}))
    assert len(parent) == 400
    assert node_of("N1-S400") == "N400"


def test_the_mapping_is_what_hk_scores_with() -> None:
    """Both modules are named in bench.toml the way `hk` imports them."""
    import tomllib

    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    scoring = bench["analysis"]["pilot"]["scoring_trees"]
    trees = {tree["id"]: tree for tree in bench["tree"]}
    assert [trees[name]["mapping"] for name in scoring] == ["harness.mapping:yfull"]
    declared = {tool["id"]: tool["parser"] for tool in bench["tool"]}
    assert declared == {
        "yallhap": "harness.parsers:parse_yallhap",
        "yhaplo": "harness.parsers:parse_yhaplo",
        "haplogrouper": "harness.parsers:parse_haplogrouper",
        "yallhap-bam": "harness.parsers:parse_yallhap_files",
        "yallhap-pairs": "harness.pairs_parsers:parse_yallhap",
        "yhaplo-pairs": "harness.pairs_parsers:parse_yhaplo",
        "haplogrouper-pairs": "harness.pairs_parsers:parse_haplogrouper",
        "yleaf": "harness.pairs_parsers:parse_yleaf",
        "yallhap-modern": "harness.modern_parsers:parse_yallhap",
        "yhaplo-modern": "harness.modern_parsers:parse_yhaplo",
        "haplogrouper-modern": "harness.modern_parsers:parse_haplogrouper",
        "yleaf-modern": "harness.modern_parsers:parse_yleaf",
    }


# --- yallHap on one BAM per man ---------------------------------------------------------


def _per_file(
    tmp_path: Path, names: tuple[str, ...] = ("HG1", "HG1-t50", "HG2", "HG2-t50")
) -> Path:
    """The batch fixture as if each row were a BAM: `input` is a path, `sample` is the SM."""
    header, *rows = (FIXTURES / "yallhap_batch.tsv").read_text().splitlines()
    assert len(rows) == len(names)
    lines = [header]
    for row, name in zip(rows, names, strict=True):
        _input, *rest = row.split("\t")
        lines.append("\t".join([f"/data/in/{name}.chrY.bam", *rest]))
    out = tmp_path / "bams.tsv"
    out.write_text("\n".join(lines) + "\n")
    return out


def test_a_bam_row_is_named_by_its_file_not_by_its_read_group(tmp_path: Path) -> None:
    """A thinned copy keeps its man's SM, so the file name is the id."""
    assert parsers.parse_yallhap_files(_per_file(tmp_path)) == [
        ("HG1", "call", "R-L21"),
        ("HG1-t50", "call", "I-DF29"),
        ("HG2", "no-call", None),
        ("HG2-t50", "no-call", None),
    ]


def test_two_bam_rows_of_one_name_are_refused(tmp_path: Path) -> None:
    with pytest.raises(parsers.OutputError, match="1 file name is repeated"):
        parsers.parse_yallhap_files(_per_file(tmp_path, ("HG1", "HG1", "HG2", "HG3")))


@pytest.mark.parametrize("bad", ["", "/data/in/", "/data/in/.chrY.bam"])
def test_a_bam_row_without_a_file_name_is_refused(tmp_path: Path, bad: str) -> None:
    text = _per_file(tmp_path).read_text().replace("/data/in/HG2.chrY.bam", bad, 1)
    changed = tmp_path / "changed.tsv"
    changed.write_text(text)
    with pytest.raises(parsers.OutputError, match="line 4: no file name"):
        parsers.parse_yallhap_files(changed)


def test_a_cut_bam_table_is_refused_as_any_yallhap_table_is(tmp_path: Path) -> None:
    cut = tmp_path / "cut.tsv"
    cut.write_text(_per_file(tmp_path).read_text().removesuffix("\n"))
    with pytest.raises(parsers.OutputError, match="last line"):
        parsers.parse_yallhap_files(cut)
