"""
Placing yhaplo's, Yleaf's and HaploGrouper's calls on the YFull tree for the `pairs`
analysis (harness/place_calls.py): the rules of the preprint's father-son test, ported
without importing yallhap.

Everything here is made up and small: a tree of a dozen nodes, a SNP table of a dozen
rows in YBrowse's column layout, and tool outputs in each tool's layout. The check
against the preprint's archived calls needs the private SNP table and is not a test of
this repository.
"""

from __future__ import annotations

import ast
import csv
import gzip
import importlib.util
import json
import sys
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)


def _load(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(f"harness_{name}", HARNESS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # dataclasses look the module up while it is made
    # No __pycache__ beside the harness's code: a scored run refuses stray files there
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


pc = _load("place_calls")


def _node(name: str, snps: str, *children: dict) -> dict:
    return {"id": name, "snps": snps, "children": list(children)}


TREE = {
    "id": "",
    "snps": "",
    "children": [
        _node("A00", "AF6/L1284"),
        _node(
            "A0-T",
            "L1085/L1089",
            _node(
                "A1",
                "P305",
                _node(
                    "BT",
                    "M42/Page65.1, M91",
                    _node(
                        "CT",
                        "M168",
                        _node("I", "M170", _node("I-M253", "M253, M9")),
                        _node(
                            "R",
                            "M207, P224",
                            _node("R-M269", "M269/PF6517, L150.1", _node("R-L21", "L21/S145")),
                            _node("R-Z1", "Z1, M9, Z2, Z3/Z3b"),
                        ),
                    ),
                ),
            ),
        ),
    ],
}

COLUMNS = [
    "seqid",
    "source",
    "type",
    "start",
    "end",
    "score",
    "strand",
    "phase",
    "Name",
    "ID",
    "allele_anc",
    "allele_der",
    "YCC_haplogroup",
    "ISOGG_haplogroup",
    "mutation",
    "count_tested",
    "count_derived",
    "ref",
    "comment",
]


def _snp_row(seqid: str, start: object, name: str, anc: str, der: str) -> dict[str, str]:
    row = dict.fromkeys(COLUMNS, "")
    row.update(seqid=seqid, start=str(start), Name=name, allele_anc=anc, allele_der=der)
    return row


SNP_ROWS = [
    _snp_row("hg19ChrY", 100, "M207", "A", "G"),
    _snp_row("hg19ChrY", 200, "M269", "T", "C"),
    _snp_row("hg19ChrY", 200, "PF6517", "T", "C"),  # a synonym at the same site
    _snp_row("hg19ChrY", 300, "L21", "C", "G"),
    _snp_row("hg19ChrY", 400, "M253", "C", "T"),
    _snp_row("hg19ChrY", 500, "M9", "C", "G"),  # listed by two nodes
    _snp_row("chrY", 999, "Z1", "A", "T"),  # a GRCh38 row: the name has no GRCh37 place
    _snp_row("hg19ChrY", 600, "Z1", "A", "T"),  # ...and the first row of a name is kept
    _snp_row("hg19ChrY", 700, "Z2", "A", "AT"),  # not a single base
    _snp_row("hg19ChrY", 800, "Z3", "A", "T"),
    _snp_row("hg19ChrY", 800, "Z3b", "T", "A"),  # the synonyms disagree: the site is out
    _snp_row("hg19ChrY", 900, "M170", "a", "c"),  # lower case is not read
    _snp_row("hg19ChrY", 950, "P224", "C", "C"),  # the same allele twice
    _snp_row("CP086569.1", 960, "M168", "C", "T"),  # another assembly
    _snp_row("hg19ChrY", "x", "M91", "C", "T"),  # no position
    _snp_row("hg19ChrY", 970, "NotInTree", "C", "T"),
]


@pytest.fixture()
def tree_file(tmp_path: Path) -> Path:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    return path


@pytest.fixture()
def table_file(tmp_path: Path) -> Path:
    path = tmp_path / "snps.csv"
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, quoting=csv.QUOTE_ALL)
        writer.writeheader()
        writer.writerows(SNP_ROWS)
    return path


@pytest.fixture()
def placer(tree_file: Path, table_file: Path):
    tree = pc.read_tree(tree_file)
    return pc.Placer(tree, pc.read_positions(table_file, tree))


# --- the tree and the position index ------------------------------------------------------


def test_the_tree_is_read_with_parents_depths_and_snp_names(tree_file: Path) -> None:
    tree = pc.read_tree(tree_file)
    assert tree.parent["R-L21"] == "R-M269" and tree.parent["A00"] == pc.ROOT
    assert tree.parent[pc.ROOT] is None
    assert tree.depth[pc.ROOT] == 0 and tree.depth["A0-T"] == 1 and tree.depth["R-L21"] == 7
    assert tree.by_snp["PF6517"] == {"R-M269"} and tree.by_snp["L150.1"] == {"R-M269"}
    assert tree.by_snp["M9"] == {"I-M253", "R-Z1"}
    assert pc.path_to_root(tree, "I") == ["I", "CT", "BT", "A1", "A0-T", pc.ROOT]


def test_a_tree_with_a_node_twice_or_no_children_is_refused(tmp_path: Path) -> None:
    twice = tmp_path / "twice.json"
    twice.write_text(json.dumps({"id": "", "children": [_node("A", ""), _node("A", "")]}))
    with pytest.raises(pc.PlaceError, match="more than once"):
        pc.read_tree(twice)
    flat = tmp_path / "flat.json"
    flat.write_text(json.dumps({"A": ["B"]}))
    with pytest.raises(pc.PlaceError, match="not a YFull tree"):
        pc.read_tree(flat)


def test_the_position_index_follows_yallhaps_reading_of_the_table(
    tree_file: Path, table_file: Path
) -> None:
    tree = pc.read_tree(tree_file)
    positions = pc.read_positions(table_file, tree)
    assert positions == {
        100: {"R"},
        200: {"R-M269"},
        300: {"R-L21"},
        400: {"I-M253"},
        500: {"I-M253", "R-Z1"},
    }


def test_the_position_index_is_the_one_yallhap_builds(tree_file: Path, table_file: Path) -> None:
    """The port against the code it was ported from, on the made-up table."""
    from yallhap.classifier import HaplogroupClassifier
    from yallhap.snps import SNPDatabase
    from yallhap.tree import Tree

    classifier = HaplogroupClassifier(
        Tree.from_json(tree_file), SNPDatabase.load(table_file), reference="grch37"
    )
    expected: dict[int, set[str]] = {}
    for node, sites in classifier._node_to_snp_info.items():
        for position, _name in sites:
            expected.setdefault(position, set()).add(node)
    tree = pc.read_tree(tree_file)
    assert pc.read_positions(table_file, tree) == expected


def test_the_snp_names_are_the_ones_yallhaps_resolver_reads(tree_file: Path) -> None:
    from yallhap.evaluation import LabelResolver
    from yallhap.tree import Tree

    theirs = LabelResolver(Tree.from_json(tree_file))._by_snp
    assert dict(pc.read_tree(tree_file).by_snp) == theirs


def test_a_table_that_is_not_ybrowses_is_refused(tmp_path: Path, tree_file: Path) -> None:
    table = tmp_path / "other.csv"
    table.write_text("name,grch37_pos\nM269,200\n")
    with pytest.raises(pc.PlaceError, match="seqid"):
        pc.read_positions(table, pc.read_tree(tree_file))


def test_a_table_that_places_no_snp_of_the_tree_is_refused(tmp_path: Path, tree_file: Path) -> None:
    table = tmp_path / "empty.csv"
    table.write_text(",".join(COLUMNS) + "\n")
    with pytest.raises(pc.PlaceError, match="no SNP"):
        pc.read_positions(table, pc.read_tree(tree_file))


# --- the rules ----------------------------------------------------------------------------


def test_a_label_that_is_a_node_is_placed_there(placer) -> None:
    assert placer.place("R-M269") == ("R-M269", "placed")
    assert placer.place("R-M269~") == ("R-M269", "placed")
    assert placer.place(" R-L21* ") == ("R-L21", "placed")


def test_then_by_a_marker_one_node_of_the_named_clade_lists(placer) -> None:
    assert placer.place("R-PF6517") == ("R-M269", "placed")
    assert placer.place("R-S145") == ("R-L21", "placed")
    # M9 is listed under R and under I: the letter chooses
    assert placer.place("R-M9") == ("R-Z1", "placed")
    assert placer.place("I-M9") == ("I-M253", "placed")


def test_a_marker_under_another_letter_is_not_used(placer) -> None:
    """The label says I and the marker is on an R node: the call falls back to the clade
    it names, with a status of its own."""
    assert placer.place("I-M269") == ("I", "clade")


def test_a_joint_clade_is_the_tools_own_answer(placer) -> None:
    assert placer.place("BT-Unknown1") == ("BT", "placed")
    assert placer.place("CT-Unknown1") == ("CT", "placed")


def test_a_label_of_haplogroup_a_goes_to_the_longest_name_the_tree_has(placer) -> None:
    assert placer.place("A0-T-Unknown1") == ("A0-T", "placed")
    assert placer.place("A1b1-Unknown1") == ("A1", "placed")
    assert pc.split_label("A0-T-L1089") == ("A0-T", "L1089")
    assert pc.split_label("A1b1-M118") == ("A1b1", "M118")
    assert pc.split_label("R-M269") == ("R", "M269")


def test_a_label_nothing_places_is_unplaced_and_an_empty_one_is_no_call(placer) -> None:
    assert placer.place("Z-Unknown1") == ("NA", "unplaced")
    assert placer.place("") == ("NA", "no_call")
    assert placer.place("NA", None, "nan") == ("NA", "no_call")


def test_the_first_labels_positions_come_before_the_second_label(placer) -> None:
    # by name the first label is nothing; its position is an R node
    assert placer.place("R-L294.1", "R-M269", positions=[("R-L294.1", 300)]) == (
        "R-L21",
        "placed",
    )
    # without the position the second label is what places the call
    assert placer.place("R-L294.1", "R-M269") == ("R-M269", "placed")
    # a position on a node of another letter does not count
    assert placer.place("I-L294.1", positions=[("I-L294.1", 300)]) == ("I", "clade")
    # a position two nodes list is decided by the letter
    assert placer.place("R-L294.1", positions=[("R-L294.1", 500)]) == ("R-Z1", "placed")


# --- yhaplo -------------------------------------------------------------------------------

YHAPLO_SNPS = (
    "L294            R1b1a2                     300 C->G     L294,S999\n"
    "Z1              R1b                        600 A->T     Z1\n"
)


def test_yhaplos_positions_are_read_as_the_preprint_read_them(tmp_path: Path) -> None:
    """By the first field, and by the whole last field where no first field has it."""
    path = tmp_path / "isogg.snps.unique.2016.01.04.txt"
    path.write_text(YHAPLO_SNPS)
    assert pc.read_yhaplo_positions(path) == {"L294": 300, "L294,S999": 300, "Z1": 600}


def test_a_yhaplo_call_uses_the_position_of_its_marker(placer) -> None:
    where = {"L294": 300}
    assert placer.place_yhaplo("R-L294", "R-M207", where) == ("R-L21", "placed")
    assert placer.place_yhaplo("R-L777", "R-P224", where) == ("R", "placed")
    assert placer.place_yhaplo("R-L777", "R-L778", where) == ("R", "clade")


def test_a_yhaplo_call_at_its_root_is_no_call(placer) -> None:
    assert placer.place_yhaplo("A", "A", {}) == ("NA", "no_call")


def _yhaplo_out(tmp_path: Path, text: str) -> Path:
    folder = tmp_path / "out"
    folder.mkdir()
    (folder / "haplogroups.pairs.txt").write_text(text)
    (folder / "isogg.snps.unique.2016.01.04.txt").write_text(YHAPLO_SNPS)
    return folder


def test_yhaplos_table_is_placed_row_by_row(tmp_path: Path, placer) -> None:
    folder = _yhaplo_out(
        tmp_path,
        "S1  R-L294   R-M207   R1b1a2\nS2  A        A        A\nS3  I-M269   I-M269   I1\n",
    )
    assert pc.yhaplo_rows(folder, placer) == [
        pc.Placed("S1", "R-L294", "R-L21", "placed"),
        pc.Placed("S2", "A", "NA", "no_call"),
        pc.Placed("S3", "I-M269", "I", "clade"),
    ]


@pytest.mark.parametrize(
    "text",
    [
        "S1  R-L294   R-M207   R1b1a2\nS2  A        A",  # cut inside a row
        "S1  R-L294   R-M207\n",  # three fields
        "",
    ],
)
def test_a_cut_or_malformed_yhaplo_table_is_refused(tmp_path: Path, placer, text: str) -> None:
    with pytest.raises(pc.PlaceError):
        pc.yhaplo_rows(_yhaplo_out(tmp_path, text), placer)


def test_yhaplo_needs_its_snp_list_with_the_recorded_checksum(tmp_path: Path, placer) -> None:
    folder = _yhaplo_out(tmp_path, "S1  R-L294   R-M207   R1b1a2\n")
    with pytest.raises(pc.PlaceError, match="sha256"):
        pc.yhaplo_rows(folder, placer, snps_sha256="0" * 64)
    (folder / "isogg.snps.unique.2016.01.04.txt").unlink()
    with pytest.raises(pc.PlaceError, match="isogg.snps.unique"):
        pc.yhaplo_rows(folder, placer)


# --- Yleaf --------------------------------------------------------------------------------

YLEAF_HEADER = (
    "Sample_name\tHg\tHg_marker\tTotal_reads\tValid_markers\tQC-score\tQC-1\tQC-2\tQC-3\n"
)


def _yleaf_line(sample: str, hg: str, marker: str) -> str:
    return f"{sample}\t{hg}\t{marker}\tVCF\t1000\t1.0\t1.0\t1.0\t1.0\n"


def test_a_yleaf_call_is_read_without_its_exclusions(placer) -> None:
    assert pc.yleaf_labels("R-M269*(xR-L21,R-Z9)", "PF6517") == ("R-M269", "R-PF6517")
    assert pc.yleaf_labels("R-L999*", "L21/S145; etc. Z7") == ("R-L999", "R-L21", "R-S145", "R-Z7")
    assert pc.yleaf_labels("NA", "NA") == ("NA",)
    assert pc.yleaf_labels("", "") == ("NA",)
    assert placer.place(*pc.yleaf_labels("R-L999*(xR-Z9)", "S145")) == ("R-L21", "placed")
    assert placer.place(*pc.yleaf_labels("NA", "NA")) == ("NA", "no_call")


def test_yleafs_table_is_placed_row_by_row(tmp_path: Path, placer) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(
        YLEAF_HEADER
        + _yleaf_line("S1", "R-M269*(xR-L21)", "PF6517")
        + _yleaf_line("S2", "NA", "NA")
        + _yleaf_line("S3", "R-L999", "S145")
    )
    assert pc.yleaf_rows(path, placer) == [
        pc.Placed("S1", "R-M269*(xR-L21)", "R-M269", "placed"),
        pc.Placed("S2", "NA", "NA", "no_call"),
        pc.Placed("S3", "R-L999", "R-L21", "placed"),
    ]


@pytest.mark.parametrize(
    "text",
    [
        YLEAF_HEADER + _yleaf_line("S1", "R-M269", "M269")[:-9],  # cut inside a row
        YLEAF_HEADER + "S1\tR-M269\tM269\n",  # a short row
        "Sample\tHaplogroup\n" + "S1\tR-M269\n",  # another header
        "",
    ],
)
def test_a_cut_or_malformed_yleaf_table_is_refused(tmp_path: Path, placer, text: str) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(text)
    with pytest.raises(pc.PlaceError):
        pc.yleaf_rows(path, placer)


# --- HaploGrouper -------------------------------------------------------------------------

HG_TREE = "YRoot\t\nA0-T\tYRoot\nR\tA0-T\nR1\tR\nR1b\tR1\nR1b1\tR1b\nI\tA0-T\nZ\tA0-T\n"
# name, position, derived allele, haplogroup; the two builds list the same rows in one order
HG_LOCI_B37 = (
    "name\tpos\tder\thaplogroup\n"
    "M207\t100\tG\tR\n"
    "M269/PF6517\t200\tC\tR1b\n"
    "L21.2\t300\tG\tR1b1\n"
    "Odd1\t500\tG\tR1b1\n"
    "M253\t400\tT\tI\n"
)
HG_LOCI_B38 = (
    "name\tpos\tder\thaplogroup\n"
    "M207\t1100\tG\tR\n"
    "M269/PF6517\t1200\tC\tR1b\n"
    "L21.2\t1300\tG\tR1b1\n"
    "Odd1\t1500\tG\tR1b1\n"
    "M253\t1400\tT\tI\n"
)
HG_HEADER = (
    "ID\tHaplogroup\tnetScore\tmatchScore\tmismatchScore\tmismatchLoci\tbackMutCnt\t"
    "backMutLoci\tthirdAlleleCnt\tthirdAlleleLoci\totherDiff\tpruning\tallMaxNetScore\t"
    "allMaxScore\n"
)
ALL_SITES = {1100, 1200, 1300, 1400, 1500}


def _hg_line(sample: str, call: str, mismatch: str = "NA", back: str = "NA", third: str = "NA"):
    return f"{sample}\t{call}\t9\t9\t0\t{mismatch}\t0\t{back}\t0\t{third}\t0\tNA\tx\tx\n"


@pytest.fixture()
def hg(tmp_path: Path):
    files = {"tree.txt": HG_TREE, "b37.txt": HG_LOCI_B37, "b38.txt": HG_LOCI_B38}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    return pc.read_haplogrouper_data(
        tmp_path / "tree.txt", tmp_path / "b37.txt", tmp_path / "b38.txt"
    )


def _hg_row(call: str, **loci: str) -> dict[str, str]:
    row = {"ID": "S1", "Haplogroup": call}
    row.update(dict.fromkeys(pc.HAPLOGROUPER_LOCI_COLUMNS, "NA"))
    row.update(loci)
    return row


def test_haplogroupers_files_are_read(hg) -> None:
    assert hg.parent["R1b1"] == "R1b" and "YRoot" not in hg.parent
    assert hg.loci["R1b"] == (("M269/PF6517", 200, 1200, "C"),)


def test_loci_files_that_do_not_list_the_same_rows_are_refused(tmp_path: Path) -> None:
    (tmp_path / "tree.txt").write_text(HG_TREE)
    (tmp_path / "b37.txt").write_text(HG_LOCI_B37)
    (tmp_path / "b38.txt").write_text(HG_LOCI_B38.replace("M253\t1400", "M254\t1400"))
    with pytest.raises(pc.PlaceError, match="same marker"):
        pc.read_haplogrouper_data(tmp_path / "tree.txt", tmp_path / "b37.txt", tmp_path / "b38.txt")
    (tmp_path / "b38.txt").write_text(HG_LOCI_B38.rsplit("M253", 1)[0])
    with pytest.raises(pc.PlaceError, match="rows"):
        pc.read_haplogrouper_data(tmp_path / "tree.txt", tmp_path / "b37.txt", tmp_path / "b38.txt")


def test_a_call_goes_to_the_deepest_node_its_derived_markers_reach(placer, hg) -> None:
    """R1b1's marker L21.2 is YFull's L21 once the suffix is dropped; Odd1 is found by
    its GRCh37 position, which R-Z1 and I-M253 both list and the letter R decides. L21
    and Z1 are not on one line of descent, so the haplogroup places nothing and its
    parent R1b does."""
    assert pc.place_haplogrouper(placer, hg, _hg_row("R1b1"), "b38", ALL_SITES) == (
        "R-M269",
        "placed",
        1,
    )
    # without the odd marker in the file, R1b1 itself is placed
    assert pc.place_haplogrouper(placer, hg, _hg_row("R1b1"), "b38", ALL_SITES - {1500}) == (
        "R-L21",
        "placed",
        0,
    )


def test_a_marker_the_man_does_not_carry_as_derived_is_left_out(placer, hg) -> None:
    row = _hg_row("R1b1", thirdAlleleLoci="N[R1b1]A1500G")
    assert pc.place_haplogrouper(placer, hg, row, "b38", ALL_SITES) == ("R-L21", "placed", 0)
    row = _hg_row("R1b1", mismatchLoci="N[R1b1]A1500G:N[R1b1]C1300G")
    assert pc.place_haplogrouper(placer, hg, row, "b38", ALL_SITES) == ("R-M269", "placed", 1)
    row = _hg_row("R1b1", backMutLoci="N[R1b1]A1500G:N[R1b1]C1300G:N[R1b]T1200C")
    assert pc.place_haplogrouper(placer, hg, row, "b38", ALL_SITES) == ("R", "placed", 3)
    # another allele at the position is not the derived allele that was left out
    row = _hg_row("R1b1", mismatchLoci="N[R1b1]A1500T")
    assert pc.place_haplogrouper(placer, hg, row, "b38", ALL_SITES)[0] == "R-M269"


def test_positions_are_taken_in_the_build_of_the_run(placer, hg) -> None:
    sites37 = {100, 200, 300, 400}
    assert pc.place_haplogrouper(placer, hg, _hg_row("R1b1"), "b37", sites37) == (
        "R-L21",
        "placed",
        0,
    )
    assert pc.place_haplogrouper(placer, hg, _hg_row("R1b1"), "b38", sites37) == (
        "R",
        "clade",
        5,
    )


def test_haplogroupers_root_is_no_call_and_a_call_with_no_marker_falls_back(placer, hg) -> None:
    assert pc.place_haplogrouper(placer, hg, _hg_row("YRoot"), "b38", ALL_SITES) == (
        "NA",
        "no_call",
        0,
    )
    assert pc.place_haplogrouper(placer, hg, _hg_row("Z"), "b38", ALL_SITES) == (
        "NA",
        "unplaced",
        2,
    )
    assert pc.place_haplogrouper(placer, hg, _hg_row("I"), "b38", set()) == ("I", "clade", 2)
    assert pc.place_haplogrouper(placer, hg, _hg_row("A0-T"), "b38", set()) == (
        "A0-T",
        "placed",
        1,
    )


def test_haplogroupers_table_is_placed_row_by_row(tmp_path: Path, placer, hg) -> None:
    path = tmp_path / "out.txt"
    path.write_text(
        HG_HEADER
        + _hg_line("S1", "R1b1", third="N[R1b1]A1500G")
        + _hg_line("S2", "YRoot")
        + _hg_line("S3", "I")
    )
    assert pc.haplogrouper_rows(path, placer, hg, "b38", ALL_SITES) == [
        pc.Placed("S1", "R1b1", "R-L21", "placed"),
        pc.Placed("S2", "YRoot", "NA", "no_call"),
        pc.Placed("S3", "I", "I-M253", "placed"),
    ]


@pytest.mark.parametrize(
    "text",
    [
        HG_HEADER + _hg_line("S1", "R1b1")[:-6],  # cut inside a row
        HG_HEADER + "S1\tR1b1\n",  # a short row
        HG_HEADER.replace("thirdAlleleLoci", "third") + _hg_line("S1", "R1b1"),
        HG_HEADER + _hg_line("S1", ""),
        "",
    ],
)
def test_a_cut_or_malformed_haplogrouper_table_is_refused(
    tmp_path: Path, placer, hg, text: str
) -> None:
    path = tmp_path / "out.txt"
    path.write_text(text)
    with pytest.raises(pc.PlaceError):
        pc.haplogrouper_rows(path, placer, hg, "b38", ALL_SITES)


def test_the_positions_of_a_vcf_are_read_from_plain_and_compressed_text(tmp_path: Path) -> None:
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\nchrY\t1100\t.\nchrY\t1200\t.\nchrY\t1200\t.\n"
    plain, packed = tmp_path / "x.vcf", tmp_path / "x.vcf.gz"
    plain.write_text(text)
    with gzip.open(packed, "wt") as handle:
        handle.write(text)
    assert pc.read_sites(plain) == {1100, 1200} == pc.read_sites(packed)
    plain.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\n")
    with pytest.raises(pc.PlaceError, match="no record"):
        pc.read_sites(plain)
    plain.write_text("#CHROM\tPOS\nchrY\tx\n")
    with pytest.raises(pc.PlaceError, match="line 2"):
        pc.read_sites(plain)


# --- the table the wrappers write ---------------------------------------------------------


def test_the_table_has_a_header_a_row_a_man_and_a_count_at_the_end(tmp_path: Path) -> None:
    out = tmp_path / "placed.tsv"
    rows = [pc.Placed("S1", "R1b1", "R-L21", "placed"), pc.Placed("S2", "A", "NA", "no_call")]
    pc.write_table(rows, ("S2", "S1"), out)
    assert out.read_text() == (
        "sample\traw\tnode\tstatus\nS1\tR1b1\tR-L21\tplaced\nS2\tA\tNA\tno_call\n#rows\t2\n"
    )


def test_the_table_is_not_written_unless_the_men_are_the_sample_list(tmp_path: Path) -> None:
    out = tmp_path / "placed.tsv"
    rows = [pc.Placed("S1", "R1b1", "R-L21", "placed")]
    with pytest.raises(pc.PlaceError, match="1 missing, 0 repeated, 0 not in the list"):
        pc.write_table(rows, ("S1", "S2"), out)
    with pytest.raises(pc.PlaceError, match="0 missing, 1 repeated, 0 not in the list"):
        pc.write_table(rows * 2, ("S1",), out)
    with pytest.raises(pc.PlaceError, match="0 missing, 0 repeated, 1 not in the list"):
        pc.write_table(rows, (), out)
    assert not out.exists()


def test_a_value_with_a_tab_or_a_line_break_is_refused(tmp_path: Path) -> None:
    out = tmp_path / "placed.tsv"
    with pytest.raises(pc.PlaceError, match="tab or a line break"):
        pc.write_table([pc.Placed("S1", "R\t1", "R", "placed")], ("S1",), out)


def test_an_existing_table_is_not_overwritten(tmp_path: Path) -> None:
    out = tmp_path / "placed.tsv"
    out.write_text("kept\n")
    with pytest.raises(pc.PlaceError, match="exists"):
        pc.write_table([pc.Placed("S1", "R", "R", "placed")], ("S1",), out)
    assert out.read_text() == "kept\n"


# --- the command --------------------------------------------------------------------------


def _samples(tmp_path: Path, names: list[str]) -> Path:
    path = tmp_path / "samples"
    path.write_text("".join(f"{name}\n" for name in names))
    return path


def test_the_yhaplo_command_writes_the_table(
    tmp_path: Path, tree_file: Path, table_file: Path
) -> None:
    folder = _yhaplo_out(tmp_path, "S1  R-L294   R-M207   R1b1a2\nS2  A        A        A\n")
    out = folder / "placed.tsv"
    code = pc.main(
        ["yhaplo", "--tree", str(tree_file), "--snps-grch37", str(table_file)]
        + ["--samples", str(_samples(tmp_path, ["S1", "S2"])), "--out", str(out)]
        + ["--yhaplo-out", str(folder)]
    )
    assert code == 0
    assert out.read_text().splitlines()[1:] == [
        "S1\tR-L294\tR-L21\tplaced",
        "S2\tA\tNA\tno_call",
        "#rows\t2",
    ]


def test_the_yleaf_command_fails_on_a_short_output(
    tmp_path: Path, tree_file: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Yleaf exits 0 with men missing when the open-file limit is too low."""
    path = tmp_path / "hg_prediction.hg"
    path.write_text(YLEAF_HEADER + _yleaf_line("S1", "R-M269", "M269"))
    out = tmp_path / "placed.tsv"
    code = pc.main(
        ["yleaf", "--tree", str(tree_file), "--samples", str(_samples(tmp_path, ["S1", "S2"]))]
        + ["--out", str(out), "--yleaf-table", str(path)]
    )
    assert code == 1 and not out.exists()
    assert "1 missing" in capsys.readouterr().err


def test_the_haplogrouper_command_writes_the_table(
    tmp_path: Path, tree_file: Path, table_file: Path
) -> None:
    files = {"hgtree.txt": HG_TREE, "b37.txt": HG_LOCI_B37, "b38.txt": HG_LOCI_B38}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    (tmp_path / "out.txt").write_text(HG_HEADER + _hg_line("S1", "R1b1"))
    vcf = tmp_path / "in.vcf"
    vcf.write_text("#CHROM\tPOS\n" + "".join(f"chrY\t{p}\n" for p in sorted(ALL_SITES)))
    out = tmp_path / "placed.tsv"
    code = pc.main(
        ["haplogrouper", "--tree", str(tree_file), "--snps-grch37", str(table_file)]
        + ["--samples", str(_samples(tmp_path, ["S1"])), "--out", str(out)]
        + ["--haplogrouper-table", str(tmp_path / "out.txt"), "--vcf", str(vcf)]
        + ["--build", "b38", "--haplogrouper-tree", str(tmp_path / "hgtree.txt")]
        + ["--loci-b37", str(tmp_path / "b37.txt"), "--loci-b38", str(tmp_path / "b38.txt")]
    )
    assert code == 0
    assert out.read_text().splitlines()[1:] == ["S1\tR1b1\tR-M269\tplaced", "#rows\t1"]


def test_a_placed_node_is_one_harness_mapping_places_at_itself(tree_file: Path, placer) -> None:
    """`hk` places the table's node names with harness/mapping.py: each must come back."""
    mapping = _load("mapping")
    _parent, node_of = mapping.yfull(tree_file)
    for label in ("R-M269", "R-PF6517", "BT-Unknown1", "A1b1-Unknown1", "I-M269"):
        node, status = placer.place(label)
        assert status in ("placed", "clade") and node_of(node) == node
    assert node_of(pc.NO_NODE) is None


def test_the_module_imports_the_standard_library_only() -> None:
    """Nothing here may import yallhap, the tool under test, or anything to install."""
    tree = ast.parse((HARNESS / "place_calls.py").read_text())
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported |= {alias.name.split(".")[0] for alias in node.names}
        elif isinstance(node, ast.ImportFrom):
            assert node.level == 0 and node.module
            imported.add(node.module.split(".")[0])
    assert imported and imported <= sys.stdlib_module_names
