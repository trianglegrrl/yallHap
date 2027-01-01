"""
The parsers of the `pairs` analysis (harness/pairs_parsers.py).

yhaplo, Yleaf and HaploGrouper are placed on the YFull tree man by man by
harness/place_calls.py, which their wrappers run; it leaves `placed.tsv` beside the
tool's own output. A parser here reads both: the table must be whole, must be of the men
of harness/data/pairs.samples, and must hold the calls the tool's own output holds, so a
table left by another run is not scored. `hk` cuts every file of an output in half to see
that the parser refuses it; the fixtures here are cut inside a row and at the end of one.

All outputs are made up, in each tool's layout.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from collections.abc import Sequence
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

MINITREE = Path(__file__).parent / "fixtures" / "minitree" / "tree.json"


def _load(name: str) -> ModuleType:
    """A module of harness/, loaded as `hk` loads it: by its dotted name, with the
    repository on the path, so that one module of the harness can import another."""
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.path.insert(0, str(REPO))
    try:
        return importlib.import_module(f"harness.{name}")
    finally:
        sys.path.remove(str(REPO))
        sys.dont_write_bytecode = written


pp = _load("pairs_parsers")
place_calls = _load("place_calls")
OutputError = _load("parsers").OutputError

THREE = ("S1", "S2", "S3")
HEADER = "sample\traw\tnode\tstatus\n"


def _table(rows: Sequence[str], count: int | None = None) -> str:
    return (
        HEADER
        + "".join(f"{row}\n" for row in rows)
        + f"#rows\t{len(rows) if count is None else count}\n"
    )


# --- the table ----------------------------------------------------------------------------


def test_the_table_is_read_row_by_row(tmp_path: Path) -> None:
    path = tmp_path / "placed.tsv"
    path.write_text(
        _table(
            [
                "S1\tR-L294\tR-L21\tplaced",
                "S2\tA\tNA\tno_call",
                "S3\tI-M269\tI\tclade",
                "S4\tZ-M1\tNA\tunplaced",
            ]
        )
    )
    assert pp.read_placed(path) == [
        ("S1", "R-L294", "R-L21", "placed"),
        ("S2", "A", "NA", "no_call"),
        ("S3", "I-M269", "I", "clade"),
        ("S4", "Z-M1", "NA", "unplaced"),
    ]


def test_the_parser_reads_the_layout_the_placement_writes(tmp_path: Path) -> None:
    path = tmp_path / "placed.tsv"
    rows = [
        place_calls.Placed("S1", "R1b1", "R-L21", "placed"),
        place_calls.Placed("S2", "YRoot", "NA", "no_call"),
    ]
    place_calls.write_table(rows, ("S1", "S2"), path)
    assert pp.read_placed(path) == [tuple(row) for row in rows]
    assert place_calls.TABLE_HEADER == pp.TABLE_HEADER and place_calls.TABLE_END == pp.TABLE_END
    assert set(place_calls.STATUSES) == set(pp.CALL_OF_STATUS) | {pp.NO_CALL}


@pytest.mark.parametrize(
    "text",
    [
        "",
        _table(["S1\tR-L294\tR-L21\tplaced"])[:-1],  # cut just before the last line break
        _table(["S1\tR-L294\tR-L21\tplaced", "S2\tA\tNA\tno_call"])[:45],  # inside a row
        HEADER + "S1\tR-L294\tR-L21\tplaced\n",  # cut at the end of a row: no count
        _table(["S1\tR-L294\tR-L21\tplaced"], count=2),  # a row is missing
        "#rows\t0\n",  # no header
        HEADER + "#rows\tx\n",
        HEADER + "#rows\t0\n",  # no man at all
        "sample\traw\tnode\n#rows\t0\n",
        _table(["S1\tR-L294\tR-L21"]),  # a short row
        _table(["S1\tR-L294\tR-L21\tplaced\textra"]),
        _table(["S1\tR-L294\tR-L21\tsomewhere"]),  # a status that is not one of the four
        _table(["S1\tR-L294\tNA\tplaced"]),  # placed nowhere
        _table(["S1\tR-L294\tR-L21\tunplaced"]),  # not placed, yet at a node
        _table(["S1\tR-L294\tR-L21\tno_call"]),
        _table(["S1\t\tR-L21\tplaced"]),  # an empty field
        _table(["\tR-L294\tR-L21\tplaced"]),
        _table(["S1\tR-L294\tR-L21\tplaced", "#rows\t1", "S2\tA\tNA\tno_call"], count=3),
    ],
)
def test_a_cut_or_malformed_table_is_refused(tmp_path: Path, text: str) -> None:
    path = tmp_path / "placed.tsv"
    path.write_text(text)
    with pytest.raises(OutputError):
        pp.read_placed(path)


def test_a_missing_table_is_refused(tmp_path: Path) -> None:
    with pytest.raises(OutputError):
        pp.read_placed(tmp_path / "placed.tsv")


def test_each_status_becomes_what_hk_scores() -> None:
    """A call the preprint could place only at a major haplogroup, or not at all, goes to
    `hk` as a call its mapping cannot place, never as a call at that haplogroup."""
    placed = [
        ("S1", "R-L294", "R-L21", "placed"),
        ("S2", "A", "NA", "no_call"),
        ("S3", "I-M269", "I", "clade"),
        ("S4", "Z-M1", "NA", "unplaced"),
    ]
    assert pp.rows_for_hk(placed) == [
        ("S1", "call", "R-L21"),
        ("S2", "no-call", None),
        ("S3", "call", pp.CLADE_ONLY),
        ("S4", "call", pp.NOT_PLACED),
    ]


def test_the_two_marks_are_names_the_mapping_cannot_place() -> None:
    mapping = _load("mapping")
    parent, by_snp = mapping.read_tree(MINITREE)
    for mark in (pp.CLADE_ONLY, pp.NOT_PLACED):
        assert "-" not in mark and "\t" not in mark and len(mark.splitlines()) == 1
        assert mapping.place(mark, parent, by_snp) is None
    # the danger the marks avoid: a name with a hyphen is placed by the SNP after it
    snp, node = next((snp, node) for snp, node in by_snp.items() if node)
    assert mapping.place(f"unplaced:X-{snp}", parent, by_snp) == node


def test_the_marks_are_not_nodes_of_a_tree_that_has_them(tmp_path: Path) -> None:
    """Should YFull ever name a node like a mark, the mapping would place it: the test of
    the marks against the real tree is the one above, on the tree the tests have."""
    tree = tmp_path / "tree.json"
    tree.write_text(json.dumps({"id": "", "children": [{"id": pp.CLADE_ONLY, "children": []}]}))
    mapping = _load("mapping")
    parent, by_snp = mapping.read_tree(tree)
    assert mapping.place(pp.CLADE_ONLY, parent, by_snp) == pp.CLADE_ONLY


# --- the table against the tool's own output -----------------------------------------------


def _yhaplo(tmp_path: Path, raw: str, table: str | None) -> Path:
    folder = tmp_path / "out"
    folder.mkdir()
    (folder / "haplogroups.pairs.txt").write_text(raw)
    if table is not None:
        (folder / "placed.tsv").write_text(table)
    return folder


YHAPLO_RAW = "S1  R-L294   R-M207   R1b1a2\nS2  A        A        A\nS3  I-M269   I-M269   I1\n"
YHAPLO_TABLE = _table(["S1\tR-L294\tR-L21\tplaced", "S2\tA\tNA\tno_call", "S3\tI-M269\tI\tclade"])


def test_yhaplos_rows(tmp_path: Path) -> None:
    folder = _yhaplo(tmp_path, YHAPLO_RAW, YHAPLO_TABLE)
    assert pp.read_yhaplo_placed(folder) == [
        ("S1", "call", "R-L21"),
        ("S2", "no-call", None),
        ("S3", "call", pp.CLADE_ONLY),
    ]


@pytest.mark.parametrize(
    "raw, table",
    [
        (YHAPLO_RAW, None),  # no table
        (YHAPLO_RAW[: len(YHAPLO_RAW) // 2], YHAPLO_TABLE),  # yhaplo's file cut
        (YHAPLO_RAW, YHAPLO_TABLE[: len(YHAPLO_TABLE) // 2]),  # the table cut
        (YHAPLO_RAW.replace("R-L294", "R-L295"), YHAPLO_TABLE),  # another call
        (YHAPLO_RAW.replace("S3", "S4"), YHAPLO_TABLE),  # another man
        (YHAPLO_RAW.rsplit("S3", 1)[0], YHAPLO_TABLE),  # a man fewer
        (YHAPLO_RAW, YHAPLO_TABLE.replace("S2\tA\tNA\tno_call", "S2\tA\tR\tplaced")),
        (YHAPLO_RAW, YHAPLO_TABLE.replace("R-L294\tR-L21\tplaced", "R-L294\tNA\tno_call")),
    ],
)
def test_a_table_that_is_not_of_yhaplos_output_is_refused(
    tmp_path: Path, raw: str, table: str | None
) -> None:
    with pytest.raises(OutputError):
        pp.read_yhaplo_placed(_yhaplo(tmp_path, raw, table))


def test_the_men_are_in_the_tools_order(tmp_path: Path) -> None:
    lines = YHAPLO_TABLE.splitlines()
    swapped = "\n".join([lines[0], lines[2], lines[1], *lines[3:]]) + "\n"
    with pytest.raises(OutputError):
        pp.read_yhaplo_placed(_yhaplo(tmp_path, YHAPLO_RAW, swapped))


HG_HEADER = "ID\tHaplogroup\tnetScore\tmismatchLoci\tbackMutLoci\tthirdAlleleLoci\n"
HG_RAW = HG_HEADER + "S1\tR1b1\t9\tNA\tNA\tNA\nS2\tYRoot\t0\tNA\tNA\tNA\nS3\tZ\t1\tNA\tNA\tNA\n"
HG_TABLE = _table(["S1\tR1b1\tR-L21\tplaced", "S2\tYRoot\tNA\tno_call", "S3\tZ\tNA\tunplaced"])


def _folder(tmp_path: Path, name: str, raw: str, table: str) -> Path:
    folder = tmp_path / "out"
    folder.mkdir()
    (folder / name).write_text(raw)
    (folder / "placed.tsv").write_text(table)
    return folder


def test_haplogroupers_rows(tmp_path: Path) -> None:
    folder = _folder(tmp_path, "out.txt", HG_RAW, HG_TABLE)
    assert pp.read_haplogrouper_placed(folder) == [
        ("S1", "call", "R-L21"),
        ("S2", "no-call", None),
        ("S3", "call", pp.NOT_PLACED),
    ]


@pytest.mark.parametrize(
    "raw, table",
    [
        (HG_RAW[: len(HG_RAW) // 2], HG_TABLE),
        (HG_RAW, HG_TABLE[: len(HG_TABLE) // 2]),
        (HG_RAW.replace("R1b1", "R1b"), HG_TABLE),
        (HG_RAW.rsplit("S3", 1)[0], HG_TABLE),
    ],
)
def test_a_table_that_is_not_of_haplogroupers_output_is_refused(
    tmp_path: Path, raw: str, table: str
) -> None:
    with pytest.raises(OutputError):
        pp.read_haplogrouper_placed(_folder(tmp_path, "out.txt", raw, table))


# --- Yleaf --------------------------------------------------------------------------------

YLEAF_HEADER = (
    "Sample_name\tHg\tHg_marker\tTotal_reads\tValid_markers\tQC-score\tQC-1\tQC-2\tQC-3\n"
)
YLEAF_RAW = (
    YLEAF_HEADER
    + "S1\tR-M269*(xR-L21)\tPF6517\tVCF\t1000\t1.0\t1.0\t1.0\t1.0\n"
    + "S2\tNA\tNA\tVCF\t0\tNA\tNA\tNA\tNA\n"
    + "S3\tR-L999\tS145\tVCF\t900\t1.0\t1.0\t1.0\t1.0\n"
)
YLEAF_TABLE = _table(
    ["S1\tR-M269*(xR-L21)\tR-M269\tplaced", "S2\tNA\tNA\tno_call", "S3\tR-L999\tR-L21\tplaced"]
)


def test_yleafs_own_table_is_read_whole_line_by_whole_line(tmp_path: Path) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(YLEAF_RAW)
    assert pp.read_yleaf(path) == [
        ("S1", "call", "R-M269*(xR-L21)"),
        ("S2", "no-call", None),
        ("S3", "call", "R-L999"),
    ]


@pytest.mark.parametrize(
    "text",
    [
        "",
        YLEAF_RAW[:-1],  # cut just before the last line break
        YLEAF_RAW[: len(YLEAF_RAW) // 2],  # cut inside a row
        YLEAF_HEADER.replace("Hg_marker", "Marker") + "S1\tR\tM\tVCF\t1\t1\t1\t1\t1\n",
        YLEAF_HEADER.replace("Sample_name", "Hg") + "S1\tR\tM\tVCF\t1\t1\t1\t1\t1\n",  # Hg twice
        YLEAF_HEADER + "S1\tR-M269\tM269\n",  # a short row
        YLEAF_HEADER + "\tR-M269\tM269\tVCF\t1\t1\t1\t1\t1\n",  # no sample
        YLEAF_HEADER + "S1\t\tM269\tVCF\t1\t1\t1\t1\t1\n",  # no haplogroup
    ],
)
def test_a_cut_or_malformed_yleaf_table_is_refused(tmp_path: Path, text: str) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(text)
    with pytest.raises(OutputError):
        pp.read_yleaf(path)


def test_a_yleaf_table_cut_at_the_end_of_a_row_is_caught_by_the_sample_list(tmp_path: Path) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(YLEAF_RAW.rsplit("S3", 1)[0])
    rows = pp.read_yleaf(path)
    assert len(rows) == 2
    with pytest.raises(OutputError, match="1 missing"):
        pp.complete(rows, THREE)


def test_yleafs_rows(tmp_path: Path) -> None:
    folder = _folder(tmp_path, "hg_prediction.hg", YLEAF_RAW, YLEAF_TABLE)
    assert pp.read_yleaf_placed(folder) == [
        ("S1", "call", "R-M269"),
        ("S2", "no-call", None),
        ("S3", "call", "R-L21"),
    ]


@pytest.mark.parametrize(
    "raw, table",
    [
        (YLEAF_RAW[: len(YLEAF_RAW) // 2], YLEAF_TABLE),
        (YLEAF_RAW, YLEAF_TABLE[: len(YLEAF_TABLE) // 2]),
        (YLEAF_RAW.replace("R-L999", "R-L998"), YLEAF_TABLE),
        (YLEAF_RAW.rsplit("S3", 1)[0], YLEAF_TABLE),
    ],
)
def test_a_table_that_is_not_of_yleafs_output_is_refused(
    tmp_path: Path, raw: str, table: str
) -> None:
    with pytest.raises(OutputError):
        pp.read_yleaf_placed(_folder(tmp_path, "hg_prediction.hg", raw, table))


# --- the declared parsers -----------------------------------------------------------------


def test_the_sample_list_is_the_one_the_dataset_declares() -> None:
    expected = pp.expected_samples()
    assert len(expected) == 617 == len(set(expected))
    assert pp.SAMPLES == HARNESS / "data" / "pairs.samples"


def test_the_declared_parsers_check_against_the_pairs_sample_list(tmp_path: Path) -> None:
    """Three made-up men are not the 617: every declared parser refuses by count."""
    cases = [
        (pp.parse_yhaplo, "haplogroups.pairs.txt", YHAPLO_RAW, YHAPLO_TABLE),
        (pp.parse_haplogrouper, "out.txt", HG_RAW, HG_TABLE),
        (pp.parse_yleaf, "hg_prediction.hg", YLEAF_RAW, YLEAF_TABLE),
    ]
    for parser, name, raw, table in cases:
        folder = _folder(_made(tmp_path / parser.__name__), name, raw, table)
        with pytest.raises(OutputError, match="617 missing, 0 repeated, 3 not in the list"):
            parser(folder)


def _made(folder: Path) -> Path:
    folder.mkdir()
    return folder


def _yallhap_table(samples: Sequence[str]) -> str:
    base = _load("parsers")
    lines = ["\t".join(base.YALLHAP_COLUMNS)]
    for sample in samples:
        values = dict.fromkeys(base.YALLHAP_COLUMNS, "0")
        values.update(input="pairs.g38.vcf.gz", status="ok", sample=sample, haplogroup="R-L21")
        values.update(call_status="ok", error="")
        lines.append("\t".join(values[column] for column in base.YALLHAP_COLUMNS))
    return "\n".join(lines) + "\n"


def test_the_yallhap_parser_wants_exactly_the_pairs_men(tmp_path: Path) -> None:
    men = pp.expected_samples()
    path = tmp_path / "calls.tsv"
    path.write_text(_yallhap_table(men))
    rows = pp.parse_yallhap(path)
    assert [sample for sample, _, _ in rows] == list(men)
    assert {(kind, call) for _, kind, call in rows} == {("call", "R-L21")}
    path.write_text(_yallhap_table(men[:-1]))
    with pytest.raises(OutputError, match="1 missing"):
        pp.parse_yallhap(path)
    whole = _yallhap_table(men)
    path.write_text(whole[: len(whole) // 2])
    with pytest.raises(OutputError):
        pp.parse_yallhap(path)


def test_a_whole_output_of_the_617_men_parses_and_its_half_does_not(tmp_path: Path) -> None:
    """What `hk`'s check does: every file of the output directory cut to half its bytes."""
    men = pp.expected_samples()
    raw = "".join(f"{man}  R-L294   R-M207   R1b1a2\n" for man in men)
    table = _table([f"{man}\tR-L294\tR-L21\tplaced" for man in men])
    folder = _folder(tmp_path, "haplogroups.pairs.txt", raw, table)
    assert len(pp.parse_yhaplo(folder)) == 617
    for file in folder.iterdir():
        data = file.read_bytes()
        file.write_bytes(data[: len(data) // 2])
    with pytest.raises(OutputError):
        pp.parse_yhaplo(folder)


def test_parsers_do_not_change_the_output(tmp_path: Path) -> None:
    folder = _folder(tmp_path, "hg_prediction.hg", YLEAF_RAW, YLEAF_TABLE)
    before = {file.name: file.read_bytes() for file in folder.iterdir()}
    pp.read_yleaf_placed(folder)
    assert {file.name: file.read_bytes() for file in folder.iterdir()} == before
