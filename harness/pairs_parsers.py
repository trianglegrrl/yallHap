"""
Read each tool's output for `hk` in the `pairs` analysis: 617 men of 309 father-son
pairs (harness/data/pairs.samples).

yallHap prints a node of the scoring tree, so its table is read as in the pilot
(harness/parsers.py). yhaplo, Yleaf and HaploGrouper do not: their wrappers run
harness/place_calls.py after the tool, and it leaves `placed.tsv` in the output directory,
one row a man with the call as printed, the YFull node and a status. A parser here reads
that table and gives `hk`

- the node's name, for a call that was placed (`placed`): harness/mapping.py finds it;
- a mark that no mapping can place, for a call the rules could put only at a major
  haplogroup (`clade`) or nowhere (`unplaced`): `hk` counts it as unplaceable, and never
  as a call at that haplogroup;
- no call, for the root of the tool's own tree.

The table ends with the number of its rows, so one cut at the end of a row is refused
here. It is also compared with the tool's own output beside it, man by man and in order:
a table that another run left, or one whose tool output was cut, is refused. Every
declared parser then requires the ids to be exactly the sample list.

Messages give counts and line numbers, never an id or a call. Standard library only;
nothing here imports yallhap.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from harness.parsers import (
    OutputError,
    Row,
    _whole_lines,
    complete,
    read_haplogrouper,
    read_yallhap,
    read_yhaplo,
)

SAMPLES = Path(__file__).parent / "data" / "pairs.samples"

# harness/place_calls.py writes these (tests/test_harness_pairs_parsers.py compares them)
TABLE = "placed.tsv"
TABLE_HEADER = ("sample", "raw", "node", "status")
TABLE_END = "#rows"
NO_NODE = "NA"
NO_CALL = "no_call"

# What `hk` is given for a call without a node of its own. Neither may hold a hyphen:
# harness/mapping.py places `<anything>-<SNP>` by the SNP.
CLADE_ONLY = "(clade only)"
NOT_PLACED = "(not placed)"
CALL_OF_STATUS = {"placed": None, "clade": CLADE_ONLY, "unplaced": NOT_PLACED}

HAPLOGROUPER_TABLE = "out.txt"
YLEAF_TABLE = "hg_prediction.hg"
YLEAF_COLUMNS = ("Sample_name", "Hg", "Hg_marker")
YLEAF_NO_CALL = "NA"

Placed = tuple[str, str, str, str]


def expected_samples() -> tuple[str, ...]:
    """The analysis's sample ids, as `hk` reads them: the non-empty lines."""
    lines = SAMPLES.read_text(encoding="utf-8").splitlines()
    return tuple(line.strip() for line in lines if line.strip())


def _placed_row(line: str, number: int) -> Placed:
    fields = line.split("\t")
    if len(fields) != len(TABLE_HEADER) or not all(fields):
        raise OutputError(f"{TABLE}: line {number}: not {len(TABLE_HEADER)} filled columns")
    sample, raw, node, status = fields
    if status != NO_CALL and status not in CALL_OF_STATUS:
        raise OutputError(f"{TABLE}: line {number}: a status that is not one of the four")
    if (node != NO_NODE) != (status in ("placed", "clade")):
        raise OutputError(f"{TABLE}: line {number}: the node and the status do not fit")
    return sample, raw, node, status


def read_placed(path: Path) -> list[Placed]:
    """The rows of a table harness/place_calls.py wrote, if it is whole."""
    lines = _whole_lines(path)
    if tuple(lines[0].split("\t")) != TABLE_HEADER:
        raise OutputError(f"{TABLE}: line 1 is not the header")
    end = lines[-1].split("\t")
    if len(lines) < 2 or len(end) != 2 or end[0] != TABLE_END or not end[1].isdigit():
        raise OutputError(f"{TABLE}: the last line is not the number of rows: the table is cut")
    rows = [_placed_row(line, number) for number, line in enumerate(lines[1:-1], start=2)]
    if not rows or len(rows) != int(end[1]):
        raise OutputError(f"{TABLE}: {len(rows)} rows, and the last line says {end[1]}")
    return rows


def rows_for_hk(placed: Sequence[Placed]) -> list[Row]:
    """What `hk` scores: the node, a mark it cannot place, or no call."""
    rows: list[Row] = []
    for sample, _raw, node, status in placed:
        if status == NO_CALL:
            rows.append((sample, "no-call", None))
        else:
            rows.append((sample, "call", CALL_OF_STATUS[status] or node))
    return rows


def _same_run(placed: Sequence[Placed], own: Sequence[Row]) -> None:
    """The table holds the tool's own rows: the same men in the same order, each with the
    call the tool printed, and no call exactly where the tool made none."""
    if len(placed) != len(own):
        raise OutputError(f"{TABLE} has {len(placed)} rows and the tool's output {len(own)}")
    for number, ((sample, raw, _node, status), (man, kind, call)) in enumerate(
        zip(placed, own, strict=True), start=2
    ):
        fits = (status == NO_CALL) if kind == "no-call" else (status != NO_CALL and raw == call)
        if sample != man or not fits:
            raise OutputError(f"{TABLE}: line {number} is not the tool's row {number - 1}")


def _placed_output(folder: Path, own: Sequence[Row]) -> list[Row]:
    placed = read_placed(folder / TABLE)
    _same_run(placed, own)
    return rows_for_hk(placed)


def read_yleaf(path: Path) -> list[Row]:
    """The rows of Yleaf's hg_prediction.hg, by its Sample_name and Hg columns."""
    header, *lines = _whole_lines(path)
    names = header.split("\t")
    if any(names.count(column) != 1 for column in YLEAF_COLUMNS):
        raise OutputError(f"line 1: needs one column each of {', '.join(YLEAF_COLUMNS)}")
    sample_at, call_at = names.index("Sample_name"), names.index("Hg")
    rows: list[Row] = []
    for number, line in enumerate(lines, start=2):
        fields = line.split("\t")
        if len(fields) != len(names):
            raise OutputError(f"line {number}: {len(fields)} columns, not {len(names)}")
        sample, call = fields[sample_at], fields[call_at]
        if not sample or not call:
            raise OutputError(f"line {number}: no sample or no haplogroup")
        rows.append((sample, "no-call", None) if call == YLEAF_NO_CALL else (sample, "call", call))
    return rows


def read_yhaplo_placed(folder: Path) -> list[Row]:
    return _placed_output(folder, read_yhaplo(folder))


def read_haplogrouper_placed(folder: Path) -> list[Row]:
    return _placed_output(folder, read_haplogrouper(folder / HAPLOGROUPER_TABLE))


def read_yleaf_placed(folder: Path) -> list[Row]:
    return _placed_output(folder, read_yleaf(folder / YLEAF_TABLE))


def parse_yallhap(path: Path) -> list[Row]:
    return complete(read_yallhap(Path(path)), expected_samples())


def parse_yhaplo(path: Path) -> list[Row]:
    return complete(read_yhaplo_placed(Path(path)), expected_samples())


def parse_haplogrouper(path: Path) -> list[Row]:
    return complete(read_haplogrouper_placed(Path(path)), expected_samples())


def parse_yleaf(path: Path) -> list[Row]:
    return complete(read_yleaf_placed(Path(path)), expected_samples())
