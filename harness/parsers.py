"""
Read each tool's output for `hk`.

`hk` calls `parser(output_path)` and wants one row per sample:
(sample id, "call" | "no-call" | "failed", the call or None). The call is the name the
tool printed; harness/mapping.py places it on the scoring tree.

None of the three outputs has a footer, so a file cut at the end of a row looks whole.
Each function `bench.toml` names for the pilot therefore also requires the ids to be
exactly the pilot's sample list (harness/data/pilot.samples), which both of the pilot's
datasets use. `parse_yallhap_files`, for the BAM analyses, leaves that to `hk`, which
compares the ids with the sample list of the config's dataset. A file cut inside a row fails earlier, on its column count or its missing last
line break.

Messages give counts and line numbers, never an id or a call: an id that is not in the
sample list may be another person's. Standard library only; nothing here imports yallhap.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from pathlib import Path

Row = tuple[str, str, str | None]

SAMPLES = Path(__file__).parent / "data" / "pilot.samples"

# yallhap batch (docs/output.md, "TSV"; yallhap.cli_batch.BATCH_COLUMNS in 2.3.1)
YALLHAP_COLUMNS = (
    "input",
    "status",
    "sample",
    "haplogroup",
    "call_status",
    "confidence",
    "confidence_type",
    "qc1",
    "qc2",
    "qc3",
    "derived",
    "ancestral",
    "missing",
    "path_derived",
    "path_ancestral",
    "path_missing",
    "error",
)
YALLHAP_NO_CALL = "NA"
YALLHAP_CALLED = ("ok",)
YALLHAP_NOT_CALLED = ("low_evidence", "no_call")

# yhaplo writes haplogroups.<input name>.txt: id, haplogroup with the observed SNP,
# haplogroup with its representative SNP, YCC long name; padded with spaces, no header
YHAPLO_GLOB = "haplogroups.*.txt"
YHAPLO_FIELDS = 4
YHAPLO_ROOT = "A"  # the root of yhaplo's tree: no branch was reached

# HaploGrouper writes a tab-separated table with a header; these two columns are read
HAPLOGROUPER_ID = "ID"
HAPLOGROUPER_CALL = "Haplogroup"
HAPLOGROUPER_ROOT = "YRoot"


class OutputError(ValueError):
    """A tool's output is cut, malformed or not of the declared samples."""


def _whole_lines(path: Path) -> list[str]:
    """The lines of a text file that ends with a line break and is not empty."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as error:
        raise OutputError(f"the output cannot be read ({type(error).__name__})") from None
    if not text.endswith("\n"):
        raise OutputError("the output is empty or its last line is cut")
    return text.splitlines()


def _fields(line: str, number: int, width: int) -> list[str]:
    fields = line.split("\t")
    if len(fields) != width:
        raise OutputError(f"line {number}: {len(fields)} columns, not {width}")
    return fields


def expected_samples() -> tuple[str, ...]:
    """The pilot's sample ids, as `hk` reads them: the non-empty lines."""
    lines = SAMPLES.read_text(encoding="utf-8").splitlines()
    return tuple(line.strip() for line in lines if line.strip())


def complete(rows: Sequence[Row], expected: Sequence[str]) -> list[Row]:
    """The rows, if their ids are exactly `expected`, each once."""
    seen = Counter(sample for sample, _, _ in rows)
    wanted = set(expected)
    missing = sum(1 for sample in wanted if sample not in seen)
    repeated = sum(1 for count in seen.values() if count > 1)
    unknown = sum(1 for sample in seen if sample not in wanted)
    if missing or repeated or unknown:
        raise OutputError(
            f"the ids are not the sample list: {missing} missing, {repeated} repeated, "
            f"{unknown} not in the list"
        )
    return list(rows)


def _yallhap_row(fields: Sequence[str], number: int) -> Row:
    values = dict(zip(YALLHAP_COLUMNS, fields, strict=True))
    status, sample, call = values["status"], values["sample"], values["haplogroup"]
    if status == "error":
        # one row for a whole input file, with no sample: nothing can be scored
        raise OutputError(f"line {number}: yallhap reported an error for an input file")
    if not sample or status != values["call_status"]:
        raise OutputError(f"line {number}: no sample, or status and call_status differ")
    if status in YALLHAP_CALLED and call and call != YALLHAP_NO_CALL:
        return sample, "call", call
    if status in YALLHAP_NOT_CALLED and call == YALLHAP_NO_CALL:
        return sample, "no-call", None
    raise OutputError(f"line {number}: the status and the haplogroup do not fit")


def read_yallhap(path: Path) -> list[Row]:
    """The rows of a `yallhap batch --all-samples` table."""
    header, *lines = _whole_lines(path)
    if tuple(header.split("\t")) != YALLHAP_COLUMNS:
        raise OutputError("line 1: not the header of yallhap batch")
    width = len(YALLHAP_COLUMNS)
    return [
        _yallhap_row(_fields(line, number, width), number)
        for number, line in enumerate(lines, start=2)
    ]


def _file_id(field: str, number: int) -> str:
    """A BAM row's id: its file's name up to the first dot."""
    name = field.replace("\\", "/").rsplit("/", 1)[-1].split(".", 1)[0]
    if not name:
        raise OutputError(f"line {number}: no file name in the input column")
    return name


def read_yallhap_files(path: Path) -> list[Row]:
    """
    The rows of a `yallhap batch` table of one BAM per row, named by file.

    yallhap names a BAM's row by the SM of its read groups, and a thinned copy of a man's
    file keeps his SM. The `input` column holds the file, so the id is taken from it.
    """
    header, *lines = _whole_lines(path)
    if tuple(header.split("\t")) != YALLHAP_COLUMNS:
        raise OutputError("line 1: not the header of yallhap batch")
    width, place = len(YALLHAP_COLUMNS), YALLHAP_COLUMNS.index("input")
    rows: list[Row] = []
    for number, line in enumerate(lines, start=2):
        fields = _fields(line, number, width)
        _sample, kind, call = _yallhap_row(fields, number)
        rows.append((_file_id(fields[place], number), kind, call))
    repeated = sum(1 for count in Counter(name for name, _, _ in rows).values() if count > 1)
    if repeated:
        raise OutputError(f"{repeated} file name{' is' if repeated == 1 else 's are'} repeated")
    return rows


def _yhaplo_row(line: str, number: int) -> Row:
    fields = line.split()
    if len(fields) != YHAPLO_FIELDS:
        raise OutputError(f"line {number}: {len(fields)} fields, not {YHAPLO_FIELDS}")
    sample, observed = fields[0], fields[1]
    if observed == YHAPLO_ROOT:
        return sample, "no-call", None
    return sample, "call", observed


def read_yhaplo(folder: Path) -> list[Row]:
    """The rows of the one haplogroups file in yhaplo's output directory."""
    found = sorted(folder.glob(YHAPLO_GLOB)) if folder.is_dir() else []
    if len(found) != 1:
        raise OutputError(f"{len(found)} files named {YHAPLO_GLOB}, not 1")
    lines = _whole_lines(found[0])
    return [_yhaplo_row(line, number) for number, line in enumerate(lines, start=1)]


def read_haplogrouper(path: Path) -> list[Row]:
    """The rows of HaploGrouper's table, by its ID and Haplogroup columns."""
    header, *lines = _whole_lines(path)
    names = header.split("\t")
    if names.count(HAPLOGROUPER_ID) != 1 or names.count(HAPLOGROUPER_CALL) != 1:
        raise OutputError(f"line 1: needs one {HAPLOGROUPER_ID} and one {HAPLOGROUPER_CALL} column")
    id_at, call_at = names.index(HAPLOGROUPER_ID), names.index(HAPLOGROUPER_CALL)
    rows: list[Row] = []
    for number, line in enumerate(lines, start=2):
        fields = _fields(line, number, len(names))
        sample, call = fields[id_at], fields[call_at]
        if not sample or not call:
            raise OutputError(f"line {number}: no sample or no haplogroup")
        rows.append(
            (sample, "no-call", None) if call == HAPLOGROUPER_ROOT else (sample, "call", call)
        )
    return rows


def parse_yallhap(path: Path) -> list[Row]:
    return complete(read_yallhap(Path(path)), expected_samples())


def parse_yhaplo(path: Path) -> list[Row]:
    return complete(read_yhaplo(Path(path)), expected_samples())


def parse_haplogrouper(path: Path) -> list[Row]:
    return complete(read_haplogrouper(Path(path)), expected_samples())


def parse_yallhap_files(path: Path) -> list[Row]:
    """For the BAM analyses: `hk` checks the ids against the dataset's sample list."""
    return read_yallhap_files(Path(path))
