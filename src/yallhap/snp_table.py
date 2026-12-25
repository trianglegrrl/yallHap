"""
A YBrowse SNP database cut down to the SNPs a tree names, cached beside the CSV.

YBrowse's GRCh38 file has 3.2 million rows, and a YFull tree names about half a
million SNPs; a classifier reads only those (`snps_by_name`). `load_for_tree` loads
just the rows whose SNP the tree names, from a table written the first time beside
the CSV as `<csv stem>.tree-<first 12 of the tree's sha256>.csv`. The table's first
line is `# yallhap-snp-table ` and a JSON object: the format version, the CSV's name
and sha256, the tree's sha256, the yallHap that wrote it, and the full CSV's
`lifted_from` and `skipped`, and the count and sha256 of the rows after that line
(the line is padded with spaces to METADATA_WIDTH bytes). A table whose format, CSV
sha256 or tree sha256 differs, or whose rows don't match their count and sha256, is
rebuilt.

A database loaded from a table records the CSV (its path, name and sha256) as its
source, with the CSV's `lifted_from` and `skipped`, so a result's `reference_data` and
every call are the same as with the whole file. What differs is its size: `len()`, the
positions in `positions` and iterating it cover only the tree's SNPs, and so do the
counts a T2T lift reports.

Writing the table is best effort: a directory that can't be written loads the whole
CSV each time.
"""

from __future__ import annotations

import csv
import glob
import hashlib
import io
import json
import logging
import os
import tempfile
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import Any, BinaryIO

from yallhap.checksum import file_sha256
from yallhap.snps import SNPDatabase, is_ybrowse_csv, refuse_unpublished_chain
from yallhap.tree import Tree

FORMAT_VERSION = 2
MAGIC = "# yallhap-snp-table "
# Bytes of the metadata line, newline included: it is padded with spaces to this width
METADATA_WIDTH = 1024
# A smaller CSV loads in well under a second, so no table is written for it
MIN_SOURCE_BYTES = 8 << 20
# The files 'yallhap download' writes, and the tree they are cut to
SNP_FILES = ("ybrowse_snps_grch38.csv", "ybrowse_snps_grch37.csv", "ybrowse_snps_t2t.csv")
TREE_FILE = "yfull_tree.json"

_log = logging.getLogger(__name__)


def table_path(source: Path, tree_sha256: str) -> Path:
    """Where the table of `source` cut to the tree with this sha256 is kept."""
    return source.with_name(f"{source.stem}.tree-{tree_sha256[:12]}.csv")


def load_for_tree(path: Path | str, tree: Tree) -> SNPDatabase:
    """
    Load a SNP database for `tree`: its table when one is current, else the whole file.

    Loading the whole file writes the table for the next time. A tree that names no
    SNPs (the Bayesian engine then reads every SNP's haplogroup), a tree built in
    memory, a file in the simple CSV format and a small file are loaded whole, with
    no table. Every check `SNPDatabase.load` makes of the file applies.
    """
    path = Path(path)
    names = tree.snp_names()
    tree_sha256 = tree.sha256
    if not names or tree_sha256 is None or not _worth_a_table(path):
        return SNPDatabase.load(path)
    refuse_unpublished_chain(path)
    table = table_path(path, tree_sha256)
    db = _read_table(table, path, file_sha256(path), tree_sha256)
    if db is not None:
        return db
    db = SNPDatabase.load(path)
    _try_write_table(table, path, db, names, tree_sha256)
    return db


def _worth_a_table(path: Path) -> bool:
    try:
        return path.stat().st_size >= MIN_SOURCE_BYTES and is_ybrowse_csv(path)
    except (OSError, ValueError):
        return False  # SNPDatabase.load reports it


def read_metadata(table: Path) -> dict[str, Any] | None:
    """A table's metadata line, or None if the file is missing or isn't a table."""
    try:
        with open(table, encoding="utf-8") as f:
            line = f.readline()
    except (OSError, ValueError):  # ValueError: UnicodeDecodeError
        return None
    if not line.startswith(MAGIC):
        return None
    try:
        meta = json.loads(line.removeprefix(MAGIC))
    except ValueError:
        return None
    return meta if isinstance(meta, dict) else None


def _read_table(
    table: Path, source: Path, source_sha256: str, tree_sha256: str
) -> SNPDatabase | None:
    """The database in `table` if it is current for `source` and the tree, else None."""
    meta = read_metadata(table)
    if meta is None or not _current(meta, source_sha256, tree_sha256):
        return None
    db = SNPDatabase()
    try:
        rows, body_sha256 = _read_body(table, db)
    except (OSError, ValueError, csv.Error) as e:
        _log.info("SNP table %s could not be read (%s); loading %s", table, e, source.name)
        return None
    if (rows, body_sha256) != (meta["rows"], meta["body_sha256"]):
        _log.info("SNP table %s is damaged; loading %s", table, source.name)
        return None
    db.source_path, db.source_name, db.source_sha256 = source, source.name, source_sha256
    db.lifted_from = meta["lifted_from"]
    db.skipped = Counter(meta["skipped"])
    return db


def _current(meta: dict[str, Any], source_sha256: str, tree_sha256: str) -> bool:
    """Whether a table's metadata is this format's, for this CSV and tree, and well formed."""
    lifted_from = meta.get("lifted_from")
    return (
        (meta.get("format"), meta.get("source_sha256"), meta.get("tree_sha256"))
        == (FORMAT_VERSION, source_sha256, tree_sha256)
        and isinstance(meta.get("skipped"), dict)
        and isinstance(meta.get("rows"), int)
        and isinstance(meta.get("body_sha256"), str)
        and (lifted_from is None or isinstance(lifted_from, str))
    )


class _HashingReader(io.RawIOBase):
    """Reads a binary file, hashing every byte read."""

    def __init__(self, raw: BinaryIO) -> None:
        self._raw = raw
        self.digest = hashlib.sha256()

    def readable(self) -> bool:
        return True

    def readinto(self, buffer: Any) -> int:
        n = self._raw.readinto(buffer)  # type: ignore[attr-defined]
        self.digest.update(memoryview(buffer)[:n])
        return int(n)


def _read_body(table: Path, db: SNPDatabase) -> tuple[int, str]:
    """Add a table's rows to `db` in one pass; (rows read, sha256 of the bytes after line 1)."""
    rows = 0

    def counted(reader: Iterator[dict[str, str]]) -> Iterator[dict[str, str]]:
        nonlocal rows
        for row in reader:
            rows += 1
            yield row

    with open(table, "rb") as f:
        f.readline()
        hashing = _HashingReader(f)
        text = io.TextIOWrapper(io.BufferedReader(hashing), encoding="utf-8", newline="")
        db.add_ybrowse_rows(counted(csv.DictReader(text)))
        text.read()  # the hash covers every byte, whatever the CSV reader left
    return rows, hashing.digest.hexdigest()


def _try_write_table(
    table: Path, source: Path, db: SNPDatabase, names: set[str], tree_sha256: str
) -> None:
    try:
        rows = _write_table(table, source, db, names, tree_sha256)
    except (OSError, ValueError, csv.Error) as e:
        _log.info("SNP table %s not written: %s", table, e)
        return
    _log.debug("SNP table %s: %d rows", table, rows)


class _HashingWriter:
    """Text written to a binary file as UTF-8, hashed as it goes (for csv.writer)."""

    def __init__(self, raw: BinaryIO) -> None:
        self._raw = raw
        self.digest = hashlib.sha256()

    def write(self, text: str) -> int:
        data = text.encode("utf-8")
        self.digest.update(data)
        self._raw.write(data)
        return len(text)


def _write_table(
    table: Path, source: Path, db: SNPDatabase, names: set[str], tree_sha256: str
) -> int:
    """
    Write `source`'s rows for `names` to `table` (none if no row is kept); the count.

    The rows go to a new temporary file beside the table, after a blank metadata line
    as wide as METADATA_WIDTH; the metadata, which includes the rows' count and
    sha256, is written over it last, and the file then replaces the table.
    """
    fd, name = tempfile.mkstemp(dir=table.parent, prefix=table.name + ".", suffix=".part")
    part = Path(name)
    try:
        with os.fdopen(fd, "wb") as out:
            out.write(b" " * (METADATA_WIDTH - 1) + b"\n")
            body = _HashingWriter(out)
            with open(source, newline="") as src:
                writer = csv.writer(body, quoting=csv.QUOTE_ALL, lineterminator="\n")
                rows = _copy_named_rows(csv.reader(src), writer, names)
            out.seek(0)
            out.write(_metadata_line(source, db, tree_sha256, rows, body.digest.hexdigest()))
        if rows:
            part.chmod(0o666 & ~_umask())
            os.replace(part, table)
        return rows
    finally:
        part.unlink(missing_ok=True)


def _metadata_line(
    source: Path, db: SNPDatabase, tree_sha256: str, rows: int, body_sha256: str
) -> bytes:
    """The table's first line, padded with spaces to METADATA_WIDTH bytes."""
    from yallhap import __version__

    meta = {
        "format": FORMAT_VERSION,
        "source": source.name,
        "source_sha256": db.source_sha256,
        "tree_sha256": tree_sha256,
        "yallhap": __version__,
        "lifted_from": db.lifted_from,
        "skipped": dict(db.skipped),
        "rows": rows,
        "body_sha256": body_sha256,
    }
    line = (MAGIC + json.dumps(meta, sort_keys=True)).encode("utf-8")
    if len(line) >= METADATA_WIDTH:
        raise ValueError(f"table metadata is {len(line)} bytes, over {METADATA_WIDTH - 1}")
    return line.ljust(METADATA_WIDTH - 1) + b"\n"


def _umask() -> int:
    """The process's umask (reading it means setting it, so it is set straight back)."""
    mask = os.umask(0)
    os.umask(mask)
    return mask


def _copy_named_rows(reader: Iterator[list[str]], writer: Any, names: set[str]) -> int:
    """
    Copy the header and each row whose SNP is in `names`; the count of rows copied.

    A row's SNP is named as SNPDatabase reads it: `Name`, or `ID` when that is empty.
    Every row of a kept name is kept, in order, so the same row wins a repeated name.
    """
    header = next(reader, None)
    if header is None or "Name" not in header or "ID" not in header:
        return 0
    writer.writerow(header)
    name_at, id_at = header.index("Name"), header.index("ID")
    rows = 0
    for row in reader:
        name = row[name_at].strip() if len(row) > name_at else ""
        if not name and len(row) > id_at:
            name = row[id_at].strip()
        if name in names:
            writer.writerow(row)
            rows += 1
    return rows


def build_tables(data_dir: Path) -> list[Path]:
    """
    Write the table of each SNP file in `data_dir` for the tree there; the tables.

    Tables of those files for other trees, and partial ones, are deleted.
    """
    tree_path = data_dir / TREE_FILE
    if not tree_path.is_file():
        return []
    tree = Tree.from_json(tree_path)
    if tree.sha256 is None:
        return []
    built: list[Path] = []
    for name in SNP_FILES:
        source = data_dir / name
        if not source.is_file():
            continue
        load_for_tree(source, tree)
        table = table_path(source, tree.sha256)
        for old in data_dir.glob(f"{glob.escape(source.stem)}.tree-*.csv*"):
            if old != table:
                old.unlink(missing_ok=True)
        if table.is_file():
            built.append(table)
    return built
