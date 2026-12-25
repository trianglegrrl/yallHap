"""
A YBrowse SNP database cut down to the SNPs a tree names, cached beside the CSV.

YBrowse's GRCh38 file has 3.2 million rows, and a YFull tree names about half a
million SNPs; a classifier reads only those (`snps_by_name`). `load_for_tree` loads
just the rows whose SNP the tree names, from a table written the first time beside
the CSV as `<csv stem>.tree-<first 12 of the tree's sha256>.csv`. The table's first
line is `# yallhap-snp-table ` and a JSON object: the format version, the CSV's name
and sha256, the tree's sha256, the yallHap that wrote it, and the full CSV's
`lifted_from` and `skipped`, and the count and sha256 of the rows after that line
(the line is padded with spaces to METADATA_WIDTH bytes). A table whose format,
yallHap version, CSV sha256 or tree sha256 differs, or whose rows don't match their
count and sha256, is rebuilt. A caller can keep the table elsewhere (`table=`,
`--snp-table`); `build_table` writes one (`yallhap snp-table`).

A database loaded from a table records the CSV (its path, name and sha256) as its
source, with the CSV's `lifted_from` and `skipped`, so a result's `reference_data` and
every call are the same as with the whole file. What differs is its size: `len()`, the
positions in `positions` and iterating it cover only the tree's SNPs, and so do the
counts a T2T lift reports.

Writing the table beside the CSV is best effort: a directory that can't be written
loads the whole CSV each time. A table the caller placed must be current or writable.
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
import time
from collections import Counter
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any, BinaryIO

from yallhap.checksum import file_sha256
from yallhap.errors import InputError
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
# A partial table older than this is left from a run that died, not one still writing
STALE_PART_SECONDS = 3600

_log = logging.getLogger(__name__)


def table_path(source: Path, tree_sha256: str) -> Path:
    """Where the table of `source` cut to the tree with this sha256 is kept."""
    return source.with_name(f"{source.stem}.tree-{tree_sha256[:12]}.csv")


def load_for_tree(
    path: Path | str,
    tree: Tree,
    table: Path | str | None = None,
    on_unwritten: Callable[[Path, Exception], None] | None = None,
) -> SNPDatabase:
    """
    Load a SNP database for `tree`: its table when one is current, else the whole file.

    Loading the whole file writes the table for the next time. Every check
    `SNPDatabase.load` makes of the file applies, and the database records the file,
    not the table, as its source.

    Args:
        path: The YBrowse SNP CSV
        tree: The tree whose SNPs to load
        table: Where the table is kept. None: beside `path` (see `table_path`); a
            tree that names no SNPs (the Bayesian engine then reads every SNP's
            haplogroup), a tree built in memory, a simple-format CSV and a small file
            are then loaded whole, and a table that can't be written is skipped. Given,
            the table is always used: one that can't be made raises InputError.
            Reading a current table needs no write access.
        on_unwritten: Called with the table and the error when the table beside
            `path` can't be written

    Raises:
        InputError: As `SNPDatabase.load`, or when a given `table` can't be made
    """
    path = Path(path)
    if table is not None:
        return _load_with_table(path, tree, Path(table))
    names = tree.snp_names()
    tree_sha256 = tree.sha256
    if not names or tree_sha256 is None or not _worth_a_table(path):
        return SNPDatabase.load(path)
    refuse_unpublished_chain(path)
    beside = table_path(path, tree_sha256)
    db = _read_table(beside, path, file_sha256(path), tree_sha256)
    if db is not None:
        return db
    db = SNPDatabase.load(path)
    try:
        _write_table(beside, path, db, names, tree_sha256)
    except (OSError, ValueError, csv.Error) as e:
        _log.info("SNP table %s not written: %s", beside, e)
        if on_unwritten is not None:
            on_unwritten(beside, e)
    return db


def _load_with_table(path: Path, tree: Tree, table: Path) -> SNPDatabase:
    """load_for_tree with a table the caller placed: used if current, else built there."""
    names, tree_sha256 = _check_table_request(path, tree, table)
    refuse_unpublished_chain(path)
    db = _read_table(table, path, file_sha256(path), tree_sha256)
    if db is not None:
        return db
    _refuse_unwritable(table)
    db = SNPDatabase.load(path)
    _write_or_raise(table, path, db, names, tree_sha256)
    return db


def build_table(path: Path | str, tree: Tree, table: Path | str) -> dict[str, Any]:
    """
    Write the table of `path` cut to `tree`'s SNPs at `table`, and return its metadata.

    Raises:
        InputError: As `SNPDatabase.load` (an unpublished chain included), or when
            the table can't be made or written
    """
    path, table = Path(path), Path(table)
    names, tree_sha256 = _check_table_request(path, tree, table)
    _refuse_unwritable(table)
    db = SNPDatabase.load(path)
    _write_or_raise(table, path, db, names, tree_sha256)
    meta = read_metadata(table)
    if meta is None:
        raise InputError(f"the SNP table {table} was written but can't be read back")
    return meta


def _check_table_request(path: Path, tree: Tree, table: Path) -> tuple[set[str], str]:
    """The tree's SNP names and sha256, or InputError when no table can be made."""
    names, tree_sha256 = tree.snp_names(), tree.sha256
    if tree_sha256 is None:
        raise InputError("a SNP table needs a tree loaded from a file")
    if not names:
        raise InputError(f"the tree names no SNPs, so there is no SNP table of {path.name}")
    inputs = {path.resolve()} | ({tree.source_path.resolve()} if tree.source_path else set())
    if table.resolve() in inputs:
        raise InputError(f"the SNP table {table} would overwrite an input; give it its own path")
    if not is_ybrowse_csv(path):
        raise InputError(f"{path.name} is not a YBrowse CSV; a SNP table is made only from one")
    return names, tree_sha256


def _refuse_unwritable(table: Path) -> None:
    """InputError now, before the full load, if `table` plainly can't be written."""
    parent = table.parent
    if table.is_dir():
        reason = "it is a directory"
    elif not parent.is_dir():
        reason = f"{parent} is not a directory" if parent.exists() else f"{parent} doesn't exist"
    elif not os.access(parent, os.W_OK | os.X_OK):
        reason = f"{parent} can't be written"
    else:
        return
    raise InputError(f"can't write the SNP table {table}: {reason}")


def _write_or_raise(
    table: Path, source: Path, db: SNPDatabase, names: set[str], tree_sha256: str
) -> None:
    try:
        rows = _write_table(table, source, db, names, tree_sha256)
    except (OSError, ValueError, csv.Error) as e:
        reason = e.strerror if isinstance(e, OSError) and e.strerror else str(e)
        raise InputError(f"can't write the SNP table {table}: {reason}") from e
    if not rows:
        raise InputError(f"no SNP the tree names is in {source.name}, so no SNP table was written")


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
    """
    Whether a table's metadata is this format's and this yallHap's, for this CSV and
    tree, and well formed. A table another yallHap wrote is rebuilt, since what it
    holds may have changed even when the format number didn't.
    """
    from yallhap import __version__

    lifted_from = meta.get("lifted_from")
    return (
        (meta.get("format"), meta.get("yallhap"), meta.get("source_sha256"))
        == (FORMAT_VERSION, __version__, source_sha256)
        and meta.get("tree_sha256") == tree_sha256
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
            _remove_stale_parts(table)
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


def _remove_stale_parts(table: Path) -> None:
    """Delete partial tables left beside `table` over STALE_PART_SECONDS ago (not a
    concurrent writer's)."""
    cutoff = time.time() - STALE_PART_SECONDS
    for part in table.parent.glob(f"{glob.escape(table.name)}.*.part"):
        try:
            if part.stat().st_mtime < cutoff:
                part.unlink()
        except OSError:
            continue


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
