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
count and sha256, is rebuilt. The line also records the CSV's size and modification
time: while both are unchanged the CSV isn't hashed again, and its sha256 is the one
recorded. A caller can keep the table elsewhere (`table=`,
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
import itertools
import json
import logging
import os
import tempfile
import time
from collections import Counter
from collections.abc import Callable
from pathlib import Path
from typing import Any, get_args

import numpy as np

from yallhap.checksum import file_sha256
from yallhap.errors import InputError
from yallhap.site_index import FlatSites, flatten, tree_sites
from yallhap.snps import (
    SNP,
    ReferenceGenome,
    SNPDatabase,
    is_ybrowse_csv,
    refuse_unpublished_chain,
)
from yallhap.tree import Tree

FORMAT_VERSION = 3
# The rows' columns, tab-separated under a header line: what a SNP holds
COLUMNS = ("name", "position", "ancestral", "derived", "haplogroup")
# After the SNPs, the tree's evidence sites in the order they are summed in (node is a
# node's place in the tree file), then the positions left out of them
SITE_COLUMNS = ("node", "position", "ancestral", "derived")
CONFLICT_COLUMNS = ("node", "position")
SECTIONS = (COLUMNS, SITE_COLUMNS, CONFLICT_COLUMNS)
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
    tree_sha256 = tree.sha256
    if not _names_snps(tree) or tree_sha256 is None or not _worth_a_table(path):
        return SNPDatabase.load(path)
    refuse_unpublished_chain(path)
    beside = table_path(path, tree_sha256)
    db = _read_table(beside, path, tree, tree_sha256)
    if db is not None:
        return db
    seen = _stat_of(path)
    db = SNPDatabase.load(path)
    try:
        _write_table(beside, path, db, tree, tree_sha256, seen)
    except (OSError, ValueError, csv.Error) as e:
        _log.info("SNP table %s not written: %s", beside, e)
        if on_unwritten is not None:
            on_unwritten(beside, e)
    return db


def _load_with_table(path: Path, tree: Tree, table: Path) -> SNPDatabase:
    """load_for_tree with a table the caller placed: used if current, else built there."""
    tree_sha256 = _check_table_request(path, tree, table)
    refuse_unpublished_chain(path)
    db = _read_table(table, path, tree, tree_sha256)
    if db is not None:
        return db
    _refuse_unwritable(table)
    seen = _stat_of(path)
    db = SNPDatabase.load(path)
    _write_or_raise(table, path, db, tree, tree_sha256, seen)
    return db


def build_table(path: Path | str, tree: Tree, table: Path | str) -> dict[str, Any]:
    """
    Write the table of `path` cut to `tree`'s SNPs at `table`, and return its metadata.

    Raises:
        InputError: As `SNPDatabase.load` (an unpublished chain included), or when
            the table can't be made or written
    """
    path, table = Path(path), Path(table)
    tree_sha256 = _check_table_request(path, tree, table)
    _refuse_unwritable(table)
    seen = _stat_of(path)
    db = SNPDatabase.load(path)
    _write_or_raise(table, path, db, tree, tree_sha256, seen)
    meta = read_metadata(table)
    if meta is None:
        raise InputError(f"the SNP table {table} was written but can't be read back")
    return meta


def _names_snps(tree: Tree) -> bool:
    """Whether any node of the tree names a SNP."""
    return any(
        part.strip() for node in tree.nodes.values() for g in node.snps for part in g.split(",")
    )


def _check_table_request(path: Path, tree: Tree, table: Path) -> str:
    """The tree's sha256, or InputError when no table can be made."""
    tree_sha256 = tree.sha256
    if tree_sha256 is None:
        raise InputError("a SNP table needs a tree loaded from a file")
    if not _names_snps(tree):
        raise InputError(f"the tree names no SNPs, so there is no SNP table of {path.name}")
    inputs = {path.resolve()} | ({tree.source_path.resolve()} if tree.source_path else set())
    if table.resolve() in inputs:
        raise InputError(f"the SNP table {table} would overwrite an input; give it its own path")
    if not is_ybrowse_csv(path):
        raise InputError(f"{path.name} is not a YBrowse CSV; a SNP table is made only from one")
    return tree_sha256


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
    table: Path, source: Path, db: SNPDatabase, tree: Tree, tree_sha256: str, seen: list[int]
) -> None:
    try:
        rows = _write_table(table, source, db, tree, tree_sha256, seen)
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


def _stat_of(source: Path) -> list[int]:
    """A file's size and modification time, which a table records for its CSV."""
    stat = source.stat()
    return [stat.st_size, stat.st_mtime_ns]


def _unchanged(source: Path, seen: list[int]) -> list[int] | None:
    """
    `seen`, a CSV's size and time from before it was hashed, if they are still so.

    Otherwise None: the file changed while it was read, the sha256 may be of either
    version, and a table that recorded the pair would vouch for the wrong one.
    """
    return seen if _stat_of(source) == seen else None


def _read_table(table: Path, source: Path, tree: Tree, tree_sha256: str) -> SNPDatabase | None:
    """
    The database in `table` if it is current for `source` and the tree, else None.

    The CSV is hashed only when its size or modification time isn't the one the table
    recorded with the sha256; a table still current for it then records the new ones.
    """
    meta = read_metadata(table)
    if meta is None:
        return None
    seen = _stat_of(source)
    as_recorded = meta.get("source_stat") == seen
    recorded = meta.get("source_sha256")
    source_sha256 = recorded if as_recorded and isinstance(recorded, str) else file_sha256(source)
    if not _current(meta, source_sha256, tree_sha256):
        return None
    content = tree.content_sha256()
    if meta.get("tree_content") != content:
        return None  # written for this tree file after its nodes were edited, or the reverse
    try:
        with open(table, "rb") as f:
            f.readline()
            body = f.read()
        if hashlib.sha256(body).hexdigest() != meta["body_sha256"]:
            raise ValueError("it is damaged")
        rows, sites, conflicts = _split(body, meta["sections"])
        stored = _parse_sites(sites, conflicts, list(tree.nodes))
        db = TableDatabase(_parse_body(rows), meta["reference"], stored, content)
        if len(db) != meta["rows"]:
            raise ValueError("it is damaged")
    except (OSError, ValueError) as e:
        _log.info("SNP table %s could not be read (%s); loading %s", table, e, source.name)
        return None
    db.source_path, db.source_name, db.source_sha256 = source, source.name, source_sha256
    db.lifted_from = meta["lifted_from"]
    db.skipped = Counter(meta["skipped"])
    if not as_recorded:
        _record_stat(table, meta, body, _unchanged(source, seen))
    return db


def _record_stat(
    table: Path, meta: dict[str, Any], body: bytes, source_stat: list[int] | None
) -> None:
    """Write the table again with the CSV's size and time as it was hashed, if it can be."""
    if meta.get("source_stat") == source_stat:
        return
    try:
        _replace_table(table, _padded({**meta, "source_stat": source_stat}) + body)
    except (OSError, ValueError) as e:
        _log.info("SNP table %s keeps its record of its CSV: %s", table, e)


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
        and meta.get("reference") in get_args(ReferenceGenome)
        and _are_sizes(meta.get("sections"))
        and isinstance(meta.get("body_sha256"), str)
        and (lifted_from is None or isinstance(lifted_from, str))
    )


class TableDatabase(SNPDatabase):
    """
    A SNPDatabase read from a table, as columns until something asks for its SNPs.

    A classifier needs only `markers` and `positions`, which the columns give. The SNP
    objects are made the first time anything else is used, and the columns then dropped,
    since a caller can change the objects.
    """

    _LAZY = ("_snps", "_by_position_grch37", "_by_position_grch38", "_by_position_t2t")

    def __init__(
        self,
        columns: dict[str, list[str]],
        reference: ReferenceGenome,
        sites: FlatSites | None = None,
        tree_content: str | None = None,
    ) -> None:
        super().__init__()
        for name in self._LAZY:
            delattr(self, name)
        self._reference = reference
        self._sites = sites
        self._tree_content = tree_content
        self._position = [int(p) for p in columns["position"]]
        self._columns: dict[str, list[str]] | None = columns

    def __getattr__(self, name: str) -> Any:
        if name not in self._LAZY:
            raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")
        columns, self._columns = self.__dict__["_columns"], None
        for lazy in self._LAZY:
            setattr(self, lazy, {})
        skipped = self.skipped.copy()
        alleles = (columns["ancestral"], columns["derived"], columns["haplogroup"])
        placed = f"position_{self._reference}"
        for snp, position, anc, der, haplogroup in zip(
            columns["name"], self._position, *alleles, strict=True
        ):
            made = SNP(snp, ancestral=anc, derived=der, haplogroup=haplogroup)
            setattr(made, placed, position)
            self._add_snp(made)
        self.skipped = skipped
        return getattr(self, name)

    def markers(
        self, tree: Tree, reference: ReferenceGenome
    ) -> dict[str, tuple[int, tuple[str, str]]]:
        columns = self._columns
        if columns is None or reference != self._reference:
            return super().markers(tree, reference)
        pairs = zip(columns["ancestral"], columns["derived"], strict=True)
        return dict(zip(columns["name"], zip(self._position, pairs, strict=True), strict=True))

    def stored_sites(self, tree: Tree, reference: ReferenceGenome) -> FlatSites | None:
        """
        The table's sites, for a tree whose nodes are as they were when it was read, while
        the SNPs are as it had them.
        """
        if self._columns is None or reference != self._reference or self._sites is None:
            return None
        return self._sites if tree.content_sha256() == self._tree_content else None

    @property
    def positions(self) -> dict[ReferenceGenome, set[int]]:
        if self._columns is None:
            return super().positions
        empty: dict[ReferenceGenome, set[int]] = {"grch37": set(), "grch38": set(), "t2t": set()}
        return empty | {self._reference: {p for p in self._position if p}}

    def __len__(self) -> int:
        return len(self._position) if self._columns is not None else super().__len__()


def _are_sizes(sections: object) -> bool:
    """Whether a table's metadata gives the byte sizes of its three sections."""
    return (
        isinstance(sections, list)
        and len(sections) == len(SECTIONS)
        and all(type(size) is int and size >= 0 for size in sections)
    )


def _split(body: bytes, sizes: list[int]) -> list[bytes]:
    """A table's sections; ValueError if the body isn't as long as they are together."""
    if sum(sizes) != len(body):
        raise ValueError("it is damaged")
    ends = list(itertools.accumulate(sizes))
    return [body[end - size : end] for size, end in zip(sizes, ends, strict=True)]


def _parse_body(body: bytes, columns: tuple[str, ...] = COLUMNS) -> dict[str, list[str]]:
    """The columns of a section's rows; ValueError if they aren't whole."""
    fields = body.decode("utf-8").replace("\n", "\t").split("\t")
    width = len(columns)
    if fields.pop() or len(fields) % width or tuple(fields[:width]) != columns:
        raise ValueError("its rows aren't whole")
    return {name: fields[width + i :: width] for i, name in enumerate(columns)}


def _section(columns: tuple[str, ...], *values: list[Any]) -> bytes:
    """A section's text: its header, then a row for each entry of the columns' values."""
    lines = ["\t".join(columns)]
    lines += ["\t".join(map(str, row)) for row in zip(*values, strict=True)]
    return ("\n".join(lines) + "\n").encode("utf-8")


def _sites_sections(tree: Tree, db: SNPDatabase, reference: ReferenceGenome) -> list[bytes]:
    """The tree's sites on `reference` and the positions left out, as two sections."""
    sites = flatten(tree, *tree_sites(tree, db.markers(tree, reference)))
    number = {name: i for i, name in enumerate(tree.nodes)}
    left_out = [(number[name], pos) for name, found in sites.conflicts.items() for pos in found]
    return [
        _section(
            SITE_COLUMNS,
            sites.node.tolist(),
            sites.position.tolist(),
            sites.ancestral,
            sites.derived,
        ),
        _section(CONFLICT_COLUMNS, [n for n, _ in left_out], [p for _, p in left_out]),
    ]


def _parse_sites(sites: bytes, conflicts: bytes, tree_nodes: list[str]) -> FlatSites:
    """The sites two sections hold; ValueError if they aren't whole or name no such node."""
    found = _parse_body(sites, SITE_COLUMNS)
    node = np.array(found["node"], dtype=np.int64)
    if len(node) and not 0 <= int(np.min(node)) <= int(np.max(node)) < len(tree_nodes):
        raise ValueError("its sites aren't the tree's")
    left_out: dict[str, list[int]] = {}
    out = _parse_body(conflicts, CONFLICT_COLUMNS)
    for number, position in zip(out["node"], out["position"], strict=True):
        left_out.setdefault(tree_nodes[int(number)], []).append(int(position))
    return FlatSites(
        node=node,
        position=np.array(found["position"], dtype=np.int64),
        ancestral=found["ancestral"],
        derived=found["derived"],
        conflicts=left_out,
    )


def _table_rows(db: SNPDatabase, names: set[str]) -> tuple[bytes, int, ReferenceGenome]:
    """The rows of `db`'s SNPs in `names` (their header first), their count and their build."""
    kept = [snp for snp in db if snp.name in names]
    builds: list[ReferenceGenome] = [
        build
        for build in get_args(ReferenceGenome)
        if any(snp.get_position(build) is not None for snp in kept)
    ]
    if kept and len(builds) != 1:
        raise ValueError(f"its SNPs have positions on {len(builds)} reference builds, not one")
    build: ReferenceGenome = builds[0] if builds else "grch38"
    lines = ["\t".join(COLUMNS)]
    for snp in kept:
        row = (snp.name, str(snp.get_position(build)), snp.ancestral, snp.derived, snp.haplogroup)
        if any(c in field for field in row for c in "\t\n"):
            raise ValueError(f"SNP {snp.name!r} has a tab or line break in a field")
        lines.append("\t".join(row))
    return ("\n".join(lines) + "\n").encode("utf-8"), len(kept), build


def _write_table(
    table: Path, source: Path, db: SNPDatabase, tree: Tree, tree_sha256: str, seen: list[int]
) -> int:
    """
    Write the SNPs of `source` that `tree` names, and the tree's sites, to `table` (nothing
    if no SNP is kept); the count of SNPs.

    The table is written to a new temporary file beside it, which then replaces it.
    """
    snps, rows, reference = _table_rows(db, tree.snp_names())
    if not rows:
        return 0
    sections = [snps, *_sites_sections(tree, db, reference)]
    body = b"".join(sections)
    digest = hashlib.sha256(body).hexdigest()
    sizes = [len(section) for section in sections]
    trees = (tree_sha256, tree.content_sha256())
    stat = _unchanged(source, seen)
    metadata = _metadata_line(source, db, trees, rows, digest, reference, sizes, stat)
    _replace_table(table, metadata + body)
    return rows


def _replace_table(table: Path, content: bytes) -> None:
    """Write `content` to a new temporary file beside `table`, which then replaces it."""
    fd, name = tempfile.mkstemp(dir=table.parent, prefix=table.name + ".", suffix=".part")
    part = Path(name)
    try:
        with os.fdopen(fd, "wb") as out:
            out.write(content)
        part.chmod(0o666 & ~_umask())
        os.replace(part, table)
        _remove_stale_parts(table)
    finally:
        part.unlink(missing_ok=True)


def _metadata_line(
    source: Path,
    db: SNPDatabase,
    trees: tuple[str, str],
    rows: int,
    body_sha256: str,
    reference: ReferenceGenome,
    sections: list[int],
    source_stat: list[int] | None,
) -> bytes:
    """The table's first line, padded with spaces to METADATA_WIDTH bytes."""
    from yallhap import __version__

    meta = {
        "format": FORMAT_VERSION,
        "source": source.name,
        "source_sha256": db.source_sha256,
        "source_stat": source_stat,
        "tree_sha256": trees[0],
        "tree_content": trees[1],
        "yallhap": __version__,
        "lifted_from": db.lifted_from,
        "skipped": dict(db.skipped),
        "rows": rows,
        "reference": reference,
        "sections": sections,
        "body_sha256": body_sha256,
    }
    return _padded(meta)


def _padded(meta: dict[str, Any]) -> bytes:
    """A table's first line from its metadata, padded with spaces to METADATA_WIDTH bytes."""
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
