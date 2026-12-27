"""
A VCF's calls at the tree's sites, read from its text, for many samples in one pass.

pysam gives a record's fields one Python object at a time, and most records aren't at a
tree site. Here a line is split only when its position is, and a sample's text (such as
"0:21:14:.") is parsed once for each distinct text and pair of alleles. Values are read
as pysam reads them. A BCF, or a VCF whose header or text isn't plain enough for that
(`NotPlain`), is read through pysam instead, by read_calls.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from itertools import islice
from pathlib import Path

import numpy as np
import pysam

from yallhap.calls import NO_CALL, CallTable
from yallhap.errors import InputError, parsing
from yallhap.site_index import Array, SiteIndex
from yallhap.vcf import VCFReader, _variant

# Header types under which the text of GT, AD, DP and GQ reads as whole numbers
_PLAIN_TYPES = {"GT": "String", "AD": "Integer", "DP": "Integer", "GQ": "Integer"}
_LINES_AT_ONCE = 4096
_MAX_DIGITS = 9  # longer numbers may not fit htslib's 32 bits


class NotPlain(Exception):
    """This file's text needs pysam to be read as pysam reads it."""


def _number(text: str) -> int | None:
    if text == ".":
        return None
    if text.isascii() and text.isdigit() and len(text) <= _MAX_DIGITS:
        return int(text)
    raise NotPlain(text)


def _genotype(text: str, n_alts: int) -> tuple[int | None, ...]:
    alleles = tuple(_number(a) for a in text.replace("|", "/").split("/"))
    if any(a is not None and a > n_alts for a in alleles):
        raise NotPlain(text)  # an allele the record doesn't have: pysam gives it as missing
    return alleles


class _SampleTexts(dict[str, int]):
    """Sample text -> call number, for records with one REF, ALT and FORMAT."""

    def __init__(self, table: CallTable, ref: str, alt: str, fmt: str, known: set[str]) -> None:
        super().__init__()
        self._table = table
        self._ref = ref
        self._alts = () if alt == "." else tuple(alt.split(","))
        self._keys = fmt.split(":")
        undeclared = (_PLAIN_TYPES.keys() & self._keys) - known
        if undeclared or len(set(self._keys)) != len(self._keys):
            raise NotPlain(fmt)
        if "GT" in self._keys[1:] or "" in self._alts or not (ref + alt + fmt).isascii():
            raise NotPlain(f"{ref} {alt} {fmt}")  # pysam reads none of these as the text shows

    def __missing__(self, text: str) -> int:
        values = text.split(":")
        if len(values) > len(self._keys):
            raise NotPlain(text)
        by_key = dict(zip(self._keys, values, strict=False))
        gt, ad, dp, gq = (by_key.get(k) for k in ("GT", "AD", "DP", "GQ"))
        variant = _variant(
            0,
            self._ref,
            self._alts,
            None if gt is None else _genotype(gt, len(self._alts)),
            None if ad is None else tuple(_number(n) for n in ad.split(",")),
            None if dp is None else _number(dp),
            None if gq is None else _number(gq),
        )
        number = self[text] = self._table.add(variant)
        return number


def _declared(header: pysam.VariantHeader) -> set[str]:
    """Which of GT, AD, DP and GQ the header declares, each with a type the text shows."""
    found = set()
    for name, kind in _PLAIN_TYPES.items():
        declared = header.formats.get(name)
        if declared is None:
            continue
        if declared.type != kind or (name in ("DP", "GQ") and str(declared.number) != "1"):
            raise NotPlain(f"{name} is {declared.type}, Number={declared.number}")
        found.add(name)
    return found


def _index_of(path: Path) -> Path:
    """The file's index where tabix and bcftools write it: .csi before .tbi, as htslib looks."""
    for suffix in (".csi", ".tbi"):
        index = path.with_name(path.name + suffix)
        if index.exists():
            return index
    raise NotPlain(f"{path} has its index under another name")


# A position as every reader takes it: digits, the first not 0
_PLAIN_POSITION = re.compile(r"[1-9][0-9]*", re.ASCII).fullmatch


def _lines(path: Path, chrom: str) -> Iterator[str]:
    """
    A contig's lines. Only pysam's reading is inside parsing(): see yallhap.errors.

    Latin-1 gives every byte a character, so text outside the fields that are read,
    an INFO value say, can be in any encoding; the fields that are read must be ASCII.
    """
    index = _index_of(path)
    with parsing():
        lines = pysam.TabixFile(str(path), index=str(index), encoding="latin-1")
    with lines:
        if chrom not in lines.contigs:
            raise NotPlain(f"{chrom} isn't in the index")
        with parsing():
            found = lines.fetch(chrom)
        while True:
            with parsing():
                some = list(islice(found, _LINES_AT_ONCE))
            if not some:
                return
            yield from some


def _read_text(
    path: Path,
    chrom: str,
    declared: set[str],
    columns: Sequence[int],
    index: SiteIndex,
    table: CallTable,
) -> Array:
    """The call numbers, positions by samples, from the text of a tabix-indexed VCF."""
    at = index.at
    single = 9 + columns[0] if len(columns) == 1 else None
    last = 10 + max(columns)
    in_order = list(columns) == list(range(len(columns)))
    start = len(chrom) + 1  # where a line's position is
    texts: dict[tuple[str, str, str], _SampleTexts] = {}
    grid = np.full((len(index.positions), len(columns)), NO_CALL, dtype=np.int32)
    repeats: dict[int, list[list[int]]] = {}
    seen = bytearray(len(index.positions))
    for line in _lines(path, chrom):
        position = line[start : line.find("\t", start)]
        try:
            row = at.get(int(position))
        except ValueError:
            raise NotPlain("a position that isn't a number") from None
        if row is None:
            continue
        if not _PLAIN_POSITION(position):
            raise NotPlain("a position written another way than in digits")
        fields = line.split("\t", last)
        if len(fields) < last:
            raise NotPlain("a short line")
        key = (fields[3], fields[4], fields[8])
        known = texts.get(key)
        if known is None:
            known = texts[key] = _SampleTexts(table, *key, declared)
        if single is not None:
            numbers = [known[fields[single]]]
        elif in_order:
            numbers = [known[text] for text in fields[9:last]]
        else:
            numbers = [known[fields[9 + c]] for c in columns]
        if seen[row]:
            repeats.setdefault(row, [grid[row].tolist()]).append(numbers)
        else:
            seen[row] = 1
            grid[row] = numbers
    join_repeats(grid, repeats, table)
    return grid


def join_repeats(grid: Array, repeats: dict[int, list[list[int]]], table: CallTable) -> None:
    """Join the records of each position that has several, for each sample."""
    for row, records in repeats.items():
        grid[row] = [table.join(numbers) for numbers in zip(*records, strict=True)]


def _read_pysam(path: Path, samples: Sequence[str], index: SiteIndex, table: CallTable) -> Array:
    """
    The same call numbers through pysam's records.

    Each read opens the file anew: pysam chooses a file's samples once, before it fetches.
    """
    with VCFReader(path) as reader:
        records = _pysam_records(reader, samples, index, table)
    grid = np.full((len(index.positions), len(samples)), NO_CALL, dtype=np.int32)
    for row, found in records.items():
        if len(found) == 1:
            grid[row] = found[0]
    join_repeats(grid, {row: r for row, r in records.items() if len(r) > 1}, table)
    return grid


def _pysam_records(
    reader: VCFReader, samples: Sequence[str], index: SiteIndex, table: CallTable
) -> dict[int, list[list[int]]]:
    """Each tree site's records, as one call number per sample."""
    column = {name: i for i, name in enumerate(samples)}
    records: dict[int, list[list[int]]] = {}
    for groups in reader.iter_sample_calls(list(samples), index.at):
        numbers = [NO_CALL] * len(samples)
        for variant, names in groups:
            number = table.add(variant)
            for name in names:
                numbers[column[name]] = number
        records.setdefault(index.at[groups[0][0].position], []).append(numbers)
    return records


def read_calls(
    reader: VCFReader, samples: Sequence[str], index: SiteIndex, table: CallTable
) -> Array:
    """
    The call numbers of `samples` (each in the VCF, none twice), positions by samples.

    Records that share a position are joined (merge_split_records); no filter is applied.
    """
    if not samples:
        return np.full((len(index.positions), 0), NO_CALL, dtype=np.int32)
    at = {name: i for i, name in enumerate(reader.samples)}
    if missing := [s for s in samples if s not in at]:
        raise InputError(f"Sample {missing[0]} not found in VCF")
    if reader.is_text:
        try:
            columns = [at[s] for s in samples]
            return _read_text(
                reader.path, reader.y_chrom, _declared(reader.header), columns, index, table
            )
        except NotPlain:
            pass
    return _read_pysam(reader.path, samples, index, table)
