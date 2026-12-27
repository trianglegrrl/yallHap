"""
A sample's calls at the tree's sites, as numbers into a table of distinct calls.

Most men have the same few thousand calls: the reference allele with this depth and that
quality. Each distinct call is one Variant in a CallTable (its position is 0, since it
stands for the call wherever it is seen), and a sample is an array with one number per
tree position. What an engine makes of a call is then worked out once per distinct call.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, replace

import numpy as np

from yallhap.config import DEFAULTS
from yallhap.filters import CallFilter, _meets
from yallhap.site_index import Array, SiteIndex
from yallhap.vcf import Variant, merge_split_records

NO_CALL = -1


class CallTable:
    """The distinct calls seen so far, numbered from 0."""

    def __init__(self) -> None:
        self.variants: list[Variant] = []
        self._number: dict[Variant, int] = {}
        self._joined: dict[tuple[int, ...], int] = {}

    def __len__(self) -> int:
        return len(self.variants)

    def add(self, variant: Variant) -> int:
        """The number of a call; its position is dropped."""
        if variant.position:
            variant = replace(variant, position=0)
        number = self._number.get(variant)
        if number is None:
            number = self._number[variant] = len(self.variants)
            self.variants.append(variant)
        return number

    def join(self, records: tuple[int, ...]) -> int:
        """The call that several records at one position make together (merge_split_records)."""
        number = self._joined.get(records)
        if number is None:
            merged = merge_split_records([self.variants[n] for n in records if n != NO_CALL])
            number = self._joined[records] = NO_CALL if merged is None else self.add(merged)
        return number


@dataclass(frozen=True)
class SampleCalls:
    """One sample's calls: where in an index's positions it has one, and each one's number."""

    at: Array  # the places in index.positions with a call, ascending
    numbers: Array  # the call number at each
    table: CallTable
    index: SiteIndex

    @classmethod
    def of(cls, numbers: Array, table: CallTable, index: SiteIndex) -> SampleCalls:
        """From a call number per position of the index, NO_CALL where there is none."""
        at = np.flatnonzero(numbers >= 0)
        return cls(at, numbers[at].astype(np.int64), table, index)

    def by_position(self) -> Array:
        """The call number at each of the index's positions, NO_CALL where there is none."""
        numbers = np.full(len(self.index.positions), NO_CALL, dtype=np.int64)
        numbers[self.at] = self.numbers
        return numbers

    def variants(self) -> dict[int, Variant]:
        """The calls as Variants by position, for code that works on those."""
        found = zip(self.index.positions[self.at].tolist(), self.numbers.tolist(), strict=True)
        return {pos: replace(self.table.variants[n], position=pos) for pos, n in found}

    def where(self, keep: Array) -> SampleCalls:
        """Only the calls whose number `keep` marks."""
        kept = keep[self.numbers]
        return replace(self, at=self.at[kept], numbers=self.numbers[kept])


class CallFlags:
    """A yes or no per call in a table, worked out for each call once."""

    def __init__(self, table: CallTable, test: Callable[[Variant], bool]) -> None:
        self._table = table
        self._test = test
        self._flags = np.zeros(0, dtype=bool)

    def get(self) -> Array:
        new = self._table.variants[len(self._flags) :]
        if new:
            found = np.fromiter(map(self._test, new), dtype=bool, count=len(new))
            self._flags = np.concatenate([self._flags, found])
        return self._flags


class TableFilter:
    """CallFilter on a sample's calls as numbers: `keep` gives what CallFilter.keep does."""

    def __init__(self, table: CallTable, call_filter: CallFilter) -> None:
        self._loose = call_filter.loose_if_paired
        self._may_pass = CallFlags(table, call_filter.may_pass)
        self._strict = CallFlags(
            table, lambda v: _meets(v, call_filter.min_depth, call_filter.min_quality)
        )
        self._paired = CallFlags(
            table,
            lambda v: v.depth is not None and v.quality is not None and v.called_allele is not None,
        )

    def keep(self, calls: SampleCalls) -> SampleCalls:
        """The calls one sample's classification uses."""
        kept = calls.where(self._may_pass.get())
        if not self._loose:
            return kept
        strict_flags, paired_flags = self._strict.get(), self._paired.get()
        numbers = kept.numbers
        paired = paired_flags[numbers]
        n_strict = int(np.count_nonzero(paired & strict_flags[numbers]))
        if n_strict >= DEFAULTS.paired_min_share * int(np.count_nonzero(paired)):
            return kept
        return kept.where(strict_flags)
