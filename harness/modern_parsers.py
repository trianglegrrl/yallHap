"""
Read each tool's output for `hk` in the `modern` analysis: three sets of present-day men
(harness/data/modern-phase3.samples, modern-g1kg.samples and modern-hgdp.samples).

The outputs are the ones of the `pairs` analysis and are read by its functions
(harness/pairs_parsers.py, harness/parsers.py): yallHap's table of `yallhap batch`, and for
yhaplo, HaploGrouper and Yleaf the tool's own output with the `placed.tsv` that
harness/place_calls.py left beside it, which must be whole and must hold the tool's own
rows, man by man and in order. A call the placement could put only at a major haplogroup
or nowhere goes to `hk` as a call no mapping can place, and the root of a tool's own tree
as no call.

What differs is the sample list. One tool entry runs on all three sets, and `hk` gives a
parser the output and nothing else, so a parser here cannot know which set it reads. It
requires the ids to be exactly the men of one of the three sets, each once. `hk` then
compares them with the sample list of the config's dataset, which is the check that can
tell one set from another: the men of the second set are all men of the first.

Messages give counts, never an id or a call. Standard library only; nothing here imports
yallhap.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from harness.pairs_parsers import (
    read_haplogrouper_placed,
    read_yhaplo_placed,
    read_yleaf_placed,
)
from harness.parsers import OutputError, Row, read_yallhap

_DATA = Path(__file__).parent / "data"
SAMPLE_LISTS = tuple(_DATA / f"modern-{name}.samples" for name in ("phase3", "g1kg", "hgdp"))


def sample_sets() -> tuple[frozenset[str], ...]:
    """The men of each set, as `hk` reads a sample list: the non-empty lines."""
    found = []
    for path in SAMPLE_LISTS:
        lines = path.read_text(encoding="utf-8").splitlines()
        found.append(frozenset(line.strip() for line in lines if line.strip()))
    return tuple(found)


def of_one_set(rows: Sequence[Row]) -> list[Row]:
    """The rows, if their ids are exactly the men of one of the three sets, each once."""
    seen = Counter(sample for sample, _, _ in rows)
    repeated = sum(1 for count in seen.values() if count > 1)
    if repeated or frozenset(seen) not in sample_sets():
        raise OutputError(
            f"the ids are the men of none of the sets: {len(seen)} ids, {repeated} repeated"
        )
    return list(rows)


def parse_yallhap(path: Path) -> list[Row]:
    return of_one_set(read_yallhap(Path(path)))


def parse_yhaplo(path: Path) -> list[Row]:
    return of_one_set(read_yhaplo_placed(Path(path)))


def parse_haplogrouper(path: Path) -> list[Row]:
    return of_one_set(read_haplogrouper_placed(Path(path)))


def parse_yleaf(path: Path) -> list[Row]:
    return of_one_set(read_yleaf_placed(Path(path)))
