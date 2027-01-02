#!/usr/bin/env python3
"""
List the men, the labels and the two-depth pairs of the `modern` analysis (harness/bench.toml).

Three sets of present-day men, each with a released table of results:

    phase3   results/1kg_phase3/calls.tsv         1000 Genomes Phase 3 chrY, about 4x
    g1kg     results/gnomad_v312_1kg/calls.tsv    the same men in gnomAD v3.1.2, about 30x
    hgdp     results/gnomad_v312_hgdp/calls.tsv   HGDP men in gnomAD v3.1.2

A table has one row for each man who was scored: a man of the file whose label yallHap's
`LabelResolver.resolve` (src/yallhap/evaluation.py) could put on a node of the YFull
tree. The `label` column is the label as its source gave it and `label_node` is that
node. The label written here is the node, so a man is scored against the node the
released results scored him against, and no second rule places the label again.

The Phase 3 file and the prepared HGDP files hold more men than were scored: the men whose
label has no node. Every tool calls them too, and a sample list must name every man of a
file, so the men of those two files are given, one id a line (`bcftools query -l <file>`).
A list is accepted only if it holds every labelled man, and as many others as the
table's summary.json counts as left out for a label without a node. The g1kg files hold
the scored men alone.

Writes seven files into --out, and overwrites none:

    modern-<set>.samples          the men of the file, sorted
    modern-<set>.labels.tsv       man, tab, the node of his label; scored men, sorted
    modern-two-depths.pairs.tsv   man, tab, the same man: his call at about 4x against his
                                  call at about 30x, for every man of g1kg

Standard library only. Usage:

    python3 -I scripts/make_modern.py --results results \\
        --phase3-men phase3.men --hgdp-men hgdp.men --out harness/data
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

TABLES = {"phase3": "1kg_phase3", "g1kg": "gnomad_v312_1kg", "hgdp": "gnomad_v312_hgdp"}
COLUMNS = ("sample", "label", "label_node")
PAIRS_NAME = "modern-two-depths.pairs.tsv"
# an id `hk` accepts: it becomes a file name
_ID = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9._-]{0,99}$")


def read_labels(table: Path) -> dict[str, str]:
    """Each scored man's label node, from the `sample` and `label_node` columns."""
    with open(table, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in COLUMNS if name not in (reader.fieldnames or ())]
        if missing:
            raise ValueError(f"{table}: no column named {', '.join(missing)}")
        rows = []
        for number, row in enumerate(reader, start=2):
            if not all((row[name] or "").strip() for name in COLUMNS):
                raise ValueError(f"{table}: line {number}: no sample, no label or no node")
            rows.append((row["sample"].strip(), row["label_node"].strip()))
    if not rows:
        raise ValueError(f"{table}: no rows")
    labels = dict(rows)
    if len(labels) != len(rows):
        raise ValueError(f"{table}: a sample has more than one row")
    return labels


def read_unmapped(summary: Path) -> int:
    """How many men of the file the results left out because their label has no node."""
    try:
        count = json.loads(summary.read_text(encoding="utf-8"))["exclusions"]["label_unmapped"]
    except (KeyError, TypeError, json.JSONDecodeError) as error:
        raise ValueError(f"{summary}: no exclusions.label_unmapped") from error
    if not isinstance(count, int) or isinstance(count, bool) or count < 0:
        raise ValueError(f"{summary}: exclusions.label_unmapped is not a count")
    return count


def read_ids(path: Path) -> list[str]:
    """The non-empty lines of a list, as `hk` reads a sample list."""
    lines = path.read_text(encoding="utf-8").splitlines()
    return [line.strip() for line in lines if line.strip()]


def file_men(listed: Iterable[str], labels: Mapping[str, str], unmapped: int) -> tuple[str, ...]:
    """The men of a file, sorted, if the list fits the results table: every labelled man,
    and `unmapped` men without a label."""
    ids = list(listed)
    if any(not _ID.match(name) for name in ids):
        raise ValueError("the list of men holds a line that is not an id `hk` accepts")
    if any(count > 1 for count in Counter(ids).values()):
        raise ValueError("the list of men names a man more than once")
    men = set(ids)
    absent = len(set(labels) - men)
    if absent:
        raise ValueError(f"{absent} labelled men are not in the list of the file's men")
    others = len(men) - len(labels)
    if others != unmapped:
        raise ValueError(
            f"the list has {others} without a label, and the results left out {unmapped} "
            "for a label without a node"
        )
    return tuple(sorted(men))


def depth_pairs(shallow: Mapping[str, str], deep: Mapping[str, str]) -> tuple[tuple[str, str], ...]:
    """(man, man) for every man of the deeper set, who must be a man of the shallower set
    with the same label node: the two sets are the same men sequenced twice."""
    other = sum(1 for man, node in deep.items() if shallow.get(man) != node)
    if other:
        raise ValueError(
            f"{other} of the deeper set's men are not in the shallower set with the same node"
        )
    return tuple((man, man) for man in sorted(deep))


def _lines(rows: Iterable[Sequence[str]]) -> str:
    return "".join("\t".join(row) + "\n" for row in rows)


def files(results: Path, listed: Mapping[str, Sequence[str] | None]) -> dict[str, str]:
    """The text of each file, by name. `listed` gives the men of each set's file, or None
    where the file holds the scored men alone."""
    found: dict[str, str] = {}
    labels: dict[str, dict[str, str]] = {}
    for name, folder in TABLES.items():
        labels[name] = read_labels(results / folder / "calls.tsv")
        unmapped = read_unmapped(results / folder / "summary.json")
        given = listed[name]
        men = file_men(labels[name] if given is None else given, labels[name], unmapped)
        found[f"modern-{name}.samples"] = _lines([man] for man in men)
        found[f"modern-{name}.labels.tsv"] = _lines(sorted(labels[name].items()))
    found[PAIRS_NAME] = _lines(depth_pairs(labels["phase3"], labels["g1kg"]))
    return found


def _write_new(folder: Path, texts: Mapping[str, str]) -> None:
    """All the files or none: nothing is written where one of them exists."""
    existing = sorted(name for name in texts if (folder / name).exists())
    if existing:
        raise ValueError(f"{folder / existing[0]} exists and is not overwritten")
    for name, text in texts.items():
        with open(folder / name, "x", encoding="utf-8") as handle:  # "x": never overwrite
            handle.write(text)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--results", type=Path, required=True, help="the results folder")
    parser.add_argument("--phase3-men", type=Path, required=True, help="the Phase 3 file's men")
    parser.add_argument("--hgdp-men", type=Path, required=True, help="the HGDP files' men")
    parser.add_argument("--out", type=Path, required=True, help="directory to write into")
    args = parser.parse_args(argv)
    try:
        listed = {
            "phase3": read_ids(args.phase3_men),
            "g1kg": None,
            "hgdp": read_ids(args.hgdp_men),
        }
        texts = files(args.results, listed)
        _write_new(args.out, texts)
    except (OSError, ValueError) as error:
        print(f"make_modern: {error}", file=sys.stderr)
        return 1
    for name in TABLES:
        men = texts[f"modern-{name}.samples"].count("\n")
        labelled = texts[f"modern-{name}.labels.tsv"].count("\n")
        print(f"{name}: {men} men, {labelled} labelled")
    print(f"{PAIRS_NAME}: {texts[PAIRS_NAME].count(chr(10))} pairs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
