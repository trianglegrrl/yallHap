"""
Build the GRCh37 SNP file by lifting the current GRCh38 one.

YBrowse regenerates its hg38 file daily, but its hg19 file has been frozen
since 2017-12-17 and holds about a tenth as many SNPs. The GRCh37 file is
therefore built from the hg38 one with UCSC's hg38ToHg19 chain. Rows keep
their columns; seqid becomes hg19ChrY, start/end the lifted position, and
source LIFTED_SOURCE, which is how a lifted file is recognised when loaded.

Only sites with a single plus-strand hit on chrY are written: a minus-strand
hit would need its alleles reverse-complemented, and several hits make the
position ambiguous. Both are counted, as are sites the chain doesn't cover.
"""

from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pyliftover import LiftOver

# UCSC's GRCh38 -> hg19 chain (hg19 chrY is identical to GRCh37 chrY)
HG38_TO_HG19_CHAIN = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
    "hg38ToHg19.over.chain.gz",
)
LIFTED_SOURCE = "liftover:hg38ToHg19"
LIFTED_PREFIX = "liftover:"

# Date of YBrowse's last hg19 export, for the warning when it is still used
YBROWSE_HG19_FROZEN = "2017-12-17"

_GRCH38_SEQIDS = {"chry", "y", "hg38chry"}


@dataclass(frozen=True)
class LiftSummary:
    """
    Outcome of a lift.

    Attributes:
        rows: GRCh38 chrY rows read
        lifted: Rows written with a GRCh37 position
        unmapped: Rows the chain doesn't cover
        other_strand: Rows hitting the minus strand, several places or another contig
        invalid: Rows without a usable position
    """

    rows: int
    lifted: int
    unmapped: int
    other_strand: int
    invalid: int = 0


def lift_ybrowse_to_grch37(hg38_csv: Path, chain: Path, dest: Path) -> LiftSummary:
    """
    Write a YBrowse-format GRCh37 CSV lifted from a GRCh38 one.

    Args:
        hg38_csv: YBrowse snps_hg38.csv
        chain: GRCh38 -> hg19 chain (plain or gzipped)
        dest: Output CSV; written to dest.part and moved into place when complete

    Returns:
        LiftSummary with per-outcome row counts
    """
    from pyliftover import LiftOver

    lo = LiftOver(str(chain))
    counts = {"rows": 0, "lifted": 0, "unmapped": 0, "other_strand": 0, "invalid": 0}
    part = dest.with_name(dest.name + ".part")
    with open(hg38_csv, newline="") as src, open(part, "w", newline="") as out:
        reader = csv.DictReader(src)
        writer = csv.DictWriter(
            out,
            fieldnames=list(reader.fieldnames or []),
            quoting=csv.QUOTE_ALL,
            lineterminator="\n",
            extrasaction="ignore",
            restval="",
        )
        writer.writeheader()
        for row in reader:
            if (row.get("seqid") or "").strip().lower() not in _GRCH38_SEQIDS:
                continue
            counts["rows"] += 1
            outcome, lifted = _lift_row(lo, row)
            counts[outcome] += 1
            if lifted is not None:
                writer.writerow(lifted)
    os.replace(part, dest)
    return LiftSummary(**counts)


def is_lifted_file(path: Path) -> bool:
    """Whether a YBrowse CSV was written by lift_ybrowse_to_grch37 (checks its first row)."""
    try:
        with open(path, newline="") as f:
            first = next(csv.DictReader(f), None)
    except (OSError, csv.Error):
        return False
    return first is not None and (first.get("source") or "").startswith(LIFTED_PREFIX)


def _lift_row(lo: LiftOver, row: dict[str, str]) -> tuple[str, dict[str, str] | None]:
    """Outcome name and the lifted row (None unless lifted)."""
    try:
        start = int(row["start"])
        end = int(row.get("end") or start)
    except (KeyError, TypeError, ValueError):
        return "invalid", None

    # pyliftover uses 0-based coordinates
    hits = lo.convert_coordinate("chrY", start - 1)
    if not hits:
        return "unmapped", None
    if len(hits) != 1 or hits[0][0] != "chrY" or hits[0][2] != "+":
        return "other_strand", None

    position = hits[0][1] + 1
    return "lifted", {
        **row,
        "seqid": "hg19ChrY",
        "source": LIFTED_SOURCE,
        "start": str(position),
        "end": str(position + end - start),
    }
