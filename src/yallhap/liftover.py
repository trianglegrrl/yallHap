"""
Build the GRCh37 and T2T SNP files by lifting the current GRCh38 one.

YBrowse regenerates its hg38 file daily, but its hg19 file has been frozen
since 2017-12-17 and holds about a tenth as many SNPs. The GRCh37 file is
therefore built from the hg38 one with UCSC's hg38ToHg19 chain, and the
T2T-CHM13v2 file with the T2T consortium's grch38-chm13v2 chain. Rows keep
their columns; seqid becomes the target's (hg19ChrY, t2tChrY), start/end the
lifted position, and source "liftover:<chain>", which is how a lifted file
is recognised when loaded.

Only sites with a single plus-strand hit on chrY are written. Checked
against the target sequence on 2026-10-28, plus-strand hits carried one of
the SNP's alleles at 99.83% (GRCh37) and 99.92% (T2T) of sites, but
complemented minus-strand hits only at 72% and 93%, so those are dropped
(on T2T they are the only sites of 99 of 43,264 tree nodes). Minus-strand
hits, several hits, hits on another contig and sites the chain doesn't
cover are all counted.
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
LIFTED_PREFIX = "liftover:"
LIFTED_SOURCE = LIFTED_PREFIX + "hg38ToHg19"

# Lift target -> (chain name, seqid written, output file)
TARGETS = {
    "grch37": ("hg38ToHg19", "hg19ChrY", "ybrowse_snps_grch37.csv"),
    "t2t": ("grch38-chm13v2", "t2tChrY", "ybrowse_snps_t2t.csv"),
}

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
        other_strand: Rows hitting the minus strand
        multiple: Rows hitting several places
        other_contig: Rows hitting a contig other than chrY
        invalid: Rows without a usable position
    """

    rows: int
    lifted: int
    unmapped: int
    other_strand: int
    multiple: int = 0
    other_contig: int = 0
    invalid: int = 0


def lift_ybrowse_to_grch37(hg38_csv: Path, chain: Path, dest: Path) -> LiftSummary:
    """Write a YBrowse-format GRCh37 CSV lifted from a GRCh38 one (see lift_ybrowse)."""
    return lift_ybrowse(hg38_csv, chain, dest, "grch37")


def lift_ybrowse(hg38_csv: Path, chain: Path, dest: Path, target: str) -> LiftSummary:
    """
    Write a YBrowse-format CSV for `target` lifted from a GRCh38 one.

    Args:
        hg38_csv: YBrowse snps_hg38.csv
        chain: GRCh38 -> target chain (plain or gzipped), as named in TARGETS
        dest: Output CSV; written to dest.part and moved into place when complete
        target: "grch37" or "t2t"

    Returns:
        LiftSummary with per-outcome row counts
    """
    from pyliftover import LiftOver

    chain_name, seqid, _ = TARGETS[target]
    lo = LiftOver(str(chain))
    counts = dict.fromkeys(
        ("rows", "lifted", "unmapped", "other_strand", "multiple", "other_contig", "invalid"), 0
    )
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
            outcome, lifted = _lift_row(lo, row, seqid, LIFTED_PREFIX + chain_name)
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


def _lift_row(
    lo: LiftOver, row: dict[str, str], seqid: str, source: str
) -> tuple[str, dict[str, str] | None]:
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
    if len(hits) != 1:
        return "multiple", None
    if hits[0][0] != "chrY":
        return "other_contig", None
    if hits[0][2] != "+":
        return "other_strand", None

    position = hits[0][1] + 1
    return "lifted", {
        **row,
        "seqid": seqid,
        "source": source,
        "start": str(position),
        "end": str(position + end - start),
    }
