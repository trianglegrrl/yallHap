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
import gzip
import json
import os
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from yallhap.errors import InputError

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

# sha256 of the published chains. A file already on disk is checked against
# these, not just found: yallHap 1.x saved the reversed CHM13 -> GRCh38 chain
# under the name grch38-chm13v2.chain.
CHAIN_SHA256 = {
    "hg38ToHg19.over.chain.gz": "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1",
    "grch38-chm13v2.chain": "2a4086a9fda2cbc035ac354b5034dd5fd89f45c1213e046b55ab1b9aaf7b5d2b",
    "hg19-chm13v2.chain": "63516480fe3b752c35b9e9e08df550c4e595975104a83ccae4716db4cade8b5c",
}

# chrY length in each build, which identifies the build at either end of a chain
CHRY_LENGTH: dict[str, int] = {"grch37": 59373566, "grch38": 57227415, "t2t": 62460029}
BUILD_LABEL = {"grch37": "GRCh37/hg19", "grch38": "GRCh38/hg38", "t2t": "T2T-CHM13v2"}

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

    Raises:
        ValueError: If the chain doesn't map chrY from GRCh38 to `target`
    """
    from pyliftover import LiftOver

    check_chain(chain, "grch38", target)
    chain_name, seqid, _ = TARGETS[target]
    try:
        lo = LiftOver(str(chain))
    except (EOFError, gzip.BadGzipFile, UnicodeDecodeError, zlib.error) as e:
        raise InputError(f"Chain {chain.name} is truncated or corrupt: {e}") from e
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


def check_chain(chain: Path, source: str, target: str) -> None:
    """
    Raise ValueError unless `chain` maps chrY from `source` to `target`.

    The builds are recognised by the chrY lengths in the first chrY-to-chrY
    chain. Plain and gzipped chains are both read.
    """
    sizes = _chry_chain_sizes(chain)
    if sizes is None:
        raise InputError(f"Chain {chain.name} has no chrY chain")
    source_len, target_len = sizes
    if source_len != CHRY_LENGTH[source]:
        raise InputError(
            f"Chain {chain.name} has the wrong direction or source: its source chrY is "
            f"{source_len:,} bp, but {BUILD_LABEL[source]} chrY is {CHRY_LENGTH[source]:,} bp. "
            f"Use the {BUILD_LABEL[source]} to {BUILD_LABEL[target]} chain."
        )
    if target_len != CHRY_LENGTH[target]:
        raise InputError(
            f"Chain {chain.name} maps to the wrong build: its target chrY is {target_len:,} bp, "
            f"but {BUILD_LABEL[target]} chrY is {CHRY_LENGTH[target]:,} bp."
        )


def _chry_chain_sizes(chain: Path) -> tuple[int, int] | None:
    """(source, target) chrY sizes from the first chrY-to-chrY chain header, if any."""
    with chain.open("rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    try:
        with opener(chain, "rt") as f:
            for line in f:
                fields = line.split()
                if (
                    len(fields) > 8
                    and fields[0] == "chain"
                    and fields[2] in ("chrY", "Y")
                    and fields[7] in ("chrY", "Y")
                ):
                    return int(fields[3]), int(fields[8])
    except (EOFError, gzip.BadGzipFile, UnicodeDecodeError, zlib.error) as e:
        raise InputError(f"Chain {chain.name} is truncated or corrupt: {e}") from e
    return None


def unpublished_chain(lifted: Path) -> str | None:
    """
    The chain a lifted file was built from, when it isn't the published one.

    Reads the file's record in MANIFEST.json beside it (written by 'yallhap
    download'). Returns None when there is no readable record.
    """
    try:
        manifest = json.loads((lifted.parent / "MANIFEST.json").read_text())
    except (OSError, ValueError):
        return None
    entry = manifest.get(lifted.name) if isinstance(manifest, dict) else None
    derived = entry.get("derived_from") if isinstance(entry, dict) else None
    if not isinstance(derived, dict):
        return None
    for rel, sha256 in derived.items():
        pin = CHAIN_SHA256.get(Path(rel).name)
        if pin is not None and sha256 != pin:
            return str(rel)
    return None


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
