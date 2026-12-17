"""
A cheap check that a bgzip-compressed input (VCF.gz, BCF, BAM) is complete.

A bgzip file ends with a fixed empty block. Without it the file was cut short, by an
interrupted download or copy, and pysam would fail on it only once reading began, and
as an OSError the CLI cannot tell from a bug. Checking the last 28 bytes catches it
before any reference data loads.
"""

from __future__ import annotations

from pathlib import Path

from yallhap.errors import InputError

GZIP_MAGIC = b"\x1f\x8b"
# The empty block every bgzip file ends with (SAM/BAM format specification, 4.1.2)
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
# A bgzip block's gzip header sets FEXTRA, for its "BC" subfield; plain gzip does not
BGZF_HEADER = bytes.fromhex("1f8b0804")


def require_complete(path: Path) -> None:
    """
    Raise ValueError if `path` is gzip-compressed but not a complete bgzip file.

    A file that isn't gzip-compressed at all (a plain-text VCF) isn't checked.
    """
    path = Path(path)
    with path.open("rb") as f:
        head = f.read(len(BGZF_HEADER))
        if not head.startswith(GZIP_MAGIC):
            return
        if head != BGZF_HEADER:
            raise InputError(
                f"{path} is gzip- but not bgzip-compressed; recompress it with "
                f"'gunzip -c {path} | bgzip > out.gz' and index that"
            )
        size = f.seek(0, 2)
        if size >= len(BGZF_EOF):
            f.seek(size - len(BGZF_EOF))
            if f.read() == BGZF_EOF:
                return
    raise InputError(
        f"{path} is truncated: it lacks the end-of-file block every bgzip file ends with. "
        "Download or copy it again"
    )
