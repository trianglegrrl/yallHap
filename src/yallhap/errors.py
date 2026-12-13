"""InputError: the input, not yallHap, is at fault (Decision 23).

The CLI reports an InputError as invalid input (exit 11) and every other
exception as an internal error (99). It subclasses ValueError, so code that
catches ValueError around yallHap's checks still catches it.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager


class InputError(ValueError):
    """An input file or value can't be used: say what is wrong with it."""


@contextmanager
def parsing() -> Iterator[None]:
    """
    Report a parser's ValueError raised inside as InputError, keeping its message.

    It wraps only the calls that parse input, so a ValueError from yallHap's own
    code stays an internal error: pysam opening a VCF or BAM and reading VCF
    records (not turning a record into a Variant), and decoding a SNP database
    CSV and reading its positions with int(). The CLI's _load_tree is broader:
    a tree's structure is checked as it is built, so any ValueError, KeyError,
    TypeError or AttributeError from Tree.from_json is reported as InputError.
    """
    try:
        yield
    except InputError:
        raise
    except ValueError as e:
        raise InputError(str(e)) from e
