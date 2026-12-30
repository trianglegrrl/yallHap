"""
What the yallhap commands share: exit codes, input loading and safe output writes.
"""

from __future__ import annotations

import os
import sys
import traceback
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import NoReturn, TextIO

import click

from yallhap.config import DEFAULTS
from yallhap.errors import InputError
from yallhap.liftover import (
    YBROWSE_HG19_FROZEN,
)
from yallhap.snp_table import load_for_tree
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

# A BAM this large is worth a hint that threads would read it sooner
LARGE_BAM_BYTES = 100_000_000


def _hint_bam_threads(paths: Iterable[Path], hint: str) -> None:
    """Print `hint` once if any of these BAMs, each read with one thread, is large."""
    for path in paths:
        try:
            large = path.stat().st_size >= LARGE_BAM_BYTES
        except OSError:  # reading the file reports it
            continue
        if large:
            click.echo(f"Tip: {hint}", err=True)
            return


def _is_bam_file(path: Path) -> bool:
    """
    Check if a file is a BAM file based on extension.

    Args:
        path: Path to check

    Returns:
        True if file has .bam extension (case-insensitive)
    """
    return path.suffix.lower() == ".bam"


def _load_tree(path: Path) -> Tree:
    """Load the tree; a file that isn't a YFull tree is invalid input, named in the message."""
    try:
        return Tree.from_json(path)
    except (ValueError, KeyError, TypeError, AttributeError) as e:
        raise InputError(f"{path} is not a YFull tree JSON file: {e}") from e


def _load_snp_database(
    path: Path, tree: Tree | None = None, snp_table: Path | None = None
) -> SNPDatabase:
    """
    Load a SNP database (see SNPDatabase.load), warning about YBrowse's frozen hg19 export.

    Args:
        path: Path to SNP database file
        tree: The tree it is used with: loads only the SNPs it names, from the table
            kept beside the file (see yallhap.snp_table)
        snp_table: Where the table is kept instead (--snp-table), with a tree

    Returns:
        Populated SNPDatabase instance
    """
    if tree is None:
        db = SNPDatabase.load(path)
    else:
        db = load_for_tree(path, tree, table=snp_table, on_unwritten=_table_not_written)
    if db.positions["grch37"] and db.lifted_from is None:
        click.echo(
            f"Warning: {path.name} is YBrowse's hg19 export, frozen on {YBROWSE_HG19_FROZEN} "
            f"({len(db.positions['grch37']):,} positions). Run 'yallhap download' to build "
            "current GRCh37 positions lifted from YBrowse's GRCh38 file.",
            err=True,
        )
    return db


def _table_not_written(table: Path, error: Exception) -> None:
    click.echo(
        f"Note: can't write the SNP table in {table.parent} ({error}), so every run will "
        "load the whole SNP database (about 10 s). Pass --snp-table to keep it elsewhere.",
        err=True,
    )


snp_table_option = click.option(
    "--snp-table",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Where the table of the tree's SNPs from --snp-db is kept: used if current, else "
    "written there, and an error if it can't be (beside --snp-db it is skipped instead) "
    "[default: beside --snp-db]",
)


def _filter_options(
    ancient: bool, min_depth: int, min_quality: int
) -> tuple[int | None, int | None]:
    """
    The depth and quality minimums to classify with: explicit values, or None for the
    classifier's own defaults. They are relaxed for ancient DNA.

    Typical ancient samples have depth 1-3 at most sites, so the modern
    defaults (10 and 20) would discard almost every call.
    """
    ctx = click.get_current_context()
    default = click.core.ParameterSource.DEFAULT
    if not ancient:
        return (
            None if ctx.get_parameter_source("min_depth") is default else min_depth,
            None if ctx.get_parameter_source("min_quality") is default else min_quality,
        )
    if ctx.get_parameter_source("min_depth") is default:
        min_depth = DEFAULTS.ancient_min_depth
        click.echo(
            f"Note: Using min-depth={min_depth} for ancient mode (override with --min-depth)",
            err=True,
        )
    if ctx.get_parameter_source("min_quality") is default:
        min_quality = DEFAULTS.ancient_min_quality
        click.echo(
            f"Note: Using min-quality={min_quality} for ancient mode "
            "(override with --min-quality)",
            err=True,
        )
    return min_depth, min_quality


EXIT_NO_CALL = 1  # classify
EXIT_FILES_FAILED = 1  # batch
EXIT_FILE_NOT_FOUND = 10
EXIT_INVALID_INPUT = 11
EXIT_INTERNAL = 99
EXIT_INTERRUPTED = 130

# The Bayesian engine's sequencing error rate: above 0, below 0.5 (BayesianClassifier)
ERROR_RATE = click.FloatRange(min=0.0, max=0.5, min_open=True, max_open=True)

EXIT_CODES_HELP = """\b
Exit codes:
  0    success
  1    classify: no call (NA); batch: at least one file failed
  2    usage error, including a path that doesn't exist or can't be written
  10   a file needed while running is missing (e.g. the T2T chains)
  11   invalid input: a bad VCF/BAM, tree, SNP database, bundle or liftover chain;
       wrong build or sample
  99   internal error (rerun with --debug for the traceback)
  130  interrupted (Ctrl-C)
"""


def _refuse_max_tolerance(max_tolerance: int | None) -> None:
    """--max-tolerance counted ancestral calls; its replacement tests them, so the number can't carry over."""
    if max_tolerance is not None:
        raise click.UsageError(
            "--max-tolerance was replaced in 2.2 by --branch-p-value: heuristic --ancient now "
            "drops a haplogroup when a branch of its path has ancestral calls that are "
            "improbable at an error rate of 0.05 (default P < 0.001), not when it has more than a "
            "fixed number. Remove --max-tolerance, or set --branch-p-value."
        )


def _exit_on_error(error: BaseException) -> NoReturn:
    """Report an error from a command and exit with its code (see EXIT_CODES_HELP)."""
    if isinstance(error, click.ClickException):
        raise error
    if isinstance(error, KeyboardInterrupt):
        raise error  # the group reports it (_Main.invoke)
    if isinstance(error, FileNotFoundError):
        code, message = EXIT_FILE_NOT_FOUND, f"File not found: {error}"
    elif isinstance(error, InputError):
        code, message = EXIT_INVALID_INPUT, f"Invalid input: {error}"
    else:
        code, message = EXIT_INTERNAL, f"{type(error).__name__}: {error}"
    ctx = click.get_current_context(silent=True)
    if ctx is not None and ctx.find_root().params.get("debug"):
        traceback.print_exception(error, file=sys.stderr)
    click.echo(f"Error: {message}", err=True)
    sys.exit(code)


# T2T consortium chains from GRCh38 / hg19 to CHM13v2 (see `yallhap download --t2t`)
T2T_CHAINS = {
    "grch38": (
        "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/"
        "v1_nflo/grch38-chm13v2.chain",
        "grch38-chm13v2.chain",
    ),
    "grch37": (
        "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/"
        "v1_nflo/hg19-chm13v2.chain",
        "hg19-chm13v2.chain",
    ),
}

data_dir_option = click.option(
    "--data-dir",
    "data_dir",
    type=click.Path(file_okay=False, path_type=Path),
    envvar="YALLHAP_DATA",
    default=Path("data"),
    help="Directory of files from 'yallhap download' (ISOGG list, liftover chains) "
    "[env: YALLHAP_DATA; default: ./data]",
)


INDEX_SUFFIXES = (".tbi", ".csi", ".bai", ".crai")


def _read_paths(paths: Iterable[Path | None]) -> list[Path]:
    """The files a command reads: each path given, and any index beside it."""
    found = []
    for path in paths:
        if path is None:
            continue
        found.append(path)
        found.extend(Path(f"{path}{suffix}") for suffix in INDEX_SUFFIXES)
        found.extend(path.with_suffix(suffix) for suffix in (".bai", ".crai"))
    return [p for p in found if p.exists()]


def _check_writable(
    output: Path | None, option: str = "--output", reads: Iterable[Path | None] = ()
) -> None:
    """
    Fail before the run if the output can't be created or overwritten, or is a file
    the command reads (an input, its index, the tree or a database).
    """
    if output is None:
        return
    hint = f"'{option}'"
    if output.exists():
        for path in _read_paths(reads):
            if os.path.samefile(output, path):
                raise click.BadParameter(
                    f"{output} is a file this command reads; give the output its own path",
                    param_hint=hint,
                )
    if output.is_dir():
        raise click.BadParameter(f"{output} is a directory", param_hint=hint)
    parent = output.parent if str(output.parent) else Path(".")
    if not parent.is_dir():
        raise click.BadParameter(f"directory {parent} does not exist", param_hint=hint)
    if output.exists() and not os.access(output, os.W_OK):
        raise click.BadParameter(f"{output} is not writable", param_hint=hint)
    # Outputs are written as <output>.part beside the output, then renamed
    if not os.access(parent, os.W_OK):
        raise click.BadParameter(f"directory {parent} is not writable", param_hint=hint)


@contextmanager
def _atomic_write(path: Path) -> Iterator[TextIO]:
    """
    Write to path.part and rename it over path when done, so a failed or interrupted
    write leaves any old file whole and no partial one behind.
    """
    # Write through a symlinked output to its target, and keep an old file's mode
    path = path.resolve() if path.is_symlink() else path
    part = path.with_name(path.name + ".part")
    try:
        with open(part, "w") as f:
            yield f
        if path.exists():
            os.chmod(part, path.stat().st_mode & 0o7777)
        os.replace(part, path)
    finally:
        part.unlink(missing_ok=True)


def _prepare_t2t_database(snp_db: SNPDatabase, data_dir: Path) -> SNPDatabase:
    """
    Prepare SNP database for T2T reference by computing liftover positions.

    Uses the chains in <data_dir>/liftover/ written by 'yallhap download --t2t'.

    Args:
        snp_db: SNP database with GRCh38/GRCh37 positions
        data_dir: Directory of downloaded reference files

    Returns:
        SNP database with T2T positions computed

    Raises:
        FileNotFoundError: If chain files are not found
    """
    if snp_db.positions["t2t"]:
        # A T2T file from 'yallhap download --t2t' is used as it is
        return snp_db
    chain_dir = data_dir / "liftover"
    grch38_chain = chain_dir / T2T_CHAINS["grch38"][1]
    grch37_chain = chain_dir / T2T_CHAINS["grch37"][1]
    if not grch38_chain.exists() and not grch37_chain.exists():
        raise FileNotFoundError(
            f"T2T liftover chains not found in {chain_dir}. Run 'yallhap download --t2t' "
            "(with the same --data-dir), or set YALLHAP_DATA to where they are."
        )

    click.echo("Computing T2T positions via liftover...", err=True)
    stats = snp_db.compute_all_t2t_positions(
        grch38_chain if grch38_chain.exists() else None,
        grch37_chain if grch37_chain.exists() else None,
    )
    click.echo(
        f"  Lifted {stats['total_with_t2t']} SNPs to T2T "
        f"(GRCh38: {stats['lifted_from_grch38']}, GRCh37: {stats['lifted_from_grch37']}; "
        f"{stats['failed']} could not be lifted)",
        err=True,
    )

    return snp_db
