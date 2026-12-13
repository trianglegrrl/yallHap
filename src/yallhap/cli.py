"""
Command-line interface for yallhap.

Provides pipeline-friendly CLI with proper exit codes and output formats.
"""

from __future__ import annotations

import json
import os
import sys
import traceback
from collections.abc import Iterable, Iterator
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path
from typing import Any, NoReturn, TextIO, TypedDict

import click
import requests

from yallhap import __version__, bgzf
from yallhap.bundle import BUNDLE_FILE, create_bundle, retire_stale_bundle
from yallhap.bundle import MEMBERS as BUNDLE_MEMBERS
from yallhap.classifier import (
    CALL_LOW_EVIDENCE,
    CALL_OK,
    DEFAULT_MIN_PATH_DERIVED,
    DEFAULT_MIN_PATH_DERIVED_BAYESIAN,
    POSTERIOR,
    HaplogroupCall,
    HaplogroupClassifier,
    default_min_path_derived,
)
from yallhap.config import DEFAULTS
from yallhap.contamination import DEEP_BRANCHES, ContaminationResult, deepest_branch_sites
from yallhap.contamination import estimate_contamination as estimate_contamination_rate
from yallhap.download import (
    YFULL_RELEASE,
    FetchResult,
    discard_partial,
    fetch,
    fetch_bundle,
    fetch_yfull_tree,
    file_sha256,
    is_present,
    latest_yfull_release,
    record,
)
from yallhap.errors import InputError
from yallhap.liftover import (
    CHAIN_SHA256,
    HG38_TO_HG19_CHAIN,
    LIFTED_PREFIX,
    TARGETS,
    YBROWSE_HG19_FROZEN,
    LiftSummary,
    is_lifted_file,
    lift_ybrowse,
    unpublished_chain,
)
from yallhap.skill_install import install_skill
from yallhap.snps import SNP, SNPDatabase
from yallhap.tree import Tree, read_release


class _DownloadFile(TypedDict):
    """Type definition for download file entries."""

    url: str
    path: Path
    label: str


# Module-level classifier for worker processes (initialized by _init_worker)
_worker_classifier: HaplogroupClassifier | None = None
# A setup error in a worker, raised again for each file it is given, so the file's row
# carries the real message instead of the whole pool breaking
_worker_error: Exception | None = None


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


def _load_snp_database(path: Path) -> SNPDatabase:
    """
    Load a SNP database (see SNPDatabase.load), warning about YBrowse's frozen hg19 export.

    Args:
        path: Path to SNP database file

    Returns:
        Populated SNPDatabase instance
    """
    db = SNPDatabase.load(path)
    if db.positions["grch37"] and db.lifted_from is None:
        click.echo(
            f"Warning: {path.name} is YBrowse's hg19 export, frozen on {YBROWSE_HG19_FROZEN} "
            f"({len(db.positions['grch37']):,} positions). Run 'yallhap download' to build "
            "current GRCh37 positions lifted from YBrowse's GRCh38 file.",
            err=True,
        )
    return db


def _ancient_filter_defaults(ancient: bool, min_depth: int, min_quality: int) -> tuple[int, int]:
    """
    Relax the depth and quality defaults for ancient DNA, keeping explicit values.

    Typical ancient samples have depth 1-3 at most sites, so the modern
    defaults (10 and 20) would discard almost every call.
    """
    if not ancient:
        return min_depth, min_quality
    ctx = click.get_current_context()
    if ctx.get_parameter_source("min_depth") is click.core.ParameterSource.DEFAULT:
        min_depth = DEFAULTS.ancient_min_depth
        click.echo("Note: Using min-depth=1 for ancient mode (override with --min-depth)", err=True)
    if ctx.get_parameter_source("min_quality") is click.core.ParameterSource.DEFAULT:
        min_quality = DEFAULTS.ancient_min_quality
        click.echo(
            "Note: Using min-quality=0 for ancient mode (override with --min-quality)", err=True
        )
    return min_depth, min_quality


def _init_worker(
    tree_path: Path,
    snp_db_path: Path,
    classifier_config: dict[str, Any],
    data_dir: Path,
) -> None:
    """
    Initialize classifier in worker process.

    Called once per worker process to load tree and SNP database,
    avoiding repeated loading for each file.

    Args:
        tree_path: Path to YFull tree JSON file
        snp_db_path: Path to SNP database CSV file
        classifier_config: Configuration dict for HaplogroupClassifier
        data_dir: Directory of downloaded reference files (for T2T chains)
    """
    global _worker_classifier, _worker_error
    try:
        _worker_classifier = _build_classifier(tree_path, snp_db_path, classifier_config, data_dir)
    except Exception as e:  # raised per file by _classify_file
        _worker_error = e


def _build_classifier(
    tree_path: Path,
    snp_db_path: Path,
    classifier_config: dict[str, Any],
    data_dir: Path,
) -> HaplogroupClassifier:
    """Load the tree and SNP database (lifting it for T2T) and build a classifier."""
    tree = _load_tree(tree_path)
    snp_db = _load_snp_database(snp_db_path)
    if classifier_config.get("reference") == "t2t":
        snp_db = _prepare_t2t_database(snp_db, data_dir)
    return HaplogroupClassifier(tree=tree, snp_db=snp_db, **classifier_config)


def _classify_file(vcf_path: Path) -> HaplogroupCall:
    """
    Classify a single VCF file using the worker's classifier.

    Must be called after _init_worker has initialized the classifier.

    Args:
        vcf_path: Path to VCF file

    Returns:
        HaplogroupCall with classification result

    Raises:
        RuntimeError: If worker classifier not initialized
    """
    if _worker_error is not None:
        raise _worker_error
    if _worker_classifier is None:
        raise RuntimeError("Worker classifier not initialized")
    return _batch_classify(_worker_classifier, vcf_path)


def _batch_classify(classifier: HaplogroupClassifier, vcf_path: Path) -> HaplogroupCall:
    """Classify one of batch's inputs, which must be a VCF."""
    if _is_bam_file(vcf_path):
        raise InputError(
            f"batch reads VCFs, and {vcf_path.name} is a BAM; classify it with "
            "'yallhap classify', one BAM at a time"
        )
    return classifier.classify(vcf_path)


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
  11   invalid input: a bad VCF/BAM, tree, SNP database or bundle; wrong build or sample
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


YBROWSE_GRCH38_URL = "https://ybrowse.org/gbrowse2/gff/snps_hg38.csv"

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


class _Main(click.Group):
    """
    The command group. Ctrl-C in any command exits 130, not click's 1 ("Aborted!"), with
    the traceback first under --debug.
    """

    def invoke(self, ctx: click.Context) -> Any:
        try:
            return super().invoke(ctx)
        except KeyboardInterrupt as interrupt:
            if ctx.params.get("debug"):
                # Through click, so the stream is click's stderr (a test can tell)
                click.echo("".join(traceback.format_exception(interrupt)), err=True)
            click.echo("Interrupted", err=True)
            ctx.exit(EXIT_INTERRUPTED)


@click.group(cls=_Main, context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(version=__version__, prog_name="yallhap")
@click.option("--debug", is_flag=True, help="Print the full traceback when a command fails")
def main(debug: bool) -> None:
    """
    yallHap: Modern Y-chromosome haplogroup inference.

    A pipeline-friendly tool for Y-chromosome haplogroup classification
    supporting modern and ancient DNA with probabilistic confidence scoring.
    """
    pass


@main.command(epilog=EXIT_CODES_HELP)
@click.argument("input_file", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--tree",
    "-t",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to YFull tree JSON file",
)
@click.option(
    "--snp-db",
    "-s",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to SNP database CSV file",
)
@click.option(
    "--reference",
    "-r",
    type=click.Choice(["grch37", "grch38", "t2t"]),
    default=DEFAULTS.reference,
    help="Reference genome [default: grch38]",
)
@click.option(
    "--sample",
    type=str,
    default=None,
    help="Sample name for multi-sample VCF [default: first sample]; ignored for BAM input",
)
@click.option(
    "--min-base-quality",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_base_quality,
    help="Minimum base quality for BAM pileup (BAM input only) [default: 20]",
)
@click.option(
    "--min-mapping-quality",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_mapping_quality,
    help="Minimum mapping quality for BAM pileup (BAM input only) [default: 20]",
)
@click.option(
    "--ancient",
    is_flag=True,
    help="Ancient DNA mode: the heuristic sets aside calls deamination could have produced "
    "(C>T, G>A); the Bayesian engine models damage in its likelihood",
)
@click.option(
    "--transversions-only",
    is_flag=True,
    help="Only use transversions (strictest ancient DNA mode, ignores all transitions)",
)
@click.option(
    "--damage-rescale",
    type=click.Choice(["none", "moderate", "aggressive"]),
    default=DEFAULTS.damage_rescale,
    help="Rescale quality scores for potentially damaged variants [default: none]",
)
@click.option(
    "--min-depth",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_depth,
    help="Minimum read depth [default: 10; 1 with --ancient]",
)
@click.option(
    "--min-quality",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_quality,
    help="Minimum genotype quality (GQ) [default: 20; 0 with --ancient]",
)
@click.option(
    "--bayesian",
    is_flag=True,
    help="Use the Bayesian engine: posteriors over the tree, using allelic depths (AD) "
    "when present",
)
@click.option(
    "--prior",
    "prior_type",
    type=click.Choice(["uniform", "edge-length"]),
    default=DEFAULTS.prior_type,
    help="Bayesian prior over haplogroups; edge-length weights by branch length [default: uniform]",
)
@click.option(
    "--error-rate",
    type=ERROR_RATE,
    default=DEFAULTS.error_rate,
    help="Sequencing error rate for Bayesian mode [default: 0.001]",
)
@click.option(
    "--damage-rate",
    type=click.FloatRange(min=0.0, max=0.5, max_open=True),
    default=DEFAULTS.damage_rate,
    help="Ancient DNA damage rate for Bayesian mode [default: 0.1]",
)
@click.option(
    "--estimate-contamination",
    is_flag=True,
    help="Estimate contamination by another man's DNA from ancestral reads at the called "
    "lineage's sites, with a 95% interval, and again over its deepest branches alone "
    "(VCF needs AD; a lower bound, since a same-lineage contaminant is invisible). "
    "With --ancient it uses transversions only",
)
@click.option(
    "--min-path-derived",
    type=click.IntRange(min=1),
    default=None,
    help="Fewest derived calls on the path from the root to a called haplogroup; with "
    "fewer the result is NA with call_status low_evidence "
    f"[default: {DEFAULT_MIN_PATH_DERIVED}; {DEFAULT_MIN_PATH_DERIVED_BAYESIAN} with --bayesian]",
)
@click.option(
    "--branch-p-value",
    type=click.FloatRange(min=0.0, max=1.0),
    default=DEFAULTS.branch_p_value,
    show_default=True,
    help="Heuristic ancient mode drops a haplogroup when a branch of its path has so many "
    "ancestral calls that, at --branch-error-rate, their chance is below this; the "
    "Bayesian engine weighs contradictions in its likelihood instead",
)
@click.option(
    "--branch-error-rate",
    type=click.FloatRange(min=0.0, max=1.0, min_open=True, max_open=True),
    default=DEFAULTS.branch_error_rate,
    show_default=True,
    help="The error rate --branch-p-value assumes; raise it for data noisier than 0.05",
)
@click.option(
    "--max-tolerance",
    type=int,
    default=None,
    hidden=True,
    help="Removed in 2.2; replaced by --branch-p-value",
)
@click.option(
    "--isogg",
    is_flag=True,
    help="Include ISOGG haplogroup name in output",
)
@data_dir_option
@click.option(
    "--isogg-db",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Path to ISOGG SNP database file (pathPhynder format); implies --isogg",
)
@click.option(
    "--output",
    "-o",
    type=click.Path(path_type=Path),
    default=None,
    help="Output file [default: stdout]",
)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["json", "tsv"]),
    default="json",
    help="Output format [default: json]",
)
@click.option(
    "--tsv-out",
    type=click.Path(path_type=Path),
    default=None,
    help="Also write the result as a TSV row to this file, whatever --format is, so one "
    "run gives both JSON and TSV",
)
def classify(
    input_file: Path,
    tree: Path,
    snp_db: Path,
    reference: str,
    sample: str | None,
    min_base_quality: int,
    min_mapping_quality: int,
    ancient: bool,
    transversions_only: bool,
    damage_rescale: str,
    min_depth: int,
    min_quality: int,
    bayesian: bool,
    prior_type: str,
    error_rate: float,
    damage_rate: float,
    estimate_contamination: bool,
    branch_p_value: float,
    branch_error_rate: float,
    max_tolerance: int | None,
    min_path_derived: int | None,
    isogg: bool,
    data_dir: Path,
    isogg_db: Path | None,
    output: Path | None,
    output_format: str,
    tsv_out: Path | None,
) -> None:
    """
    Classify Y-chromosome haplogroup from VCF or BAM.

    INPUT_FILE can be a VCF (indexed with .tbi/.csi) or BAM file (indexed with .bai).
    For BAM files, pileup is performed directly at the tree's SNP positions.

    Use the SNP database (-s) and reference (-r) that match the input's build.
    """
    _refuse_max_tolerance(max_tolerance)
    try:
        reads = [input_file, tree, snp_db, isogg_db]
        if isogg and isogg_db is None:
            reads.append(data_dir / "isogg_snps_grch38.txt")
        if reference == "t2t":
            reads.extend((data_dir / "liftover").glob("*"))
        _check_writable(output, reads=reads)
        _check_writable(tsv_out, "--tsv-out", reads=reads)
        if tsv_out is not None and output is not None and tsv_out.resolve() == output.resolve():
            raise click.BadParameter(
                "is the same file as --output; give the TSV its own path",
                param_hint="'--tsv-out'",
            )
        min_depth, min_quality = _ancient_filter_defaults(ancient, min_depth, min_quality)
        bgzf.require_complete(input_file)

        # Load tree
        click.echo(f"Loading tree from {tree}...", err=True)
        tree_obj = _load_tree(tree)

        # Load SNP database (auto-detect format)
        click.echo(f"Loading SNP database from {snp_db}...", err=True)
        snp_db_obj = _load_snp_database(snp_db)

        # Handle T2T reference: need to liftover positions
        if reference == "t2t":
            snp_db_obj = _prepare_t2t_database(snp_db_obj, data_dir)

        # Create classifier
        classifier = HaplogroupClassifier(
            tree=tree_obj,
            snp_db=snp_db_obj,
            reference=reference,  # type: ignore
            min_depth=min_depth,
            min_quality=min_quality,
            ancient_mode=ancient,
            transversions_only=transversions_only,
            damage_rescale=damage_rescale,  # type: ignore
            bayesian=bayesian,
            prior_type=prior_type,
            error_rate=error_rate,
            damage_rate=damage_rate,
            branch_p_value=branch_p_value,
            branch_error_rate=branch_error_rate,
            min_path_derived=min_path_derived,
        )

        # Load ISOGG database if requested
        isogg_mapper = None
        if isogg or isogg_db:
            from yallhap.isogg import ISOGGDatabase, ISOGGMapper

            isogg_path = isogg_db or data_dir / "isogg_snps_grch38.txt"
            if isogg_path.exists():
                click.echo(f"Loading ISOGG database from {isogg_path}...", err=True)
                isogg_db_obj = ISOGGDatabase.from_file(isogg_path)
            else:
                click.echo(
                    f"Warning: --isogg requested but {isogg_path} doesn't exist. Run "
                    "'yallhap download', or point --data-dir or --isogg-db at the file.",
                    err=True,
                )
                isogg_db_obj = None

            if isogg_db_obj:
                isogg_mapper = ISOGGMapper(tree_obj, isogg_db_obj)

        # Run classification - detect input type
        is_bam = _is_bam_file(input_file)
        click.echo(f"Classifying {input_file}{' (BAM)' if is_bam else ''}...", err=True)

        if is_bam:
            if sample is not None:
                click.echo(
                    "Note: --sample is ignored for BAM input; the sample name comes from "
                    "the BAM's read groups",
                    err=True,
                )
            if damage_rescale != "none":
                click.echo(
                    "Note: --damage-rescale is ignored for BAM input; a pileup has no "
                    "genotype quality to rescale. Use --ancient or --transversions-only",
                    err=True,
                )
            result = classifier.classify_from_bam(
                input_file,
                min_base_quality=min_base_quality,
                min_mapping_quality=min_mapping_quality,
            )
        else:
            result = classifier.classify(input_file, sample)

        # Fields the user asked for; each is written even when it has no value
        floor = min_path_derived or default_min_path_derived(bayesian)
        extra_data: dict[str, Any] = {
            "branch_p_value": branch_p_value,
            "branch_error_rate": branch_error_rate,
            "min_path_derived": floor,
        }
        if isogg or isogg_db:
            isogg_call = (
                isogg_mapper.lookup(result.haplogroup)
                if isogg_mapper and result.haplogroup != "NA"
                else None
            )
            extra_data["isogg_haplogroup"] = isogg_call.haplogroup if isogg_call else None
            extra_data["isogg_status"] = isogg_call.status if isogg_call else None

        if estimate_contamination:
            contamination, deep = _estimate_contamination(
                classifier,
                result,
                input_file,
                sample,
                is_bam,
                (min_base_quality, min_mapping_quality),
                error_rate,
                transversions_only or ancient,
            )
            extra_data.update(
                {
                    "contamination_rate": contamination.rate,
                    "contamination_ci_low": contamination.ci_low,
                    "contamination_ci_high": contamination.ci_high,
                    "contamination_sites": contamination.n_sites,
                    "contamination_reads": contamination.n_reads,
                    "contamination_deep_rate": deep.rate,
                    "contamination_deep_ci_low": deep.ci_low,
                    "contamination_deep_ci_high": deep.ci_high,
                    "contamination_deep_sites": deep.n_sites,
                }
            )

        # Output result
        if output:
            with _atomic_write(output) as f:
                _write_result(result, f, output_format, extra_data)
            click.echo(f"Result written to {output}", err=True)
        else:
            _write_result(result, sys.stdout, output_format, extra_data)
        if tsv_out:
            with _atomic_write(tsv_out) as f:
                _write_result(result, f, "tsv", extra_data)
            click.echo(f"TSV written to {tsv_out}", err=True)

        # Exit with appropriate code
        # Only use non-zero exit for actual failures, not informational states
        # Low confidence is informational - users should check the output
        if result.haplogroup == "NA":
            click.echo(_na_note(result, floor), err=True)
            sys.exit(EXIT_NO_CALL)
        else:
            sys.exit(0)  # Success (confidence level is in the output)

    except (Exception, KeyboardInterrupt) as e:
        _exit_on_error(e)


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


def _estimate_contamination(
    classifier: HaplogroupClassifier,
    result: HaplogroupCall,
    input_file: Path,
    sample: str | None,
    is_bam: bool,
    bam_qualities: tuple[int, int],
    error_rate: float,
    transversions_only: bool,
) -> tuple[ContaminationResult, ContaminationResult]:
    """
    Estimate contamination from the called lineage's sites (see yallhap.contamination).

    Returns the estimate over the whole path and over its deepest branches alone.
    """
    if result.haplogroup == "NA":
        click.echo("Contamination: no haplogroup was called, so no estimate", err=True)
        none = ContaminationResult(None, None, None, 0, 0)
        return none, none
    if is_bam:
        variants, _ = classifier.read_bam_variants(input_file, *bam_qualities)
    else:
        variants = classifier._read_variants(input_file, sample)

    def estimate(sites: list[tuple[int, SNP]]) -> ContaminationResult:
        return estimate_contamination_rate(
            variants,
            sites,
            error_rate=error_rate,
            min_depth=classifier.min_depth,
            transversions_only=transversions_only,
        )

    whole = estimate(classifier.lineage_sites(result.haplogroup))
    deep = estimate(deepest_branch_sites(classifier, result.haplogroup))
    if whole.rate is None:
        click.echo("Contamination: no lineage site has allele depths, so no estimate", err=True)
    else:
        message = (
            f"Contamination: {whole.rate:.1%} (95% CI {whole.ci_low:.1%}-"
            f"{whole.ci_high:.1%}; {whole.n_reads} reads at {whole.n_sites} sites "
            "of the called lineage)"
        )
        if deep.rate is not None:
            message += (
                f"; {deep.rate:.1%} at the {deep.n_sites} sites of its deepest "
                f"{DEEP_BRANCHES} branches"
            )
        click.echo(message, err=True)
    return whole, deep


CONTAMINATION_FIELDS = (
    "contamination_rate",
    "contamination_ci_low",
    "contamination_ci_high",
    "contamination_sites",
    "contamination_reads",
    "contamination_deep_rate",
    "contamination_deep_ci_low",
    "contamination_deep_ci_high",
    "contamination_deep_sites",
)


def _tsv_value(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


# One call's columns, shared by `classify --format tsv` and `batch`. qc1-qc3 are
# the heuristic's consistency ratios (NA for Bayesian calls); derived, ancestral
# and missing count the called branch's sites and path_* the whole called path.
CALL_COLUMNS = [
    "sample",
    "haplogroup",
    "call_status",
    "confidence",
    "confidence_type",
    "qc1",
    "qc2",
    "qc3",
    "derived",
    "ancestral",
    "missing",
    "path_derived",
    "path_ancestral",
    "path_missing",
]


def _call_row(result: HaplogroupCall) -> list[str]:
    """A call's values for CALL_COLUMNS."""
    qc = result.qc_scores
    stats = result.snp_stats
    values: list[object] = [
        result.sample,
        result.haplogroup,
        result.call_status,
        result.confidence,
        result.confidence_type,
        qc.qc1_backbone,
        qc.qc2_terminal,
        qc.qc3_path,
        stats.derived,
        stats.ancestral,
        stats.missing,
        stats.path_derived,
        stats.path_ancestral,
        stats.path_missing,
    ]
    return [_tsv_value(value) for value in values]


def _write_result(
    result: HaplogroupCall,
    file: TextIO,
    format: str,
    extra_data: dict[str, Any] | None = None,
) -> None:
    """Write classification result to file."""
    if format == "json":
        output_dict = result.to_dict()
        # Add extra data if provided
        if extra_data:
            output_dict.update(extra_data)
        json.dump(output_dict, file, indent=2)
        file.write("\n")
    elif format == "tsv":
        header = list(CALL_COLUMNS)
        row = _call_row(result)

        # Bayesian columns, on every Bayesian row: a no-call has NA in both
        if result.posterior is not None or result.confidence_type == POSTERIOR:
            header.extend(["posterior", "credible_set_95"])
            row.extend(
                [
                    "NA" if result.posterior is None else f"{result.posterior:.4f}",
                    ";".join(result.credible_set_95) or "NA",
                ]
            )

        # Add ISOGG and contamination columns if present
        extra = extra_data or {}
        extra_columns = [
            key
            for key in ("isogg_haplogroup", "isogg_status", *CONTAMINATION_FIELDS)
            if key in extra
        ]
        header.extend(extra_columns)
        row.extend(_tsv_value(extra[key]) for key in extra_columns)

        file.write("\t".join(header) + "\n")
        file.write("\t".join(row) + "\n")


@main.command(epilog=EXIT_CODES_HELP)
@click.argument("vcf_files", nargs=-1, type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--tree",
    "-t",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to YFull tree JSON file",
)
@click.option(
    "--snp-db",
    "-s",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to SNP database CSV file",
)
@click.option(
    "--reference",
    "-r",
    type=click.Choice(["grch37", "grch38", "t2t"]),
    default=DEFAULTS.reference,
    help="Reference genome [default: grch38]",
)
@click.option(
    "--ancient",
    is_flag=True,
    help="Ancient DNA mode: the heuristic sets aside calls deamination could have produced "
    "(C>T, G>A); the Bayesian engine models damage in its likelihood",
)
@click.option(
    "--transversions-only",
    is_flag=True,
    help="Only use transversions (strictest ancient DNA mode)",
)
@click.option(
    "--damage-rescale",
    type=click.Choice(["none", "moderate", "aggressive"]),
    default=DEFAULTS.damage_rescale,
    help="Rescale quality scores for potentially damaged variants [default: none]",
)
@click.option(
    "--bayesian",
    is_flag=True,
    help="Use the Bayesian engine: posteriors over the tree, using allelic depths (AD) "
    "when present",
)
@click.option(
    "--prior",
    "prior_type",
    type=click.Choice(["uniform", "edge-length"]),
    default=DEFAULTS.prior_type,
    help="Bayesian prior over haplogroups; edge-length weights by branch length [default: uniform]",
)
@click.option(
    "--error-rate",
    type=ERROR_RATE,
    default=DEFAULTS.error_rate,
    help="Sequencing error rate for Bayesian mode [default: 0.001]",
)
@click.option(
    "--damage-rate",
    type=click.FloatRange(min=0.0, max=0.5, max_open=True),
    default=DEFAULTS.damage_rate,
    help="Ancient DNA damage rate for Bayesian mode [default: 0.1]",
)
@click.option(
    "--min-depth",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_depth,
    help="Minimum read depth [default: 10; 1 with --ancient]",
)
@click.option(
    "--min-quality",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_quality,
    help="Minimum genotype quality (GQ) [default: 20; 0 with --ancient]",
)
@click.option(
    "--output",
    "-o",
    type=click.Path(path_type=Path),
    required=True,
    help="Output TSV file",
)
@click.option(
    "--threads",
    type=click.IntRange(min=1),
    default=1,
    help="Number of worker processes, each with its own copy of the reference data [default: 1]",
)
@click.option(
    "--min-path-derived",
    type=click.IntRange(min=1),
    default=None,
    help="Fewest derived calls on the path from the root to a called haplogroup; with "
    "fewer the result is NA with call_status low_evidence "
    f"[default: {DEFAULT_MIN_PATH_DERIVED}; {DEFAULT_MIN_PATH_DERIVED_BAYESIAN} with --bayesian]",
)
@click.option(
    "--branch-p-value",
    type=click.FloatRange(min=0.0, max=1.0),
    default=DEFAULTS.branch_p_value,
    show_default=True,
    help="Heuristic ancient mode drops a haplogroup when a branch of its path has so many "
    "ancestral calls that, at --branch-error-rate, their chance is below this; the "
    "Bayesian engine weighs contradictions in its likelihood instead",
)
@click.option(
    "--branch-error-rate",
    type=click.FloatRange(min=0.0, max=1.0, min_open=True, max_open=True),
    default=DEFAULTS.branch_error_rate,
    show_default=True,
    help="The error rate --branch-p-value assumes; raise it for data noisier than 0.05",
)
@click.option(
    "--max-tolerance",
    type=int,
    default=None,
    hidden=True,
    help="Removed in 2.2; replaced by --branch-p-value",
)
@data_dir_option
def batch(
    vcf_files: tuple[Path, ...],
    tree: Path,
    snp_db: Path,
    reference: str,
    ancient: bool,
    transversions_only: bool,
    damage_rescale: str,
    bayesian: bool,
    prior_type: str,
    error_rate: float,
    damage_rate: float,
    min_depth: int,
    min_quality: int,
    output: Path,
    threads: int,
    branch_p_value: float,
    branch_error_rate: float,
    max_tolerance: int | None,
    min_path_derived: int | None,
    data_dir: Path,
) -> None:
    """
    Batch classify multiple VCF files.

    Writes one TSV with a row per input file, in input order. Each file's first
    sample is classified. The status column is the call's call_status (ok, low_evidence or
    no_call) or error; a file that
    fails is recorded in its row and the others still run.
    """
    _refuse_max_tolerance(max_tolerance)
    try:
        if not vcf_files:
            raise click.UsageError("batch needs at least one VCF file")
        _check_writable(output, reads=[*vcf_files, tree, snp_db])
        min_depth, min_quality = _ancient_filter_defaults(ancient, min_depth, min_quality)

        # Process files
        click.echo(f"Processing {len(vcf_files)} files...", err=True)

        # Build classifier configuration dict for workers
        classifier_config: dict[str, Any] = {
            "reference": reference,
            "ancient_mode": ancient,
            "transversions_only": transversions_only,
            "damage_rescale": damage_rescale,
            "bayesian": bayesian,
            "prior_type": prior_type,
            "error_rate": error_rate,
            "damage_rate": damage_rate,
            "min_depth": min_depth,
            "min_quality": min_quality,
            "branch_p_value": branch_p_value,
            "branch_error_rate": branch_error_rate,
            "min_path_derived": min_path_derived,
        }

        # One outcome per input file, in input order: a call, or the error it raised
        outcomes: list[HaplogroupCall | Exception]
        # Build the classifier here first at any --threads, so a setup error (an
        # unusable database, missing T2T chains) exits with its own code and message
        # rather than as a worker pool that "terminated abruptly"
        classifier: HaplogroupClassifier | None = _build_classifier(
            tree, snp_db, classifier_config, data_dir
        )
        actual_threads = min(threads, len(vcf_files))
        if actual_threads == 1:
            assert classifier is not None
            outcomes = []
            for vcf in vcf_files:
                try:
                    outcomes.append(_batch_classify(classifier, vcf))
                except Exception as e:  # one bad file must not lose the others
                    outcomes.append(e)
                _echo_outcome(vcf, outcomes[-1])
        else:
            # Parallel processing; each worker loads the database and, for T2T, lifts it.
            # Free the parent's copy first: forked workers would otherwise inherit it
            classifier = None
            click.echo(f"Using {actual_threads} parallel workers...", err=True)

            with ProcessPoolExecutor(
                max_workers=actual_threads,
                initializer=_init_worker,
                initargs=(tree, snp_db, classifier_config, data_dir),
            ) as executor:
                futures = [executor.submit(_classify_file, vcf) for vcf in vcf_files]
                outcomes = []
                for vcf, future in zip(vcf_files, futures, strict=True):
                    try:
                        outcomes.append(future.result())
                    except Exception as e:  # one bad file must not lose the others
                        outcomes.append(e)
                    _echo_outcome(vcf, outcomes[-1])

        _write_batch_tsv(output, vcf_files, outcomes)
        click.echo(f"Results written to {output}", err=True)

        failed = sum(isinstance(o, Exception) for o in outcomes)
        if failed:
            click.echo(f"Error: {failed} of {len(outcomes)} files failed", err=True)
            sys.exit(EXIT_FILES_FAILED)

    except (Exception, KeyboardInterrupt) as e:
        _exit_on_error(e)


BATCH_COLUMNS = ["input", "status", *CALL_COLUMNS, "error"]


def _na_note(result: HaplogroupCall, min_path_derived: int) -> str:
    """Why a classify result is NA, for stderr."""
    if result.call_status == CALL_LOW_EVIDENCE and result.snp_stats.path_derived == 0:
        return (
            "No call (low_evidence): the derived calls are too inconsistent to place the "
            "sample; in heuristic --ancient mode, see --branch-p-value."
        )
    if result.call_status == CALL_LOW_EVIDENCE:
        return (
            f"No call (low_evidence): {result.snp_stats.path_derived} derived calls on the "
            f"best path, fewer than --min-path-derived {min_path_derived}, or too "
            "inconsistent to place the sample. See alternative_calls."
        )
    return "No call: no tree site was derived after the filters."


def _echo_outcome(vcf: Path, outcome: HaplogroupCall | Exception) -> None:
    if isinstance(outcome, Exception):
        click.echo(f"  {vcf.name}: ERROR {outcome}", err=True)
    else:
        status = "" if outcome.call_status == CALL_OK else f" ({outcome.call_status})"
        click.echo(f"  {vcf.name}: {outcome.haplogroup}{status}", err=True)


def _write_batch_tsv(
    output: Path, inputs: tuple[Path, ...], outcomes: list[HaplogroupCall | Exception]
) -> None:
    """
    Write one row per input file, in input order.

    status is the call's call_status (ok, low_evidence or no_call), or error (the
    error column says why).
    """
    with _atomic_write(output) as f:
        f.write("\t".join(BATCH_COLUMNS) + "\n")
        for vcf, outcome in zip(inputs, outcomes, strict=True):
            if isinstance(outcome, Exception):
                message = " ".join(str(outcome).split()) or type(outcome).__name__
                row = [str(vcf), "error"] + [""] * (len(BATCH_COLUMNS) - 3) + [message]
            else:
                row = [str(vcf), outcome.call_status, *_call_row(outcome), ""]
            f.write("\t".join(row) + "\n")


def _download_bundle(source: str, output_dir: Path) -> None:
    try:
        manifest = fetch_bundle(source, output_dir)
        changed = _fetch_unmirrored(manifest, output_dir)
    except (OSError, ValueError, requests.RequestException) as e:
        click.echo(f"Bundle download failed: {e}", err=True)
        sys.exit(EXIT_FILES_FAILED)
    name = manifest["bundle"]
    click.echo(f"\nReference bundle {name}: files in {output_dir}/", err=True)
    for rel in changed:
        click.echo(
            f"Note: {rel} has changed since bundle {name} (YBrowse updates daily and isn't "
            f"mirrored), so results made with it won't name bundle {name}.",
            err=True,
        )


def _retire_bundle(output_dir: Path, completed: list[FetchResult]) -> None:
    """Set BUNDLE.json aside if the download replaced files it vouches for."""
    replaced = {r.path.relative_to(output_dir).as_posix(): r.sha256 for r in completed}
    try:
        changed = retire_stale_bundle(output_dir, replaced)
    except OSError as e:
        click.echo(f"Could not rename {BUNDLE_FILE}: {e}", err=True)
        return
    if changed:
        click.echo(
            f"Renamed {BUNDLE_FILE} to {BUNDLE_FILE}.stale: {', '.join(changed)} no longer "
            "match it, and classify refuses files that differ from their bundle. Re-create "
            "it with 'yallhap bundle create' if you want one for these files.",
            err=True,
        )


def _fetch_unmirrored(manifest: dict, output_dir: Path) -> list[str]:
    """Get the bundle's YBrowse files from upstream; return those that differ from it."""
    files = manifest["files"]
    unmirrored = [rel for rel in BUNDLE_MEMBERS if files.get(rel, {}).get("mirrored") is False]
    results: list[FetchResult] = []
    changed: list[str] = []
    for rel in unmirrored:  # GRCh38 comes first: the lifted files are built from it
        dest = output_dir / rel
        if is_present(dest) and file_sha256(dest) == files[rel]["sha256"]:
            click.echo(f"Skipping {rel} (matches the bundle)", err=True)
            continue
        if rel == "ybrowse_snps_grch38.csv":
            result = fetch(YBROWSE_GRCH38_URL, dest, "YBrowse SNPs (GRCh38)")
        else:
            target = next(t for t, (_, _, name) in TARGETS.items() if name == rel)
            result = _build_lifted(output_dir, target)
        results.append(result)
        if result.sha256 != files[rel]["sha256"]:
            changed.append(rel)
    if results:
        record(output_dir, results)
    return changed


def _needs_fetch(path: Path) -> bool:
    """Whether a file must be downloaded: missing, or a chain that isn't the published one."""
    if not is_present(path):
        return True
    pin = CHAIN_SHA256.get(path.name)
    if pin is None:
        return False
    sha256 = file_sha256(path)
    if sha256 == pin:
        return False
    click.echo(
        f"Replacing {path.name}: it is not the published chain "
        f"(sha256 {sha256[:12]}..., expected {pin[:12]}...)",
        err=True,
    )
    return True


def _check_pin(result: FetchResult) -> None:
    """Delete a downloaded chain that isn't the published one and raise OSError."""
    pin = CHAIN_SHA256.get(result.path.name)
    if pin is None or result.sha256 == pin:
        return
    result.path.unlink()
    raise OSError(
        f"{result.path.name} from {result.url} has sha256 {result.sha256[:12]}..., but the "
        f"published chain has {pin[:12]}...; it was not kept"
    )


def _build_lifted(output_dir: Path, target: str) -> FetchResult:
    """Lift the downloaded GRCh38 SNP file to `target` (see yallhap.liftover)."""
    chain_name, _, filename = TARGETS[target]
    chain_file = HG38_TO_HG19_CHAIN[1] if target == "grch37" else T2T_CHAINS["grch38"][1]
    hg38 = output_dir / "ybrowse_snps_grch38.csv"
    chain = output_dir / "liftover" / chain_file
    dest = output_dir / filename
    sources = {"ybrowse_snps_grch38.csv": hg38, f"liftover/{chain_file}": chain}
    missing = [name for name, path in sources.items() if not is_present(path)]
    if missing:
        raise FileNotFoundError(f"needs {', '.join(missing)}")
    pin = CHAIN_SHA256[chain_file]
    if file_sha256(chain) != pin:
        raise InputError(
            f"liftover/{chain_file} is not the published chain (expected sha256 {pin[:12]}...); "
            "not lifting from it"
        )

    click.echo(f"Building {target} SNP positions by liftover from GRCh38...", err=True)
    summary: LiftSummary = lift_ybrowse(hg38, chain, dest, target)
    click.echo(
        f"  {summary.lifted:,} of {summary.rows:,} GRCh38 SNPs lifted to {dest}; not lifted: "
        f"{summary.unmapped:,} outside the chain, {summary.other_strand:,} minus strand, "
        f"{summary.multiple:,} several places, {summary.other_contig:,} other contigs",
        err=True,
    )
    notes: dict[str, object] = {
        "derived_from": {name: file_sha256(path) for name, path in sources.items()},
        **asdict(summary),
    }
    source = LIFTED_PREFIX + chain_name
    return FetchResult(source, dest, dest.stat().st_size, file_sha256(dest), notes)


def _check_yfull_release(
    _ctx: click.Context, _param: click.Parameter, value: str | None
) -> str | None:
    if value is not None and not YFULL_RELEASE.fullmatch(value):
        raise click.BadParameter(f"{value!r} is not a YFull release number such as 14.06.0")
    return value


@main.command()
@click.option(
    "--data-dir",
    "--output-dir",
    "-o",
    "output_dir",
    type=click.Path(file_okay=False, path_type=Path),
    envvar="YALLHAP_DATA",
    default=Path("data"),
    help="Directory to download into [env: YALLHAP_DATA; default: ./data]",
)
@click.option(
    "--t2t",
    is_flag=True,
    help="Also download the GRCh38/hg19 to T2T-CHM13v2 liftover chains (for -r t2t)",
)
@click.option(
    "--yfull-release",
    callback=_check_yfull_release,
    help="YFull tree release to fetch, e.g. 14.06.0 [default: the current release]",
)
@click.option(
    "--bundle",
    "bundle_source",
    metavar="BUNDLE",
    help="Fetch and verify a reference bundle instead of the current upstream files: a "
    "published name such as 2026.10, or a manifest file or https:// URL",
)
@click.option(
    "--force",
    "-f",
    is_flag=True,
    help="Force re-download even if files exist; discards partial downloads. "
    "Not used with --bundle",
)
def download(
    output_dir: Path,
    t2t: bool,
    yfull_release: str | None,
    bundle_source: str | None,
    force: bool,
) -> None:
    """
    Download YFull tree and SNP databases for all reference genomes.

    \b
    Writes:
      yfull_tree.json            YFull tree (a numbered release, recorded in
                                 yfull_tree.version)
      ybrowse_snps_grch38.csv    YBrowse SNP database, GRCh38 positions
      ybrowse_snps_grch37.csv    the same SNPs lifted to GRCh37 (YBrowse's own
                                 hg19 export stopped in 2017)
      liftover/hg38ToHg19.over.chain.gz
                                 UCSC chain used for that lift
      isogg_snps_grch37.txt      ISOGG SNP lists, for --isogg
      isogg_snps_grch38.txt
      MANIFEST.json              source, size and sha256 of each file
    With --t2t, also the T2T-CHM13v2 chains and ybrowse_snps_t2t.csv.

    \b
    Use the SNP database that matches your input's reference:
      GRCh37/hg19:  -s ybrowse_snps_grch37.csv -r grch37
      GRCh38/hg38:  -s ybrowse_snps_grch38.csv -r grch38
      T2T-CHM13v2:  -s ybrowse_snps_t2t.csv -r t2t

    For ISOGG names, add --isogg; the list is found in the data directory.

    Skips files that already exist unless --force is specified.

    With --bundle, fetches exactly the files a reference bundle lists and
    checks each one's sha256, so results can be reproduced on another machine.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    if bundle_source is not None:
        _download_bundle(bundle_source, output_dir)
        return

    # A lifted file built from a chain that isn't the published one (yallHap
    # 2.1.0 lifted T2T with whatever chain was on disk) is removed and rebuilt
    for target, (_, _, name) in TARGETS.items():
        chain = unpublished_chain(output_dir / name)
        if chain is not None and (output_dir / name).exists():
            click.echo(
                f"Removing {name}: it was lifted with a {chain} that is not the published one. "
                "Rebuilding it.",
                err=True,
            )
            (output_dir / name).unlink()
            t2t = t2t or target == "t2t"

    # Define files to download
    tree_path = output_dir / "yfull_tree.json"
    tree_pending = (
        force
        or not is_present(tree_path)
        or (yfull_release is not None and read_release(tree_path) != yfull_release)
    )
    files_to_download: list[_DownloadFile] = [
        {
            "url": YBROWSE_GRCH38_URL,
            "path": output_dir / "ybrowse_snps_grch38.csv",
            "label": "YBrowse SNPs (GRCh38)",
        },
        {
            "url": HG38_TO_HG19_CHAIN[0],
            "path": output_dir / "liftover" / HG38_TO_HG19_CHAIN[1],
            "label": "GRCh38 to GRCh37 liftover chain",
        },
        # ISOGG SNP databases from pathPhynder (for --isogg mode)
        {
            "url": "https://raw.githubusercontent.com/ruidlpm/pathPhynder/master/data/211108.snps_isogg_curated.txt",
            "path": output_dir / "isogg_snps_grch37.txt",
            "label": "ISOGG SNPs (GRCh37)",
        },
        {
            "url": "https://raw.githubusercontent.com/ruidlpm/pathPhynder/master/data/211108.snps_isogg_curated.b38.txt",
            "path": output_dir / "isogg_snps_grch38.txt",
            "label": "ISOGG SNPs (GRCh38)",
        },
    ]

    (output_dir / "liftover").mkdir(exist_ok=True)
    if t2t:
        for build, (url, filename) in T2T_CHAINS.items():
            files_to_download.append(
                {
                    "url": url,
                    "path": output_dir / "liftover" / filename,
                    "label": f"T2T liftover chain ({build})",
                }
            )

    if force:
        # --force starts every file over, so no stale .part may be resumed
        for f in files_to_download:
            discard_partial(f["path"])
        for pattern in ("tree_*.zip.part", "tree_*.zip.part.meta"):
            for stale in output_dir.glob(pattern):
                stale.unlink()
        discard_partial(tree_path)

    # An empty leftover from an older interrupted download doesn't count
    pending = [f for f in files_to_download if force or _needs_fetch(f["path"])]
    # Lifted files are rebuilt when an input changed; a GRCh37 file that
    # YBrowse exported (frozen in 2017) is replaced too
    lift_targets = ["grch37", "t2t"] if t2t else ["grch37"]
    lift_pending = [
        target
        for target in lift_targets
        if force or pending or not is_lifted_file(output_dir / TARGETS[target][2])
    ]
    if not pending and not tree_pending and not lift_pending:
        click.echo(f"All files already exist in {output_dir}/", err=True)
        release = read_release(tree_path) or "unknown"
        click.echo(f"  - {tree_path.name} (YFull release {release})", err=True)
        for f in files_to_download:
            click.echo(f"  - {f['path'].relative_to(output_dir)}", err=True)
        for target in lift_targets:
            click.echo(f"  - {TARGETS[target][2]} (lifted from GRCh38)", err=True)
        click.echo("Use --force to re-download.", err=True)
        sys.exit(0)

    for f in files_to_download:
        if f not in pending:
            click.echo(f"Skipping {f['path'].name} (exists)", err=True)

    completed: list[FetchResult] = []
    failed: list[str] = []
    if tree_pending:
        try:
            release = yfull_release or latest_yfull_release()
            completed.append(fetch_yfull_tree(release, tree_path))
            click.echo(f"  Saved YFull tree release {release} to {tree_path}", err=True)
        except (OSError, requests.RequestException) as e:
            click.echo(f"  Failed: {e}", err=True)
            failed.append("YFull tree")
    else:
        click.echo(
            f"Skipping {tree_path.name} (exists; release {read_release(tree_path) or 'unknown'})",
            err=True,
        )

    for f in pending:
        try:
            result = fetch(f["url"], f["path"], f["label"])
            _check_pin(result)
            completed.append(result)
            click.echo(f"  Saved to {f['path']}", err=True)
        except OSError as e:
            click.echo(f"  Failed: {e}", err=True)
            failed.append(f["label"])

    for target in lift_pending:
        try:
            completed.append(_build_lifted(output_dir, target))
        except (OSError, ValueError) as e:
            click.echo(f"  Failed to build {TARGETS[target][2]}: {e}", err=True)
            failed.append(f"{target} SNPs (liftover)")

    if completed:
        click.echo(f"Recorded checksums in {record(output_dir, completed)}", err=True)
        _retire_bundle(output_dir, completed)
    if failed:
        click.echo(
            f"\n{len(failed)} download(s) failed: {', '.join(failed)}. Re-run "
            "'yallhap download' to fetch just those; partial files resume.",
            err=True,
        )
        sys.exit(1)

    click.echo("\nDownload complete!", err=True)
    click.echo("\nUsage:", err=True)
    click.echo("  GRCh37/hg19 VCFs: -s ybrowse_snps_grch37.csv -r grch37", err=True)
    click.echo("  GRCh38/hg38 VCFs: -s ybrowse_snps_grch38.csv -r grch38", err=True)
    if t2t:
        click.echo("  T2T VCFs:         -s ybrowse_snps_t2t.csv -r t2t", err=True)
    click.echo("\nISOGG mode (for standardized haplogroup nomenclature):", err=True)
    click.echo("  Add --isogg to classification commands", err=True)
    click.echo("  ISOGG databases: isogg_snps_grch37.txt, isogg_snps_grch38.txt", err=True)


@main.group(name="bundle")
def bundle_group() -> None:
    """Make versioned, checksummed reference bundles."""


@bundle_group.command(name="create")
@data_dir_option
@click.option("--name", required=True, help="Bundle name, e.g. 2026.10")
@click.option(
    "--base-url",
    "base_urls",
    multiple=True,
    required=True,
    help="https:// URL of a mirror that will serve the files (repeatable), e.g. a Zenodo record",
)
def bundle_create(data_dir: Path, name: str, base_urls: tuple[str, ...]) -> None:
    """
    Write a manifest for the reference files in the data directory.

    The manifest lists each file with its sha256, size and source. Upload the
    files and the manifest to each mirror; 'yallhap download --bundle
    <manifest>' then fetches and verifies the same snapshot anywhere.
    """
    if not all(url.startswith("https://") for url in base_urls):
        raise click.BadParameter("mirrors must be https:// URLs", param_hint="--base-url")
    try:
        path = create_bundle(data_dir, name, base_urls)
    except ValueError as e:
        raise click.ClickException(str(e)) from e
    click.echo(f"Wrote {path}", err=True)
    click.echo(
        "Upload the files it lists, under their base names, and the manifest itself to: "
        + ", ".join(base_urls),
        err=True,
    )


main.add_command(install_skill)


if __name__ == "__main__":
    main()
