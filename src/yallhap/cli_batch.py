"""
`yallhap batch`: many VCFs and BAMs, or a VCF's many samples, into one TSV, in parallel.
"""

from __future__ import annotations

import gc
import multiprocessing as mp
import sys
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from multiprocessing.context import BaseContext
from pathlib import Path
from typing import Any

import click

from yallhap.batch_jobs import Job, plan, vcf_samples
from yallhap.classifier import (
    CALL_OK,
    DEFAULT_MIN_PATH_DERIVED,
    DEFAULT_MIN_PATH_DERIVED_BAYESIAN,
    HaplogroupCall,
    HaplogroupClassifier,
)
from yallhap.cli_common import (
    ERROR_RATE,
    EXIT_CODES_HELP,
    EXIT_FILES_FAILED,
    _atomic_write,
    _check_writable,
    _exit_on_error,
    _filter_options,
    _hint_bam_threads,
    _is_bam_file,
    _load_snp_database,
    _load_tree,
    _prepare_t2t_database,
    _refuse_max_tolerance,
    data_dir_option,
    snp_table_option,
)
from yallhap.config import DEFAULTS
from yallhap.report import CALL_COLUMNS, call_row

BAM_THREADS_HINT = (
    "with more --threads than files, the spare ones decompress the BAMs, which about "
    "halves the time a large BAM takes and gives the same calls"
)

# A job's calls, or the error it raised
Outcome = list[HaplogroupCall] | Exception

# Module-level classifier for worker processes (initialized by _init_worker)
_worker_classifier: HaplogroupClassifier | None = None
# A setup error in a worker, raised again for each file it is given, so the file's row
# carries the real message instead of the whole pool breaking
_worker_error: Exception | None = None


def _init_worker(
    tree_path: Path,
    snp_db_path: Path,
    classifier_config: dict[str, Any],
    data_dir: Path,
    snp_table: Path | None = None,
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
        snp_table: --snp-table, which the parent has already written
    """
    global _worker_classifier, _worker_error
    try:
        _worker_classifier = _build_classifier(
            tree_path, snp_db_path, classifier_config, data_dir, snp_table
        )
    except Exception as e:  # raised per file by _classify_file
        _worker_error = e


def _build_classifier(
    tree_path: Path,
    snp_db_path: Path,
    classifier_config: dict[str, Any],
    data_dir: Path,
    snp_table: Path | None = None,
) -> HaplogroupClassifier:
    """Load the tree and SNP database (lifting it for T2T) and build a classifier."""
    tree = _load_tree(tree_path)
    snp_db = _load_snp_database(snp_db_path, tree, snp_table)
    if classifier_config.get("reference") == "t2t":
        snp_db = _prepare_t2t_database(snp_db, data_dir)
    return HaplogroupClassifier(tree=tree, snp_db=snp_db, **classifier_config)


def _pool_context() -> BaseContext | None:
    """
    How batch starts its workers: fork where that is safe, else the platform's default.

    A forked worker uses the classifier the parent built, sharing its pages
    copy-on-write, instead of loading the reference again. macOS can fork, but its
    system libraries may start threads that a fork breaks (why Python made spawn its
    default there); Windows can't fork. With None, each worker loads its own.
    """
    if sys.platform != "darwin" and "fork" in mp.get_all_start_methods():
        return mp.get_context("fork")
    return None


def _classify_in_pool(
    jobs: Sequence[Job],
    threads: int,
    shared: HaplogroupClassifier | None,
    initargs: tuple[Path, Path, dict[str, Any], Path, Path | None],
) -> list[Outcome]:
    """
    Each job's calls, or the error it raised, from `threads` worker processes.

    With `shared` (only where _forks()), the workers are forked and use it; without,
    each loads its own classifier from `initargs` (_init_worker).
    """
    global _worker_classifier
    context = _pool_context()
    if shared is not None:
        # The fork copies this; freezing the GC keeps the workers' collections from
        # writing to (and so copying) the classifier's pages
        _worker_classifier = shared
        gc.freeze()
        pool = ProcessPoolExecutor(max_workers=threads, mp_context=context)
    else:
        pool = ProcessPoolExecutor(
            max_workers=threads, mp_context=context, initializer=_init_worker, initargs=initargs
        )
    outcomes: list[Outcome] = []
    try:
        with pool as executor:
            futures = [executor.submit(_classify_file, job) for job in jobs]
            for job, future in zip(jobs, futures, strict=True):
                try:
                    outcomes.append(future.result())
                except Exception as e:  # one bad file must not lose the others
                    outcomes.append(e)
                _echo_outcome(job, outcomes[-1])
    finally:
        if shared is not None:
            gc.unfreeze()
            _worker_classifier = None
    return outcomes


def _forks() -> bool:
    """Whether batch's workers are forked, and so can share the parent's classifier."""
    context = _pool_context()
    return context is not None and context.get_start_method() == "fork"


def _classify_file(job: Job) -> list[HaplogroupCall]:
    """Run a job with the worker's classifier, which _init_worker or a fork gave it."""
    if _worker_error is not None:
        raise _worker_error
    if _worker_classifier is None:
        raise RuntimeError("Worker classifier not initialized")
    return job.run(_worker_classifier)


@click.command(epilog=EXIT_CODES_HELP)
@click.argument(
    "input_files", nargs=-1, type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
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
    help="Minimum read depth [default: 10; 1 with --ancient, or for calls with a GQ in a "
    "well-covered VCF if --min-quality isn't given either; 3 for a well-covered BAM]",
)
@click.option(
    "--min-quality",
    type=click.IntRange(min=0),
    default=DEFAULTS.min_quality,
    help="Minimum genotype quality (GQ) [default: 20; 0 with --ancient, or for calls with "
    "a depth in a well-covered VCF if --min-depth isn't given either]",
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
    "--all-samples",
    is_flag=True,
    help="Classify every sample of each VCF, one row each, rather than its first",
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
    help=(
        "Number of worker processes. On Linux they share the reference data the main "
        "process loaded; on macOS and Windows each loads its own. Threads beyond one a "
        "file decompress the BAMs (up to 4 more each), which about halves the time a "
        "large BAM takes [default: 1]"
    ),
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
    "--min-posterior",
    type=click.FloatRange(min=0.0, max=1.0),
    default=DEFAULTS.min_posterior,
    show_default=True,
    help="Least posterior a Bayesian call may have; a call with less steps up the tree to "
    "the nearest haplogroup that has it. 0 turns this off",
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
@snp_table_option
@data_dir_option
def batch(
    input_files: tuple[Path, ...],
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
    min_base_quality: int,
    min_mapping_quality: int,
    all_samples: bool,
    output: Path,
    threads: int,
    branch_p_value: float,
    branch_error_rate: float,
    max_tolerance: int | None,
    min_path_derived: int | None,
    min_posterior: float,
    snp_table: Path | None,
    data_dir: Path,
) -> None:
    """
    Batch classify VCF and BAM files.

    Writes one TSV with a row per input file, in input order, or with --all-samples a row
    per sample. Without it each VCF's first sample is classified. The status column is the call's call_status (ok, low_evidence or
    no_call) or error; a file that
    fails is recorded in its row and the others still run.
    """
    _refuse_max_tolerance(max_tolerance)
    try:
        if not input_files:
            raise click.UsageError("batch needs at least one VCF or BAM file")
        _check_writable(output, reads=[*input_files, tree, snp_db])
        depth_filter, quality_filter = _filter_options(ancient, min_depth, min_quality)

        # Process files
        click.echo(f"Processing {len(input_files)} files...", err=True)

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
            "min_depth": depth_filter,
            "min_quality": quality_filter,
            "branch_p_value": branch_p_value,
            "branch_error_rate": branch_error_rate,
            "min_path_derived": min_path_derived,
            "min_posterior": min_posterior,
        }

        # One outcome per job, in input order
        outcomes: list[Outcome]
        # Build the classifier here first at any --threads, so a setup error (an
        # unusable database, missing T2T chains) exits with its own code and message
        # rather than as a worker pool that "terminated abruptly"
        classifier: HaplogroupClassifier | None = _build_classifier(
            tree, snp_db, classifier_config, data_dir, snp_table
        )
        samples = [vcf_samples(path) for path in input_files]
        if not all_samples:
            _note_unread_samples(input_files, samples)
        quality = (min_base_quality, min_mapping_quality)
        jobs = plan(input_files, samples, all_samples, threads, *quality)
        _hint_bam_threads(
            (j.path for j in jobs if j.threads == 1 and _is_bam_file(j.path)), BAM_THREADS_HINT
        )
        actual_threads = min(threads, len(jobs))
        if actual_threads == 1:
            assert classifier is not None
            outcomes = []
            for job in jobs:
                try:
                    outcomes.append(job.run(classifier))
                except Exception as e:  # one bad file must not lose the others
                    outcomes.append(e)
                _echo_outcome(job, outcomes[-1])
        else:
            # Forked workers share the parent's classifier. Spawned ones load the
            # database (and, for T2T, lift it) themselves, so the parent's copy goes
            click.echo(f"Using {actual_threads} parallel workers...", err=True)
            shared = classifier if _forks() else None
            classifier = None
            if shared is None:
                # The Bayesian classifier is in a reference cycle (its site_filter is
                # a bound method of its owner), so dropping the name doesn't free it
                gc.collect()
            outcomes = _classify_in_pool(
                jobs,
                actual_threads,
                shared,
                (tree, snp_db, classifier_config, data_dir, snp_table),
            )

        failed = _write_batch_tsv(output, input_files, jobs, outcomes)
        click.echo(f"Results written to {output}", err=True)

        if failed:
            click.echo(f"Error: {failed} of {len(input_files)} files failed", err=True)
            sys.exit(EXIT_FILES_FAILED)

    except (Exception, KeyboardInterrupt) as e:
        _exit_on_error(e)


BATCH_COLUMNS = ["input", "status", *CALL_COLUMNS, "error"]


def _note_unread_samples(paths: Sequence[Path], samples: Sequence[list[str] | None]) -> None:
    """Say which files have samples that won't be classified."""
    for path, names in zip(paths, samples, strict=True):
        if names and len(names) > 1:
            click.echo(
                f"Note: {path.name} has {len(names)} samples and only the first, {names[0]}, "
                "is classified; --all-samples classifies them all",
                err=True,
            )


def _echo_outcome(job: Job, outcome: Outcome) -> None:
    if isinstance(outcome, Exception):
        click.echo(f"  {job.path.name}: ERROR {outcome}", err=True)
        return
    for call in outcome:
        status = "" if call.call_status == CALL_OK else f" ({call.call_status})"
        name = job.path.name if job.samples is None else f"{job.path.name} {call.sample}"
        click.echo(f"  {name}: {call.haplogroup}{status}", err=True)


def _write_batch_tsv(
    output: Path, inputs: Sequence[Path], jobs: Sequence[Job], outcomes: Sequence[Outcome]
) -> int:
    """
    Write a row per call, in input order, and one for each file that failed.

    status is the call's call_status (ok, low_evidence or no_call), or error (the
    error column says why). A file any of whose jobs failed gets only its error's row.
    Returns how many files failed.
    """
    failed = 0
    by_file: list[list[Outcome]] = [[] for _ in inputs]
    for job, outcome in zip(jobs, outcomes, strict=True):
        by_file[job.file].append(outcome)
    with _atomic_write(output) as f:
        f.write("\t".join(BATCH_COLUMNS) + "\n")
        for path, own in zip(inputs, by_file, strict=True):
            errors = [o for o in own if isinstance(o, Exception)]
            if errors:
                failed += 1
                message = " ".join(str(errors[0]).split()) or type(errors[0]).__name__
                rows = [[str(path), "error"] + [""] * (len(BATCH_COLUMNS) - 3) + [message]]
            else:
                calls = [call for o in own if not isinstance(o, Exception) for call in o]
                rows = [[str(path), c.call_status, *call_row(c), ""] for c in calls]
            f.writelines("\t".join(row) + "\n" for row in rows)
    return failed
