"""
`yallhap classify`: one sample from a VCF or BAM.
"""

from __future__ import annotations

import sys
from pathlib import Path

import click

from yallhap import bgzf
from yallhap.classifier import (
    CALL_LOW_EVIDENCE,
    DEFAULT_MIN_PATH_DERIVED,
    DEFAULT_MIN_PATH_DERIVED_BAYESIAN,
    HaplogroupCall,
    HaplogroupClassifier,
    default_min_path_derived,
)
from yallhap.cli_common import (
    ERROR_RATE,
    EXIT_CODES_HELP,
    EXIT_NO_CALL,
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
from yallhap.contamination import DEEP_BRANCHES, ContaminationResult, deepest_branch_sites
from yallhap.contamination import estimate_contamination as estimate_contamination_rate
from yallhap.report import ClassifyExtras, IsoggLabel, write_result
from yallhap.snps import SNP
from yallhap.vcf import Variant

BAM_THREADS_HINT = (
    "--threads 4 about halves the time a large BAM takes to read, and gives the same call"
)


@click.command(epilog=EXIT_CODES_HELP)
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
    "--threads",
    type=click.IntRange(min=1),
    default=1,
    help=(
        "Threads for reading a BAM: those past the first decompress it (up to 4 of them), "
        "which about halves the time a large BAM takes. The call is the same "
        "(BAM input only) [default: 1]"
    ),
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
@click.option(
    "--isogg",
    is_flag=True,
    help="Include ISOGG haplogroup name in output",
)
@snp_table_option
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
    threads: int,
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
    min_posterior: float,
    isogg: bool,
    snp_table: Path | None,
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
        depth_filter, quality_filter = _filter_options(ancient, min_depth, min_quality)
        bgzf.require_complete(input_file)

        # Load tree
        click.echo(f"Loading tree from {tree}...", err=True)
        tree_obj = _load_tree(tree)

        # Load SNP database (auto-detect format)
        click.echo(f"Loading SNP database from {snp_db}...", err=True)
        snp_db_obj = _load_snp_database(snp_db, tree_obj, snp_table)

        # Handle T2T reference: need to liftover positions
        if reference == "t2t":
            snp_db_obj = _prepare_t2t_database(snp_db_obj, data_dir)

        # Create classifier
        classifier = HaplogroupClassifier(
            tree=tree_obj,
            snp_db=snp_db_obj,
            reference=reference,  # type: ignore
            min_depth=depth_filter,
            min_quality=quality_filter,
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
            min_posterior=min_posterior,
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
            if threads == 1:
                _hint_bam_threads([input_file], BAM_THREADS_HINT)
            # One pileup serves the call and --estimate-contamination
            calls, sample_name = classifier._read_bam_calls(
                input_file, min_base_quality, min_mapping_quality, threads
            )
            result = classifier._classify_bam_calls(calls, sample_name)
        else:
            if threads > 1:
                click.echo("Note: --threads is ignored for VCF input; one reads it", err=True)
            calls, sample_name = classifier._read_vcf_calls(input_file, sample)
            result = classifier._classify_calls(calls, sample_name)

        # Fields the user asked for; each is written even when it has no value
        floor = min_path_derived or default_min_path_derived(bayesian)
        isogg_label = None
        if isogg or isogg_db:
            found = (
                isogg_mapper.lookup(result.haplogroup)
                if isogg_mapper and result.haplogroup != "NA"
                else None
            )
            isogg_label = IsoggLabel(
                found.haplogroup if found else None, found.status if found else None
            )
        contamination = None
        if estimate_contamination:
            # A VCF's calls have passed the depth filter if they have a depth
            variants = calls.variants()
            min_reads = classifier.min_depth
            if is_bam:
                min_reads = classifier._filter.bam_min_depth(v.depth for v in variants.values())
            else:
                variants = {
                    pos: v
                    for pos, v in variants.items()
                    if v.depth is not None or sum(v.allele_depth or ()) >= min_reads
                }
                min_reads = 1
            contamination = _estimate_contamination(
                classifier,
                result,
                variants,
                error_rate,
                min_reads,
                transversions_only or ancient,
            )
        extras = ClassifyExtras(
            branch_p_value, branch_error_rate, floor, min_posterior, isogg_label, contamination
        )

        # Output result
        if output:
            with _atomic_write(output) as f:
                write_result(result, f, output_format, extras)
            click.echo(f"Result written to {output}", err=True)
        else:
            write_result(result, sys.stdout, output_format, extras)
        if tsv_out:
            with _atomic_write(tsv_out) as f:
                write_result(result, f, "tsv", extras)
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


def _estimate_contamination(
    classifier: HaplogroupClassifier,
    result: HaplogroupCall,
    variants: dict[int, Variant],
    error_rate: float,
    min_depth: int,
    transversions_only: bool,
) -> tuple[ContaminationResult, ContaminationResult]:
    """
    Estimate contamination from the called lineage's sites (see yallhap.contamination).

    `variants` is the read the call was made from, and min_depth the fewest reads a
    site needs. Returns the estimate over the
    whole path and over its deepest branches alone.
    """
    if result.haplogroup == "NA":
        click.echo("Contamination: no haplogroup was called, so no estimate", err=True)
        none = ContaminationResult(None, None, None, 0, 0)
        return none, none

    def estimate(sites: list[tuple[int, SNP]]) -> ContaminationResult:
        return estimate_contamination_rate(
            variants,
            sites,
            error_rate=error_rate,
            min_depth=min_depth,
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


def _na_note(result: HaplogroupCall, min_path_derived: int) -> str:
    """Why a classify result is NA, for stderr."""
    if result.call_status == CALL_LOW_EVIDENCE and result.snp_stats.path_derived == 0:
        return (
            "No call (low_evidence): the derived calls are too inconsistent to place the "
            "sample; in heuristic --ancient mode, see --branch-p-value, and with "
            "--bayesian, --min-posterior."
        )
    if result.call_status == CALL_LOW_EVIDENCE:
        return (
            f"No call (low_evidence): {result.snp_stats.path_derived} derived calls on the "
            f"best path, fewer than --min-path-derived {min_path_derived}, or too "
            "inconsistent to place the sample. See alternative_calls."
        )
    return "No call: no tree site was derived after the filters."
