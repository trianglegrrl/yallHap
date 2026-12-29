#!/usr/bin/env python3
"""
Score validation calls against what each man's data can show (C1).

Labels are often made from fuller data than the input: AADR called its
labels from whole BAMs, but the 1240K VCF has only its chrY target sites.
A call can't go below the deepest node on the label's path where the
configuration counts a call in that man (yallhap.evaluation.attainable_node).
The branches it counts on come from the classifier itself, set up as the
configuration ran: its depth and quality filters, --transversions-only, and,
for the heuristic's --ancient, the damage filter, under which a damage-like
derived call counts only when its reads or the sample's damage estimate vouch
for it (H1b, yallhap.damage_evidence). The Bayesian engine models damage and
counts every usable site. This re-scores the calls in calls.tsv (from
scripts/validate_concordance.py) against that node and writes
summary_attainable.json beside it.

The men are scored in chunks by a pool of --workers processes that share one
load of the reference data where the platform allows (validate_concordance's
worker_pool). Each chunk reads the VCF once for every configuration
(yallhap.classifier.read_batches), and holds only its own men's calls.

Example:
    python scripts/score_attainable.py results/aadr_v66p1 \\
        --vcf work/aadr_v66p1_1240K.males.chrY.vcf.gz \\
        --bundle /references/yallhap/bundle-2026.10 --reference grch37
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
from collections import Counter
from functools import cache
from pathlib import Path
from types import ModuleType

import click

from yallhap.classifier import HaplogroupClassifier, read_batches
from yallhap.evaluation import attainable_node, score_against_attainable, summarize
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

SNP_FILES = {"grch37": "ybrowse_snps_grch37.csv", "grch38": "ybrowse_snps_grch38.csv"}
FILTERS = ("min_depth", "min_quality")
SUMMARY = "summary.json"


@cache
def _validate_concordance() -> ModuleType:
    """scripts/validate_concordance.py, whose config_options are the CLI's (C7)."""
    path = Path(__file__).with_name("validate_concordance.py")
    spec = importlib.util.spec_from_file_location("validate_concordance", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def config_filters(
    recorded: dict[str, dict[str, object]], configs: list[str]
) -> dict[str, dict[str, object]]:
    """
    Each configuration's options with its depth and quality filters: summary.json's
    where it records them, else validate_concordance's for a configuration of that
    name. A configuration with neither is refused rather than read with guessed filters.
    """
    known = _validate_concordance().config_options()
    options = {}
    for config in configs:
        own = {**known.get(config, {}), **recorded.get(config, {})}
        missing = [f for f in FILTERS if f not in own]
        if missing:
            raise click.ClickException(
                f"configuration {config!r} records no {' or '.join(missing)} in summary.json "
                "and isn't one of validate_concordance's"
            )
        options[config] = own
    return options


def _minimum(value: object) -> int | None:
    """A recorded filter: a number, or None for the classifier's own default."""
    return None if value is None else int(value)  # type: ignore[call-overload]


def filter_groups(
    options: dict[str, dict[str, object]],
) -> dict[tuple[int | None, int | None], list[str]]:
    """Configurations by (min_depth, min_quality): each group shares one read of the VCF."""
    groups: dict[tuple[int | None, int | None], list[str]] = {}
    for config, own in options.items():
        key = (_minimum(own["min_depth"]), _minimum(own["min_quality"]))
        groups.setdefault(key, []).append(config)
    return groups


def config_classifier(
    tree: Tree, db: SNPDatabase, reference: str, options: dict[str, object]
) -> HaplogroupClassifier:
    """A classifier with the configuration's filters and site options."""
    return HaplogroupClassifier(
        tree,
        db,
        reference=reference,  # type: ignore[arg-type]
        min_depth=_minimum(options["min_depth"]),
        min_quality=_minimum(options["min_quality"]),
        ancient_mode=bool(options.get("ancient_mode")),
        transversions_only=bool(options.get("transversions_only")),
        bayesian=bool(options.get("bayesian")),
    )


def counted_nodes(clf: HaplogroupClassifier, variants: dict[int, Variant]) -> set[str]:
    """
    The branches with at least one call the classifier counts for a man: calls
    that pass its depth and quality filters (as read_batch applies them), after,
    in the heuristic's --ancient, its damage filter (H1b). The Bayesian engine
    models damage instead and counts every usable site.
    """
    kept = clf._filter.keep(variants)
    damage_filter = clf.ancient_mode and not clf.bayesian
    scores = clf._score_haplogroups(kept, damage_filter=damage_filter)
    return {node for node, c in scores.items() if c["derived"] + c["ancestral"] > 0}


def attainable_from_counts(tree: Tree, label: str, counted: set[str]) -> str:
    """A man's attainable node from the branches the classifier counted calls on."""
    return attainable_node(tree, label, {n for n in tree.path_to_root(label) if n in counted})


def median_gap(gap: Counter[int]) -> int | None:
    """Median levels a label lies below its attainable node, over the men for whom it does."""
    short = sorted(Counter({k: v for k, v in gap.items() if k > 0}).elements())
    return short[len(short) // 2] if short else None


# Per process: the tree and each configuration's classifier (_init_worker)
_STATE: dict[str, object] = {}


def _init_worker(bundle: str, reference: str, options: dict[str, dict[str, object]]) -> None:
    """Load the tree and SNP database once and build each configuration's classifier."""
    tree = Tree.from_json(Path(bundle) / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(Path(bundle) / SNP_FILES[reference])
    _STATE["tree"] = tree
    _STATE["groups"] = list(filter_groups(options).values())
    _STATE["classifiers"] = {
        config: config_classifier(tree, db, reference, own) for config, own in options.items()
    }


def _attainable(vcf: str, samples: list[str], labels: list[str]) -> dict[str, list[str]]:
    """Each configuration's attainable node for one chunk of men, reading the VCF once."""
    tree: Tree = _STATE["tree"]  # type: ignore[assignment]
    classifiers: dict[str, HaplogroupClassifier] = _STATE["classifiers"]  # type: ignore[assignment]
    groups: list[list[str]] = _STATE["groups"]  # type: ignore[assignment]
    readers = [classifiers[group[0]] for group in groups]
    attainable: dict[str, list[str]] = {}
    for group, sample_variants in zip(groups, read_batches(readers, vcf, samples), strict=True):
        for config in group:
            clf = classifiers[config]
            attainable[config] = [
                attainable_from_counts(tree, label, counted_nodes(clf, sample_variants[s]))
                for s, label in zip(samples, labels, strict=True)
            ]
    return attainable


def _attainable_chunk(
    vcf: str, samples: list[str], labels: list[str]
) -> tuple[dict[str, list[str]], int, float]:
    """_attainable in a worker, with the worker's pid and peak RSS."""
    concordance = _validate_concordance()
    return _attainable(vcf, samples, labels), os.getpid(), concordance.peak_rss_gb()


def refuse_missing_rows(results: Path, n_rows: int) -> None:
    """Stop when calls.tsv has fewer or more rows than the men summary.json counts.

    summary_attainable.json is read beside summary.json as the same men scored another
    way. Scored from a calls.tsv that rows were taken out of, it would count fewer men
    and say nothing of it.
    """
    summary_path = results / SUMMARY
    if not summary_path.exists():
        return
    men = json.loads(summary_path.read_text()).get("n_samples")
    if men is None or men == n_rows:
        return
    raise click.ClickException(
        f"{results}: calls.tsv has {n_rows:,} rows but summary.json counts {men:,} men, so "
        "summary_attainable.json would not be of the summary's men. Rows have been taken "
        "out of results/aadr_v66p1/calls.tsv on purpose (VALIDATION_TESTING.md, Reproducing "
        "the concordance results); its summary_attainable.json was scored before that. "
        "Score the output of a full run of validate_concordance.py instead."
    )


@click.command()
@click.argument("results", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--vcf", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--bundle", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--reference", type=click.Choice(sorted(SNP_FILES)), default="grch37")
@click.option(
    "--workers",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help="Processes scoring chunks of men; 1 scores them in this process",
)
@click.option(
    "--chunk",
    type=click.IntRange(min=1),
    default=None,
    help="Men per chunk; each chunk reads the VCF once [default: two chunks a worker]",
)
def main(
    results: Path, vcf: Path, bundle: Path, reference: str, workers: int, chunk: int | None
) -> None:
    """Re-score RESULTS/calls.tsv against each man's attainable node."""
    with open(results / "calls.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    refuse_missing_rows(results, len(rows))
    concordance = _validate_concordance()
    tree = Tree.from_json(bundle / "yfull_tree.json")
    configs = [c[: -len(".call")] for c in rows[0] if c.endswith(".call")]
    samples = [r["sample"] for r in rows]
    labels = [r["label_node"] for r in rows]
    summary_path = results / SUMMARY
    recorded = (
        json.loads(summary_path.read_text()).get("configs", {}) if summary_path.exists() else {}
    )
    options = config_filters(recorded, configs)

    attainable: dict[str, list[str]] = {c: [] for c in configs}
    parts: list[tuple[list[str], list[str]]] = []
    start = 0
    for part in concordance.chunks_of(samples, workers, chunk):
        parts.append((part, labels[start : start + len(part)]))
        start += len(part)
    init = (str(bundle), reference, options)
    worker_rss: dict[int, float] = {}
    if workers == 1:
        _init_worker(*init)
        outcomes = [_attainable(str(vcf), part, part_labels) for part, part_labels in parts]
    else:
        with concordance.worker_pool(workers, _init_worker, init) as pool:
            futures = [
                pool.submit(_attainable_chunk, str(vcf), part, part_labels)
                for part, part_labels in parts
            ]
            outcomes = []
            for future in futures:
                outcome, pid, rss = future.result()
                worker_rss[pid] = max(rss, worker_rss.get(pid, 0.0))
                outcomes.append(outcome)
    for outcome in outcomes:
        for config in configs:
            attainable[config].extend(outcome[config])
    # The label-vs-attainable gap is reported for the configuration with no site restriction
    reference_config = next((c for c in configs if not options[c].get("ancient_mode")), configs[0])
    gap = Counter(
        tree.get(label).depth - tree.get(node).depth
        for label, node in zip(labels, attainable[reference_config], strict=True)
    )

    summary = {
        "results": results.name,
        "metric": (
            "relation of the call to the deepest node on the label's path where the "
            "configuration counts a call; a call off the label's lineage is incompatible"
        ),
        "label_equals_attainable": gap[0],
        "label_deeper_than_attainable": sum(v for k, v in gap.items() if k > 0),
        "median_levels_label_below_attainable": median_gap(gap),
        "results_by_config": {
            c: summarize(
                score_against_attainable(tree, r["label_node"], node, r[f"{c}.call"])
                for r, node in zip(rows, attainable[c], strict=True)
            )
            for c in configs
        },
    }
    summary["peak_rss_gb"] = concordance.memory_record(worker_rss)
    out = results / "summary_attainable.json"
    out.write_text(json.dumps(summary, indent=2) + "\n")
    click.echo(f"Wrote {out}", err=True)


if __name__ == "__main__":
    main()
