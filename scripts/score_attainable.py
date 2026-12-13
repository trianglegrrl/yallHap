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

Each group of configurations sharing depth and quality filters reads the VCF
once, and holds every man's calls in memory while it is scored.

Example:
    python scripts/score_attainable.py results/aadr_v66p1 \\
        --vcf work/aadr_v66p1_1240K.males.chrY.vcf.gz \\
        --bundle /references/yallhap/bundle-2026.10 --reference grch37
"""

from __future__ import annotations

import csv
import importlib.util
import json
from collections import Counter
from pathlib import Path
from types import ModuleType

import click

from yallhap.classifier import HaplogroupClassifier
from yallhap.evaluation import attainable_node, score_against_attainable, summarize
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

SNP_FILES = {"grch37": "ybrowse_snps_grch37.csv", "grch38": "ybrowse_snps_grch38.csv"}
FILTERS = ("min_depth", "min_quality")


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


def filter_groups(options: dict[str, dict[str, object]]) -> dict[tuple[int, int], list[str]]:
    """Configurations by (min_depth, min_quality): each group shares one read of the VCF."""
    groups: dict[tuple[int, int], list[str]] = {}
    for config, own in options.items():
        key = (int(own["min_depth"]), int(own["min_quality"]))  # type: ignore[call-overload]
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
        min_depth=int(options["min_depth"]),  # type: ignore[call-overload]
        min_quality=int(options["min_quality"]),  # type: ignore[call-overload]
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
    kept = {pos: v for pos, v in variants.items() if clf._passes_filters(v)}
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


@click.command()
@click.argument("results", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--vcf", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--bundle", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--reference", type=click.Choice(sorted(SNP_FILES)), default="grch37")
def main(results: Path, vcf: Path, bundle: Path, reference: str) -> None:
    """Re-score RESULTS/calls.tsv against each man's attainable node."""
    tree = Tree.from_json(bundle / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(bundle / SNP_FILES[reference])

    with open(results / "calls.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    configs = [c[: -len(".call")] for c in rows[0] if c.endswith(".call")]
    samples = [r["sample"] for r in rows]
    labels = [r["label_node"] for r in rows]
    summary_path = results / "summary.json"
    recorded = (
        json.loads(summary_path.read_text()).get("configs", {}) if summary_path.exists() else {}
    )
    options = config_filters(recorded, configs)

    attainable: dict[str, list[str]] = {}
    for group in filter_groups(options).values():
        classifiers = {c: config_classifier(tree, db, reference, options[c]) for c in group}
        sample_variants = classifiers[group[0]].read_batch(vcf, samples)
        for config, clf in classifiers.items():
            attainable[config] = [
                attainable_from_counts(tree, label, counted_nodes(clf, sample_variants[s]))
                for s, label in zip(samples, labels, strict=True)
            ]
        del sample_variants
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
    out = results / "summary_attainable.json"
    out.write_text(json.dumps(summary, indent=2) + "\n")
    click.echo(f"Wrote {out}", err=True)


if __name__ == "__main__":
    main()
