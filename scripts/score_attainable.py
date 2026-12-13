#!/usr/bin/env python3
"""
Score validation calls against what each man's data can show (C1).

Labels are often made from fuller data than the input: AADR called its
labels from whole BAMs, but the 1240K VCF has only its chrY target sites.
A call can't go below the deepest node on the label's path that has a site
called in that man and usable by the configuration (yallhap.evaluation.
attainable_node; --transversions-only drops transitions). For the heuristic's
--ancient the node comes from the calls the classifier itself counts for that
man: a damage-like derived call counts only when its reads or the sample's
damage estimate vouch for it (H1b, yallhap.damage_evidence). This re-scores the
calls in calls.tsv (from scripts/validate_concordance.py) against that node
and writes summary_attainable.json beside it.

Example:
    python scripts/score_attainable.py results/aadr_v66p1 \\
        --vcf work/aadr_v66p1_1240K.males.chrY.vcf.gz \\
        --bundle /references/yallhap/bundle-2026.10 --reference grch37
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import click
import numpy as np

from yallhap.ancient import is_transversion
from yallhap.classifier import HaplogroupClassifier
from yallhap.evaluation import attainable_node, score_against_attainable, summarize
from yallhap.snps import SNP, SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

SNP_FILES = {"grch37": "ybrowse_snps_grch37.csv", "grch38": "ybrowse_snps_grch38.csv"}


def called_matrix(vcf: Path, samples: list[str]) -> tuple[dict[int, int], np.ndarray]:
    """Position -> row, and a sites x samples boolean matrix of calls."""
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")[9:]
                break
        columns = np.array([header.index(s) for s in samples])
        rows, positions = [], {}
        for i, line in enumerate(f):
            fields = line.rstrip("\n").split("\t")
            positions[int(fields[1])] = i
            # GT is the first FORMAT field; missing is "." or "./." (gnomAD)
            gts = [fields[9 + c].split(":", 1)[0] for c in columns]
            rows.append(np.array([not g.startswith(".") for g in gts]))
    return positions, np.vstack(rows)


def site_usable(options: dict[str, object], snp: SNP) -> bool:
    """
    Whether a configuration can use a site at all, whatever a man's genotype there is.

    --transversions-only drops transitions. Every other site is usable: the
    Bayesian engine models damage, and whether the heuristic's --ancient counts a
    call at a C>T or G>A site depends on the man's reads and damage, so those
    configurations take their attainable node from counted_nodes instead.
    """
    return not (
        options.get("transversions_only") and not is_transversion(snp.ancestral, snp.derived)
    )


def counts_per_man(options: dict[str, object]) -> bool:
    """Whether a configuration's attainable node depends on each man's calls (H1b)."""
    return bool(options.get("ancient_mode")) and not options.get("bayesian")


def counted_nodes(clf: HaplogroupClassifier, variants: dict[int, Variant]) -> set[str]:
    """The branches with at least one call the classifier counts for a man."""
    scores = clf._score_haplogroups(variants)
    return {node for node, c in scores.items() if c["derived"] + c["ancestral"] > 0}


def attainable_from_counts(tree: Tree, label: str, counted: set[str]) -> str:
    """A man's attainable node from the branches the classifier counted calls on."""
    return attainable_node(tree, label, {n for n in tree.path_to_root(label) if n in counted})


def config_node_rows(
    node_sites: dict[str, list[tuple[int, SNP]]],
    positions: dict[int, int],
    options: dict[str, object],
) -> dict[str, list[int]]:
    """Node -> rows of the called matrix for the sites on it that the configuration can use."""
    return {
        node: [
            positions[pos] for pos, snp in sites if pos in positions and site_usable(options, snp)
        ]
        for node, sites in node_sites.items()
    }


def attainable_nodes(
    tree: Tree, labels: list[str], node_rows: dict[str, list[int]], called: np.ndarray
) -> list[str]:
    """Each man's attainable node: deepest on his label's path with a usable site called."""
    nodes = []
    for col, label in enumerate(labels):
        informative = {
            n for n in tree.path_to_root(label) if any(called[r, col] for r in node_rows.get(n, ()))
        }
        nodes.append(attainable_node(tree, label, informative))
    return nodes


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
    clf = HaplogroupClassifier(tree, db, reference=reference)  # type: ignore[arg-type]

    with open(results / "calls.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    configs = [c[: -len(".call")] for c in rows[0] if c.endswith(".call")]
    samples = [r["sample"] for r in rows]
    positions, called = called_matrix(vcf, samples)
    node_sites = {
        node: [(pos, clf._snp_name_to_snp[name]) for pos, name in sites]
        for node, sites in clf._node_to_snp_info.items()
    }
    summary_path = results / "summary.json"
    config_options = (
        json.loads(summary_path.read_text()).get("configs", {}) if (summary_path.exists()) else {}
    )

    labels = [r["label_node"] for r in rows]
    attainable: dict[str, list[str]] = {}
    # The heuristic's --ancient decides each damage-like call from the man's reads and
    # damage (H1b), so its attainable node comes from the calls it counts
    sample_variants = (
        clf.read_batch(vcf, samples)
        if any(counts_per_man(config_options.get(c, {})) for c in configs)
        else {}
    )
    for config in configs:
        options = config_options.get(config, {})
        if counts_per_man(options):
            config_clf = HaplogroupClassifier(
                tree,
                db,
                reference=reference,  # type: ignore[arg-type]
                ancient_mode=True,
                transversions_only=bool(options.get("transversions_only")),
            )
            attainable[config] = [
                attainable_from_counts(tree, label, counted_nodes(config_clf, sample_variants[s]))
                for s, label in zip(samples, labels, strict=True)
            ]
        else:
            node_rows = config_node_rows(node_sites, positions, options)
            attainable[config] = attainable_nodes(tree, labels, node_rows, called)
    # The label-vs-attainable gap is reported for the configuration with no site restriction
    reference_config = next(
        (c for c in configs if not config_options.get(c, {}).get("ancient_mode")), configs[0]
    )
    gap = Counter(
        tree.get(label).depth - tree.get(node).depth
        for label, node in zip(labels, attainable[reference_config], strict=True)
    )

    summary = {
        "results": results.name,
        "metric": (
            "relation of the call to the deepest node on the label's path with a called site "
            "the configuration can use; a call off the label's lineage is incompatible"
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
