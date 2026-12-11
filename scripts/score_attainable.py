#!/usr/bin/env python3
"""
Score validation calls against what each man's data can show (C1).

Labels are often made from fuller data than the input: AADR called its
labels from whole BAMs, but the 1240K VCF has only its chrY target sites.
A call can't go below the deepest node on the label's path that has a site
called in that man (yallhap.evaluation.attainable_node). This re-scores the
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

from yallhap.classifier import HaplogroupClassifier
from yallhap.evaluation import attainable_node, score_against_attainable, summarize
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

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
    node_rows = {
        node: [positions[pos] for pos, _ in sites if pos in positions]
        for node, sites in clf._node_to_snp_info.items()
    }

    attainable, gap = {}, Counter()
    for col, row in enumerate(rows):
        label = row["label_node"]
        informative = {
            n for n in tree.path_to_root(label) if any(called[r, col] for r in node_rows.get(n, ()))
        }
        attainable[row["sample"]] = attainable_node(tree, label, informative)
        gap[tree.get(label).depth - tree.get(attainable[row["sample"]]).depth] += 1

    summary = {
        "results": results.name,
        "metric": (
            "relation of the call to the deepest node on the label's path with a called site; "
            "a call off the label's lineage is incompatible"
        ),
        "label_equals_attainable": gap[0],
        "label_deeper_than_attainable": sum(v for k, v in gap.items() if k > 0),
        "median_levels_label_below_attainable": sorted(gap.elements())[len(samples) // 2],
        "results_by_config": {
            c: summarize(
                score_against_attainable(
                    tree, r["label_node"], attainable[r["sample"]], r[f"{c}.call"]
                )
                for r in rows
            )
            for c in configs
        },
    }
    out = results / "summary_attainable.json"
    out.write_text(json.dumps(summary, indent=2) + "\n")
    click.echo(f"Wrote {out}", err=True)


if __name__ == "__main__":
    main()
