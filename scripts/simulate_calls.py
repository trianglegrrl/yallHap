#!/usr/bin/env python3
"""
Simulate men of known haplogroup on the real tree and score each engine.

For each man, a node is drawn from the tree (depth 4 or more, with sites).
Each tree site is called with probability F; a call reads the other allele
with probability FLIP, and a C or G then reads T or A with probability
DAMAGE (deamination). Every configuration runs with min_depth=1 and
min_quality=0, and each call is scored against the true node.

Each man's calls are seeded from --seed, the scenario name and his index,
so a run is reproducible.

Example:
    python scripts/simulate_calls.py --tree yfull_tree.json \\
        --snp-db ybrowse_snps_grch38.csv --men 80 \\
        --scenario adna_udg=0.1,0.005,0.02 --scenario adna_nonudg=0.1,0.005,0.15
"""

from __future__ import annotations

import random
import time
from collections import Counter
from pathlib import Path

import click

from yallhap.classifier import HaplogroupClassifier
from yallhap.evaluation import ANCESTOR, DESCENDANT, EXACT, INCOMPATIBLE, NO_CALL, score
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

CONFIGS = {
    "Heuristic": {},
    "Heuristic, ancient": {"ancient_mode": True},
    "Bayesian": {"bayesian": True},
    "Bayesian, ancient": {"bayesian": True, "ancient_mode": True},
}
DAMAGE = {"C": "T", "G": "A"}
COLUMNS = (EXACT, ANCESTOR, DESCENDANT, INCOMPATIBLE, NO_CALL)


def simulate(sites, path, f, flip, damage, rng, gq=None):  # type: ignore[no-untyped-def]
    """One man's calls: position -> Variant, with genotype quality gq (None: no GQ)."""
    calls = {}
    for pos, entries in sites.items():
        if rng.random() >= f:
            continue
        on_path = [snp for node, snp in entries if node in path]
        snp = on_path[0] if on_path else entries[0][1]
        true = snp.derived if on_path else snp.ancestral
        other = snp.ancestral if on_path else snp.derived
        base = other if rng.random() < flip else true
        if base in DAMAGE and rng.random() < damage:
            base = DAMAGE[base]
        calls[pos] = Variant("Y", pos, base, (), genotype=0, quality=gq)
    return calls


@click.command()
@click.option("--tree", "tree_path", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--snp-db", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--reference", type=click.Choice(["grch37", "grch38"]), default="grch38")
@click.option("--men", type=click.IntRange(min=1), default=80, show_default=True)
@click.option("--seed", type=int, default=7, show_default=True)
@click.option(
    "--gq",
    type=click.IntRange(min=0),
    default=None,
    help="Genotype quality on every call [default: none, as in a VCF without GQ]",
)
@click.option(
    "--min-path-derived",
    type=click.IntRange(min=1),
    default=None,
    help="The classifier's evidence floor [default: the engine's]",
)
@click.option(
    "--scenario",
    "scenarios",
    multiple=True,
    required=True,
    help="NAME=F,FLIP,DAMAGE: share of sites called, error rate, deamination rate",
)
def main(
    tree_path: Path,
    snp_db: Path,
    reference: str,
    men: int,
    seed: int,
    gq: int | None,
    min_path_derived: int | None,
    scenarios: tuple[str, ...],
) -> None:
    """Print, per scenario, how each configuration's calls relate to the true node."""
    tree = Tree.from_json(tree_path)
    db = SNPDatabase.from_ybrowse_gff_csv(snp_db)
    classifiers = {
        name: HaplogroupClassifier(
            tree,
            db,
            reference=reference,  # type: ignore[arg-type]
            min_depth=1,
            min_quality=0,
            min_path_derived=min_path_derived,
            **options,  # type: ignore[arg-type]
        )
        for name, options in CONFIGS.items()
    }
    first = next(iter(classifiers.values()))
    sites = first._sites_at_pos
    candidates = sorted(n for n in first._node_to_snp_info if tree.get(n).depth >= 4)
    targets = random.Random(seed).sample(candidates, men)

    for spec in scenarios:
        name, values = spec.split("=", 1)
        f, flip, damage = (float(v) for v in values.split(","))
        counts = {config: Counter() for config in classifiers}
        started = time.time()
        for i, target in enumerate(targets):
            rng = random.Random(f"{seed}:{name}:{i}")
            calls = simulate(sites, set(tree.path_to_root(target)), f, flip, damage, rng, gq)
            for config, classifier in classifiers.items():
                call = classifier.classify_variants(calls, f"man{i}").haplogroup
                counts[config][score(tree, target, call).relation] += 1
        click.echo(
            f"\n### {name}: {f:g} of sites called, error {flip:g}, damage {damage:g}"
            f" ({men} men, floor {min_path_derived or 'default'}, GQ {gq}, {time.time() - started:.0f} s)\n"
        )
        click.echo("| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |")
        click.echo("|---|---:|---:|---:|---:|---:|")
        for config, c in counts.items():
            click.echo(f"| {config} | " + " | ".join(str(c[k]) for k in COLUMNS) + " |")


if __name__ == "__main__":
    main()
