#!/usr/bin/env python3
"""
Sweep behind B6c's choice of --branch-error-rate: heuristic --ancient's branch test
against the flat count of 3 it replaced.

Men are drawn from the real YFull tree (seed 7, depth 4 or deeper) and their calls
simulated with scripts/simulate_calls.py's model on GRCh38. Each man is called by the
plain heuristic, by heuristic --ancient with the old flat count (more than 3 ancestral
calls on any branch of the path drops a candidate), and by heuristic --ancient with the
binomial branch test at error rates 0.01, 0.02, 0.05 and 0.10. Cells are full coverage,
10% and 2% of sites at errors 0.001-0.1, plus K6b's udg, non_udg and sparse_2pct
scenarios. Without --commit the output is {cell: {rule: {relation: count}}}. With
--commit, the counts are added under "runs" in a results file with the sweep's
description (results/simulation/b6c_branch_sweep.json), keeping its other runs.

Usage:
    python scripts/branch_test_sweep.py REPO DATA_DIR OUT_JSON WORKERS \
        [--commit 0f786a1 --note "B6c's commit"]
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import random
import sys
from collections import Counter
from datetime import date
from pathlib import Path
from typing import Any

#: Set by setup() before the pool forks, so every worker shares them
G: dict[str, Any] = {}


#: The results file's fields other than "runs"
DESCRIPTION: dict[str, Any] = {
    "description": (
        "Sweep behind B6c's --branch-error-rate and the figures in its CHANGELOG entry: "
        "heuristic --ancient's binomial branch test (rules r0.01-r0.10, the error rate it "
        "assumes) against the flat count of 3 it replaced (flat3), with the plain heuristic "
        "for reference. Counts per cell, rule and relation; a cell's men are drawn once and "
        "called by every rule. Cells: full coverage (120 men), 10% of sites with 2% damage and "
        "2% of sites (200 men each) at errors 0.001-0.1, and K6b's udg, non_udg and "
        "sparse_2pct scenarios (250 men). Each run is keyed by the commit it ran, and was "
        "added by this script's --commit."
    ),
    "tool": "scripts/branch_test_sweep.py",
    "seed": 7,
    "reference": "grch38",
    "tree": "YFull 14.06.0 (yfull_tree.json)",
    "snp_db": "ybrowse_snps_grch38.csv",
    "run_on": "popmix-fast, run from a git archive of each commit",
    "relations": (
        "exact, ancestor, descendant, incompatible (another lineage), no_call; "
        "a relation with no men is left out"
    ),
}


def add_run(
    path: Path, commit: str, note: str, cells: dict[str, Any], day: str | None = None
) -> dict[str, Any]:
    """The results file at path with this run added under its commit, written back."""
    runs = json.loads(path.read_text())["runs"] if path.exists() else {}
    runs = {**runs, commit: {"note": note, "date": day or date.today().isoformat(), "cells": cells}}
    document = {**DESCRIPTION, "runs": runs}
    path.write_text(json.dumps(document, indent=1) + "\n")
    return document


def setup(repo: Path, data: Path) -> None:
    """Load the tree and GRCh38 SNPs from DATA_DIR with REPO's code."""
    sys.path.insert(0, str(repo / "scripts"))
    sys.path.insert(0, str(repo / "src"))
    from simulate_calls import simulate

    from yallhap.classifier import HaplogroupClassifier
    from yallhap.evaluation import score
    from yallhap.snps import SNPDatabase
    from yallhap.tree import Tree

    tree = Tree.from_json(data / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(data / "ybrowse_snps_grch38.csv")
    kw = {"reference": "grch38", "min_depth": 1, "min_quality": 0}
    heur = HaplogroupClassifier(tree, db, **kw)
    anc = HaplogroupClassifier(tree, db, ancient_mode=True, **kw)
    cands = sorted(n for n in heur._node_to_snp_info if tree.get(n).depth >= 4)
    G.update(
        simulate=simulate,
        score=score,
        tree=tree,
        heur=heur,
        anc=anc,
        new=type(anc)._path_contradicted,
        targets=random.Random(7).sample(cands, 250),
    )


def flat3(self, hg, scores):
    """The 2.1 rule: more than 3 ancestral calls on any branch of the path."""
    return (
        max((scores.get(n, {}).get("ancestral", 0) for n in self.tree.path_to_root(hg)), default=0)
        > 3
    )


RULES = ["heuristic", "flat3", "r0.01", "r0.02", "r0.05", "r0.10"]
ERRS = [0.001, 0.01, 0.02, 0.05, 0.10]
#: cell: (share of sites called, error, damage, men)
CELLS = {}
for e in ERRS:
    CELLS[f"full|e{e}"] = (1.0, e, 0.0, 120)
    CELLS[f"f10|e{e}"] = (0.10, e, 0.02, 200)
    CELLS[f"f2|e{e}"] = (0.02, e, 0.0, 200)
CELLS["udg"] = (0.10, 0.005, 0.02, 250)
CELLS["non_udg"] = (0.10, 0.005, 0.15, 250)
CELLS["sparse_2pct"] = (0.02, 0.002, 0.0, 250)


def job(a):
    cell, i = a
    f, e, d, _ = CELLS[cell]
    tree, heur, anc, score = G["tree"], G["heur"], G["anc"], G["score"]
    target = G["targets"][i]
    calls = G["simulate"](
        heur._sites_at_pos,
        set(tree.path_to_root(target)),
        f,
        e,
        d,
        random.Random(f"b6c:{cell}:{i}"),
    )
    res = {"heuristic": score(tree, target, heur.classify_variants(calls, "m").haplogroup).relation}
    for rule in RULES[1:]:
        if rule == "flat3":
            type(anc)._path_contradicted = flat3
        else:
            type(anc)._path_contradicted = G["new"]
            anc.branch_error_rate = float(rule[1:])
        res[rule] = score(tree, target, anc.classify_variants(calls, "m").haplogroup).relation
    return cell, res


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("repo", type=Path, help="checkout or git archive whose code is run")
    parser.add_argument("data", type=Path, help="directory with yfull_tree.json and the SNPs")
    parser.add_argument("out", type=Path, help="JSON file to write")
    parser.add_argument("workers", type=int)
    parser.add_argument("--commit", help="add the counts to OUT_JSON's runs under this commit")
    parser.add_argument("--note", default="", help="what the run at --commit measures")
    args = parser.parse_args()
    setup(args.repo, args.data)
    jobs = [(c, i) for c, v in CELLS.items() for i in range(v[3])]
    random.Random(1).shuffle(jobs)
    tally = {c: {r: Counter() for r in RULES} for c in CELLS}
    with mp.get_context("fork").Pool(args.workers) as pool:
        for cell, res in pool.imap_unordered(job, jobs, chunksize=4):
            for r, rel in res.items():
                tally[cell][r][rel] += 1
    cells = {c: {r: dict(v) for r, v in d.items()} for c, d in tally.items()}
    if args.commit:
        add_run(args.out, args.commit, args.note, cells)
    else:
        args.out.write_text(json.dumps(cells, indent=1))
    print("OK")


if __name__ == "__main__":
    main()
