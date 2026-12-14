#!/usr/bin/env python3
"""
G11 prototype measurements: the heuristic's candidate rules on simulated men (not for release).

On the prototype commits (a39d743 to 0e6861b on task-g11) src/yallhap/heuristic.py chose
the rule per call by $YALLHAP_G11_RULE, so one load of the reference served every rule;
G11 kept walk:2 and removed the switch. Two parts:

    downsample  C5's arms on simulated men: each man simulated at full coverage
                (scripts/simulate_calls.py's model; every tree site called, or with
                --universe the sites on a simulated cohort's paths), then
                down-sampled to 10-1,000 of his called sites, 3 replicates, as
                scripts/downsample_agreement.py does with gnomAD men. Scored against
                the simulated branch, and against the man's own full-coverage call by
                the same engine and rule (C5's truth).
    g2          the cells of results/simulation/g2_sweep.json, re-run for the
                heuristic configurations under every rule, with the same men and seeds
                as scripts/simulate_calls.py.

To compare rules, run this from a git archive of 0e6861b. On later code only
--rules current runs, which measures that code's own rule.

Usage:
    python scripts/g11_measure.py downsample DATA_DIR OUT_JSON --workers 40
    python scripts/g11_measure.py g2 DATA_DIR OUT_JSON --workers 40
"""

from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import random
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from simulate_calls import simulate  # noqa: E402

from yallhap import heuristic  # noqa: E402
from yallhap.classifier import HaplogroupClassifier, is_major_clade  # noqa: E402
from yallhap.evaluation import EXACT, INCOMPATIBLE, NO_CALL, score  # noqa: E402
from yallhap.snps import SNPDatabase  # noqa: E402
from yallhap.tree import Tree  # noqa: E402

RULES = (
    "current",
    "descend:1",
    "descend:2",
    "lineage_tiers",
    "inherit",
    "walk:2",
    "walk:2u",
    "walk:3u",
)
MODES = {"Heuristic": {}, "Heuristic, ancient": {"ancient_mode": True}}
SITE_COUNTS = (10, 30, 100, 300, 1000)
REPLICATES = 3
ERRORS = (0.0005, 0.002)
METRICS = ("exact", "same_major_clade", "off_lineage", "no_call")
G: dict[str, Any] = {}


def setup(data: Path, men: int, seed: int, universe: int = 0) -> None:
    tree = Tree.from_json(data / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(data / "ybrowse_snps_grch38.csv")
    kw: dict[str, Any] = {"reference": "grch38", "min_depth": 1, "min_quality": 0}
    classifiers = {name: HaplogroupClassifier(tree, db, **kw, **o) for name, o in MODES.items()}
    classifiers["Bayesian"] = HaplogroupClassifier(tree, db, bayesian=True, **kw)
    first = classifiers["Heuristic"]
    candidates = sorted(n for n in first._node_to_snp_info if tree.get(n).depth >= 4)
    targets = random.Random(seed).sample(candidates, men)
    sites = first._sites_at_pos
    if universe:
        sites, cohort = _cohort_sites(classifiers["Heuristic"], targets, candidates, universe, seed)
        G["cohort"] = cohort
    G.update(tree=tree, classifiers=classifiers, sites=sites, targets=targets, seed=seed)


def _cohort_sites(
    clf: HaplogroupClassifier, men: list[str], candidates: list[str], size: int, seed: int
) -> tuple[dict, int]:
    """The tree sites a variant-site VCF of a cohort would hold: those on the path of some
    man in it. The men measured come first, then others at random until there are `size`."""
    by_node: dict[str, set[int]] = defaultdict(set)
    for node, info in clf._node_to_snp_info.items():
        by_node[node].update(pos for pos, _ in info)
    others = [
        c for c in random.Random(seed + 1).sample(candidates, len(candidates)) if c not in men
    ]
    kept: set[int] = set()
    cohort = 0
    for target in [*men, *others]:
        if len(kept) >= size and cohort >= len(men):
            break
        for node in clf.tree.path_to_root(target):
            kept |= by_node.get(node, set())
        cohort += 1
    return {p: e for p, e in clf._sites_at_pos.items() if p in kept}, cohort


def major_clade(tree: Tree, node: str) -> str | None:
    return next((n for n in tree.path_to_root(node) if is_major_clade(n)), None)


def judge(tree: Tree, truth: str, call: str) -> dict[str, bool]:
    """C5's metrics (scripts/downsample_agreement.py's judge)."""
    if truth in ("NA", None) or truth not in tree:
        return {}
    relation = score(tree, truth, call).relation
    clade = major_clade(tree, call) if relation != NO_CALL else None
    return {
        "exact": relation == EXACT,
        "same_major_clade": clade is not None and clade == major_clade(tree, truth),
        "off_lineage": relation == INCOMPATIBLE,
        "no_call": relation == NO_CALL,
    }


def _call(engine: str, rule: str, calls: dict) -> str:
    os.environ["YALLHAP_G11_RULE"] = rule
    return G["classifiers"][engine].classify_variants(calls, "m").haplogroup or "NA"


def _configs() -> list[tuple[str, str]]:
    return [(e, r) for e in MODES for r in G["rules"]] + [("Bayesian", "current")]


def downsample_job(args: tuple[float, int]) -> list[tuple]:
    error, i = args
    tree, target = G["tree"], G["targets"][i]
    rng = random.Random(f"g11:{G['seed']}:{error}:{i}")
    full = simulate(G["sites"], set(tree.path_to_root(target)), 1.0, error, 0.0, rng)
    called = sorted(full)
    rows = []
    for engine, rule in _configs():
        own = _call(engine, rule, full)
        rows.append((error, i, engine, rule, "full", 0, target, own, own))
        for count in SITE_COUNTS:
            for rep in range(1, REPLICATES + 1):
                pick = np.random.default_rng([G["seed"], zlib.crc32(target.encode()), count, rep])
                chosen = pick.choice(called, count, replace=False)
                subset = {int(p): full[int(p)] for p in chosen}
                rows.append(
                    (
                        error,
                        i,
                        engine,
                        rule,
                        str(count),
                        rep,
                        target,
                        own,
                        _call(engine, rule, subset),
                    )
                )
    return rows


def summarize_downsample(rows: list[tuple]) -> dict:
    tree = G["tree"]
    tally: dict[str, Counter] = defaultdict(Counter)
    for error, _i, engine, rule, arm, _rep, target, own, call in rows:
        for truth_name, truth in (("simulated", target), ("own_full_call", own)):
            key = f"e{error}|{truth_name}|{engine}|{rule}|{arm}"
            verdict = judge(tree, truth, call)
            if not verdict:
                tally[key]["truth_na"] += 1
                continue
            tally[key]["n"] += 1
            for metric, hit in verdict.items():
                tally[key][metric] += int(hit)
    return {k: dict(v) for k, v in sorted(tally.items())}


def g2_job(args: tuple[str, int]) -> list[tuple]:
    cell_id, i = args
    cell = G["cells"][cell_id]
    name, values = cell["scenario"].split("=", 1)
    f, flip, damage = (float(v) for v in values.split(","))
    tree, target = G["tree"], G["targets"][i]
    rng = random.Random(f"{G['seed']}:{name}:{i}")
    calls = simulate(G["sites"], set(tree.path_to_root(target)), f, flip, damage, rng, cell["gq"])
    out = []
    for engine in MODES:
        clf = G["classifiers"][engine]
        clf.min_path_derived = cell["floor"] or 3
        for rule in G["rules"]:
            out.append(
                (cell_id, engine, rule, score(tree, target, _call(engine, rule, calls)).relation)
            )
        clf.min_path_derived = 3
    return out


def _g2_cells(path: Path) -> dict[str, dict]:
    cells = {}
    for c in json.loads(path.read_text())["cells"]:
        args = c["args"]
        scenario = args[args.index("--scenario") + 1]
        cells[c["id"]] = {
            "scenario": scenario,
            "gq": c["gq"],
            "floor": c["min_path_derived"],
            "recorded": {k: v for k, v in c["counts"].items() if k in MODES},
        }
    return cells


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("part", choices=("downsample", "g2"))
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--men", type=int, default=None)
    parser.add_argument("--rules", default=",".join(RULES), help="comma-separated rules")
    parser.add_argument("--universe", type=int, default=0, help="cohort site count, 0: all")
    parser.add_argument("--g2-json", type=Path, default=Path("results/simulation/g2_sweep.json"))
    args = parser.parse_args()
    G["rules"] = tuple(args.rules.split(","))
    if not hasattr(heuristic, "_g11_rule") and G["rules"] != ("current",):
        sys.exit(
            "this code has no $YALLHAP_G11_RULE switch: run from a git archive of 0e6861b,"
            " or measure this code's own rule with --rules current"
        )
    ctx = multiprocessing.get_context("fork")
    if args.part == "downsample":
        setup(args.data, args.men or 400, 7, args.universe)
        jobs = [(e, i) for e in ERRORS for i in range(len(G["targets"]))]
        with ctx.Pool(args.workers) as pool:
            rows = [r for part in pool.imap_unordered(downsample_job, jobs) for r in part]
        result = {
            "men": len(G["targets"]),
            "errors": ERRORS,
            "sites": len(G["sites"]),
            "cohort": G.get("cohort"),
            "cells": summarize_downsample(rows),
        }
    else:
        G["cells"] = _g2_cells(args.g2_json)
        setup(args.data, args.men or 200, 7)
        jobs = [(c, i) for c in G["cells"] for i in range(len(G["targets"]))]
        counts: dict[str, Counter] = defaultdict(Counter)
        with ctx.Pool(args.workers) as pool:
            for part in pool.imap_unordered(g2_job, jobs):
                for cell_id, engine, rule, relation in part:
                    counts[f"{cell_id}|{engine}|{rule}"][relation] += 1
        result = {
            "men": len(G["targets"]),
            "recorded": {c: v["recorded"] for c, v in G["cells"].items()},
            "counts": {k: dict(v) for k, v in sorted(counts.items())},
        }
    args.out.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
