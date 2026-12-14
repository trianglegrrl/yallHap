#!/usr/bin/env python3
"""
Agreement of a down-sampled call with the same man's full-coverage call (task C5).

Each man's truth here is yallHap's own call on all his chrY sites, made by the
same engine at the release defaults. His sites are then down-sampled to a few
(10 to 1,000, at random, in replicates) or to those of the 1240K capture, and
the call on them is scored against that truth. This measures how far a call
holds up as sites are lost: agreement with the man's own full-coverage call,
not accuracy against an independent truth. A call that is wrong at full
coverage is the truth here.

Subcommands, in the order the job runs them:
    tree-sites    the GRCh38 tree positions, as a bcftools regions file
    lift-1240k    the 1240K sites lifted from GRCh37 to GRCh38, and how many
                  land on tree sites
    select-men    the samples with a call at enough chrY sites to be men
    run           down-sample, classify and score; writes summary.json and
                  calls.tsv
    table         the Markdown table generated from summary.json

Example (the full job is scripts/downsample_agreement.sh):
    python scripts/downsample_agreement.py run --vcf work/men.vcf.gz \\
        --tree data/yfull_tree.json --snps data/ybrowse_snps_grch38.csv \\
        --sites-1240k work/1240k_grch38.txt --seed 20261213 --workers 40 \\
        --out results/downsample_agreement
"""

from __future__ import annotations

import csv
import gc
import json
import multiprocessing
import os
import platform
import subprocess
import sys
import time
import zlib
from collections.abc import Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import click
import numpy as np

from yallhap import __version__
from yallhap.checksum import file_sha256
from yallhap.classifier import HaplogroupClassifier, is_major_clade
from yallhap.evaluation import EXACT, INCOMPATIBLE, NO_CALL, ON_LINEAGE, score
from yallhap.heuristic import WALK_MIN_SUBTREE_DERIVED
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant, VCFReader

# Engines, at the release defaults (yallhap.config.DEFAULTS)
ENGINES: dict[str, dict[str, object]] = {"heuristic": {}, "bayesian": {"bayesian": True}}
SITE_COUNTS = (10, 30, 100, 300, 1000)
REPLICATES = 3
ARM_1240K = "1240K"
BOOTSTRAP = 2000
METRICS = (
    "exact",
    "same_major_clade",
    "on_lineage",
    "above_major_clade",
    "off_lineage",
    "off_lineage_in_major_clade",
    "no_call",
)
# The table's columns. Same major clade and Off-lineage share the off-lineage calls inside
# the major clade, so a row sums to 100% once those are counted once.
COLUMNS = {
    "exact": "Exact",
    "same_major_clade": "Same major clade",
    "above_major_clade": "On lineage, above the major clade",
    "off_lineage": "Off-lineage",
    "no_call": "No call",
}
# A version the package said before its release was renamed (Decision 15)
UNRELEASED = {"2.1.0": "2.2.0"}
TABLE_START = "<!-- downsample-agreement:start -->"
TABLE_END = "<!-- downsample-agreement:end -->"
# A share of draws on lineage but above the major clade that the backbone note counts as
# the engine often stopping there
STOPS_OFTEN = 0.10

_WORKER: dict[str, object] = {}


def _classifiers(tree: Tree, db: SNPDatabase) -> dict[str, HaplogroupClassifier]:
    return {
        name: HaplogroupClassifier(tree, db, reference="grch38", **opts)  # type: ignore[arg-type]
        for name, opts in ENGINES.items()
    }


def tree_positions(tree: Tree, db: SNPDatabase) -> list[int]:
    """The GRCh38 positions of the tree's SNPs, as the classifier reads them."""
    clf = HaplogroupClassifier(tree, db, reference="grch38")
    return sorted(clf._sites_at_pos)


def lift_1240k(snp_file: Path, chain: Path, tree_sites: set[int]) -> tuple[list[int], dict]:
    """The 1240K chrY sites (an EIGENSTRAT .snp, GRCh37) lifted to GRCh38, and counts."""
    from pyliftover import LiftOver

    lo = LiftOver(str(chain))
    counts = {"chrY_sites": 0, "lifted": 0, "unmapped": 0, "multiple": 0, "other_contig": 0}
    lifted: set[int] = set()
    with open(snp_file) as fh:
        for line in fh:
            fields = line.split()
            if len(fields) < 4 or fields[1] not in ("24", "Y", "chrY"):
                continue
            counts["chrY_sites"] += 1
            hits = lo.convert_coordinate("chrY", int(fields[3]) - 1)
            if not hits:
                counts["unmapped"] += 1
            elif len(hits) > 1:
                counts["multiple"] += 1
            elif hits[0][0] != "chrY":
                counts["other_contig"] += 1
            else:
                counts["lifted"] += 1
                lifted.add(hits[0][1] + 1)
    counts["distinct_lifted_positions"] = len(lifted)
    counts["on_tree_sites"] = len(lifted & tree_sites)
    return sorted(lifted), counts


def called_fractions(vcf: Path) -> tuple[dict[str, float], int]:
    """Each sample's share of the VCF's records with a non-missing genotype."""
    with VCFReader(vcf) as reader:
        samples = list(reader.samples)
    called = dict.fromkeys(samples, 0)
    records = 0
    import pysam

    with pysam.VariantFile(str(vcf)) as vf:
        for record in vf:
            records += 1
            for name in samples:
                gt = record.samples[name].get("GT")
                if gt and gt[0] is not None:
                    called[name] += 1
    return {s: called[s] / records if records else 0.0 for s in samples}, records


def major_clade(tree: Tree, node: str) -> str | None:
    """The nearest major clade on the node's path to the root, or None above them all."""
    return next((n for n in tree.path_to_root(node) if is_major_clade(n)), None)


def judge(tree: Tree, truth: str, call: str) -> dict[str, bool]:
    """Each metric for one down-sampled call against its full-coverage truth."""
    relation = score(tree, truth, call).relation
    clade = major_clade(tree, call) if relation != NO_CALL else None
    same = clade is not None and clade == major_clade(tree, truth)
    return {
        "exact": relation == EXACT,
        "same_major_clade": same,
        "on_lineage": relation in ON_LINEAGE,
        "above_major_clade": relation in ON_LINEAGE and not same,
        "off_lineage": relation == INCOMPATIBLE,
        "off_lineage_in_major_clade": relation == INCOMPATIBLE and same,
        "no_call": relation == NO_CALL,
    }


def _rng(seed: int, sample: str, count: int, replicate: int) -> np.random.Generator:
    """One stream per man, site count and replicate, so a run can be redone in any order."""
    return np.random.default_rng([seed, zlib.crc32(sample.encode()), count, replicate])


def arms(
    variants: dict[int, Variant],
    sample: str,
    seed: int,
    sites_1240k: set[int],
    counts: Sequence[int] = SITE_COUNTS,
    replicates: int = REPLICATES,
) -> Iterable[tuple[str, int, dict[int, Variant] | None]]:
    """(arm, replicate, the down-sampled variants); None when the man has too few sites."""
    called = sorted(p for p, v in variants.items() if v.genotype is not None)
    for count in counts:
        for replicate in range(1, replicates + 1):
            if len(called) <= count:
                yield str(count), replicate, None
                continue
            chosen = _rng(seed, sample, count, replicate).choice(called, count, replace=False)
            yield str(count), replicate, {int(p): variants[int(p)] for p in chosen}
    # The 1240K sites are one fixed set, so it has one replicate
    yield ARM_1240K, 1, {p: variants[p] for p in called if p in sites_1240k}


def classify_men(
    classifiers: dict[str, HaplogroupClassifier],
    vcf: Path,
    samples: list[str],
    seed: int,
    sites_1240k: set[int],
    counts: Sequence[int] = SITE_COUNTS,
    replicates: int = REPLICATES,
) -> list[dict[str, object]]:
    """One row per man, engine, arm and replicate: the truth, the call and the site count."""
    # Both engines use the same filters, so one read serves both
    reader = classifiers["heuristic"]
    by_sample = reader.read_batch(vcf, samples)
    rows: list[dict[str, object]] = []
    for sample in samples:
        variants = by_sample[sample]
        for engine, clf in classifiers.items():
            truth = clf.classify_variants(variants, sample).haplogroup
            n_full = sum(v.genotype is not None for v in variants.values())
            rows.append(_row(sample, engine, "full", 1, n_full, truth, truth))
            for arm, replicate, subset in arms(
                variants, sample, seed, sites_1240k, counts, replicates
            ):
                if subset is None:
                    rows.append(_row(sample, engine, arm, replicate, None, truth, None))
                    continue
                call = clf.classify_variants(subset, sample).haplogroup
                rows.append(_row(sample, engine, arm, replicate, len(subset), truth, call))
    return rows


def _row(
    sample: str,
    engine: str,
    arm: str,
    replicate: int,
    sites: int | None,
    truth: str,
    call: str | None,
) -> dict[str, object]:
    return {
        "sample": sample,
        "engine": engine,
        "arm": arm,
        "replicate": replicate,
        "sites": sites,
        "truth": truth,
        "call": call,
    }


def _init_worker(tree: str, snps: str) -> None:
    _WORKER["classifiers"] = _classifiers(Tree.from_json(tree), SNPDatabase.load(snps))


def _work(args: tuple[str, list[str], int, list[int]]) -> list[dict[str, object]]:
    vcf, samples, seed, sites = args
    classifiers = _WORKER["classifiers"]
    return classify_men(classifiers, Path(vcf), samples, seed, set(sites))  # type: ignore[arg-type]


def summarize_rows(tree: Tree, rows: list[dict[str, object]], seed: int) -> dict:
    """Per engine and arm: men, trials, and each metric with a 95% interval."""
    out: dict[str, dict[str, dict]] = {}
    for engine in ENGINES:
        out[engine] = {}
        for arm in [*map(str, SITE_COUNTS), ARM_1240K]:
            out[engine][arm] = _summarize_arm(tree, rows, engine, arm, seed)
    return out


def _summarize_arm(tree: Tree, rows: list[dict], engine: str, arm: str, seed: int) -> dict:
    mine = [r for r in rows if r["engine"] == engine and r["arm"] == arm]
    scored = [r for r in mine if r["truth"] != "NA" and r["call"] is not None]
    by_man: dict[str, list[dict[str, bool]]] = {}
    for r in scored:
        by_man.setdefault(str(r["sample"]), []).append(judge(tree, r["truth"], r["call"]))
    men = sorted(by_man)
    result: dict[str, object] = {
        "men": len(men),
        "trials": len(scored),
        "truth_no_call": len({r["sample"] for r in mine if r["truth"] == "NA"}),
        "too_few_sites": len({r["sample"] for r in mine if r["call"] is None}),
        "median_sites": float(np.median([r["sites"] for r in scored])) if scored else None,
    }
    for metric in METRICS:
        per_man = np.array([np.mean([j[metric] for j in by_man[m]]) for m in men])
        result[metric] = _with_interval(per_man, seed)
    return result


def _with_interval(per_man: np.ndarray, seed: int) -> dict[str, float | None]:
    """The mean over men, and a 95% percentile bootstrap interval resampling men."""
    if per_man.size == 0:
        return {"value": None, "low": None, "high": None}
    rng = np.random.default_rng(seed)
    means = rng.choice(per_man, (BOOTSTRAP, per_man.size), replace=True).mean(axis=1)
    low, high = np.percentile(means, [2.5, 97.5])
    return {"value": float(per_man.mean()), "low": float(low), "high": float(high)}


def table(summary: dict) -> str:
    """The Markdown of summary.json, as the docs show it: the data, then the results table."""
    note = backbone_note(summary)
    return _data_lines(summary) + "\n" + _results_table(summary) + (f"\n{note}\n" if note else "")


def _sites(arm: str) -> str:
    return f"{int(arm):,}"


def _span(arms: list[str], of: list[str]) -> str:
    """`arms` (in `of`'s order) as a range when they are contiguous in `of`, else a list."""
    if len(arms) == 1:
        return f"{_sites(arms[0])} sites"
    first = of.index(arms[0])
    if of[first : first + len(arms)] == arms:
        return f"{_sites(arms[0])} to {_sites(arms[-1])} sites"
    return ", ".join(_sites(a) for a in arms[:-1]) + f" and {_sites(arms[-1])} sites"


# A call named by capital letters alone (CT, BT, F, K, NO) is a major clade or a backbone
# node, not a node inside a clade (R1b, I1) or one named by its SNP (R-M269)
def stops_above_major_clade(tree: Tree, rows: list[dict[str, object]]) -> dict:
    """Per engine and arm, how often each call was on the man's lineage above his major
    clade (judge()'s above_major_clade), counted over the scored draws."""
    out: dict[str, dict[str, dict[str, int]]] = {}
    scored_arms = {*map(str, SITE_COUNTS), ARM_1240K}
    for r in rows:
        truth, call = str(r["truth"]), r["call"]
        if truth == "NA" or call is None or str(r["arm"]) not in scored_arms:
            continue
        by_call = out.setdefault(str(r["engine"]), {}).setdefault(str(r["arm"]), {})
        if judge(tree, truth, str(call))["above_major_clade"]:
            by_call[str(call)] = by_call.get(str(call), 0) + 1
    return {e: {a: dict(sorted(c.items())) for a, c in arms.items()} for e, arms in out.items()}


def _commonest_stops(summary: dict, arms: list[str], top: int = 3) -> str:
    """The heuristic's commonest calls above the major clade at `arms`, from the run."""
    by_arm = summary.get("stops_above_major_clade", {}).get("heuristic", {})
    counts: dict[str, int] = {}
    for arm in arms:
        for call, n in by_arm.get(arm, {}).items():
            counts[call] = counts.get(call, 0) + n
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:top]
    if not ranked:
        return ""
    named = [f"{c} ({n:,} draws)" if i == 0 else f"{c} ({n:,})" for i, (c, n) in enumerate(ranked)]
    listed = named[0] if len(named) == 1 else ", ".join(named[:-1]) + f" and {named[-1]}"
    return f", most often at {listed}"


def backbone_note(summary: dict) -> str:
    """Where each engine stops above the major clade, and the heuristic's commonest
    stops there, from the results."""

    def above(engine: str) -> dict[str, float]:
        by_arm = summary["results"][engine]
        return {
            arm: by_arm[arm]["above_major_clade"]["value"] or 0.0
            for arm in by_arm
            if arm != ARM_1240K
        }

    heuristic, bayesian = above("heuristic"), above("bayesian")
    h_arms, b_arms = sorted(heuristic, key=int), sorted(bayesian, key=int)
    often = [arm for arm in h_arms if heuristic[arm] >= STOPS_OFTEN]
    stops = [arm for arm in b_arms if bayesian[arm] >= STOPS_OFTEN]
    note = ""
    if often:
        note = (
            f"At {_span(often, h_arms)} the heuristic often stops on the backbone"
            f"{_commonest_stops(summary, often)}. "
            "From the branch its tiers choose, it walks down (G11) into a child only when "
            f"exactly one child's subtree holds {WALK_MIN_SUBTREE_DERIVED} or more derived "
            "calls (`WALK_MIN_SUBTREE_DERIVED` in `src/yallhap/heuristic.py`), and stops "
            "where none does or more than one does."
        )
    if not stops:
        return note
    peak = max(stops, key=lambda arm: bayesian[arm])
    last = b_arms[-1]
    where = (
        f"stops above the major clade at {_span(stops, b_arms)} (up to "
        f"{100 * bayesian[peak]:.1f}% at {_sites(peak)}), for lack of evidence, but by "
        f"{_sites(last)} sites only {100 * bayesian[last]:.1f}% of its calls do."
    )
    return f"{note} The Bayesian engine also {where}" if note else f"The Bayesian engine {where}"


def _data_lines(summary: dict) -> str:
    lines = [
        f"- {_version_line(summary)}, seed {summary['seed']}; intervals: {summary['interval']}.",
        f"- {summary['men']:,} men, {summary['replicates']} replicates per site count; the "
        "1240K sites are one fixed set, so they have one.",
    ]
    men = summary["provenance"].get("men")
    if men:
        lines.append(
            f"- Men: the {men['men']:,} of {men['samples']:,} samples with a call at "
            f"{men['threshold']:.0%} or more of the {men['records']:,} chrY records at tree "
            f"sites ({men['not_men']:,} below)."
        )
    lift = summary["provenance"].get("lift_1240k")
    if lift:
        lines.append(
            f"- 1240K: {lift['lifted']:,} of {lift['chrY_sites']:,} chrY sites lift to GRCh38 "
            f"({lift['unmapped']:,} unmapped, {lift['multiple']:,} to several places); "
            f"{lift['on_tree_sites']:,} are tree sites."
        )
    lines += _reference_lines(summary)
    download = summary["provenance"].get("download")
    if download:
        lines.append(
            f"- gnomAD chrY VCF sha256 `{download['vcf_sha256']}`; hg19 to hg38 chain "
            f"`{download['chain_url']}`, sha256 `{download['chain_sha256']}`."
        )
    return "\n".join(lines) + "\n"


def _reference_lines(summary: dict) -> list[str]:
    """The tree and SNP database the results were scored with, and who recorded them."""
    lines = []
    bundle = summary["provenance"].get("BUNDLE")
    named = _bundle_read(summary)
    if named:
        lines.append(f"- Reference bundle {named}.")
    elif bundle:
        lines.append(
            f"- Reference bundle: none; the files read are not all bundle {bundle['bundle']}'s."
        )
    tree = summary.get("tree")
    if tree:
        line = f"- Tree: YFull {tree['release']}, sha256 `{tree['sha256']}`"
        if tree.get("recorded_by") == "rescore":
            line += f"; inferred when re-scored, not recorded by the run: {tree['reason']}"
        lines.append(line + ".")
    snps = summary.get("snp_database")
    if snps and snps.get("downloaded"):
        lines.append(
            f"- SNP database: `{snps['file']}`, sha256 `{snps['sha256']}`, "
            f"fetched {str(snps['downloaded'])[:10]}."
        )
        lines.append(
            "- YBrowse serves only its current SNP file, so this one can't be fetched again; "
            f"`yallhap download{' --bundle ' + named if named else ''}` fetches whatever "
            "YBrowse serves that day."
        )
    elif snps:
        lines.append(f"- SNP database: `{snps['file']}`, sha256 `{snps['sha256']}`.")
    else:
        lines.append("- SNP database: not recorded by the run.")
    return lines


def _bundle_read(summary: dict) -> str | None:
    """The bundle's name when the tree and SNP file the run read are both its files."""
    bundle = summary["provenance"].get("BUNDLE") or {}
    listed = bundle.get("files", {})
    snps = summary.get("snp_database")
    read: list[tuple[dict | None, str | None]] = [
        (summary.get("tree"), "yfull_tree.json"),
        (snps, snps["file"] if snps else None),
    ]
    matches = all(
        record and name and listed.get(name, {}).get("sha256") == record["sha256"]
        for record, name in read
    )
    return bundle.get("bundle") if bundle and matches else None


def _version_line(summary: dict) -> str:
    version, commit = summary["yallhap_version"], str(summary["commit"])[:12]
    line = UNRELEASED.get(version)
    if line:
        return (
            f"yallHap at `{commit}`, on the {line} development line (the package still read "
            f"{version}, which was never released: Decision 15)"
        )
    return f"yallHap {version} at `{commit}`"


def _results_table(summary: dict) -> str:
    head = (
        "| Engine | Sites | Men | " + " | ".join(COLUMNS.values()) + " |\n"
        "|---|---|---|" + "---|" * len(COLUMNS) + "\n"
    )
    lines = []
    overlap = 0.0
    for engine, by_arm in summary["results"].items():
        for arm, r in by_arm.items():
            cells = [_pct(r[m]) for m in COLUMNS]
            sites = arm if arm != ARM_1240K else f"1240K (median {r['median_sites']:.0f})"
            lines.append(f"| {engine} | {sites} | {r['men']:,} | " + " | ".join(cells) + " |")
            overlap = max(overlap, r["off_lineage_in_major_clade"]["value"] or 0.0)
    note = (
        "\nOff-lineage calls inside the major clade count under both Same major clade and "
        f"Off-lineage: at most {100 * overlap:.1f}% of a row's draws. Counted once, each "
        "row sums to 100%.\n"
    )
    return head + "\n".join(lines) + "\n" + note


def _pct(m: dict) -> str:
    if m["value"] is None:
        return "-"
    return f"{100 * m['value']:.1f}% ({100 * m['low']:.1f}-{100 * m['high']:.1f})"


def _git() -> dict[str, object]:
    def run(*cmd: str) -> str:
        return subprocess.run(cmd, capture_output=True, text=True, check=False).stdout.strip()

    # A run from a git archive has no .git: the job passes the commit in YALLHAP_COMMIT
    archived = os.environ.get("YALLHAP_COMMIT")
    if archived:
        return {"commit": archived, "dirty": False, "from_archive": True}
    return {
        "commit": run("git", "rev-parse", "HEAD") or None,
        "dirty": bool(run("git", "status", "--porcelain", "--untracked-files=no")),
    }


@click.group()
def cli() -> None:
    """Agreement of down-sampled calls with each man's own full-coverage call (C5)."""


@cli.command("tree-sites")
@click.option("--tree", type=click.Path(exists=True), required=True)
@click.option("--snps", type=click.Path(exists=True), required=True)
@click.option("--out", type=click.Path(), required=True, help="CHROM<TAB>POS per site")
@click.option("--contig", default="chrY", show_default=True)
def tree_sites_cmd(tree: str, snps: str, out: str, contig: str) -> None:
    positions = tree_positions(Tree.from_json(tree), SNPDatabase.load(snps))
    Path(out).write_text("".join(f"{contig}\t{p}\n" for p in positions))
    click.echo(f"{len(positions):,} tree sites", err=True)


@cli.command("lift-1240k")
@click.option("--snp", "snp_file", type=click.Path(exists=True), required=True)
@click.option("--chain", type=click.Path(exists=True), required=True, help="hg19 to hg38")
@click.option("--sites", type=click.Path(exists=True), required=True, help="from tree-sites")
@click.option("--out", type=click.Path(), required=True)
@click.option("--summary", type=click.Path(), required=True)
def lift_1240k_cmd(snp_file: str, chain: str, sites: str, out: str, summary: str) -> None:
    tree_sites = {int(line.split("\t")[1]) for line in Path(sites).read_text().splitlines()}
    lifted, counts = lift_1240k(Path(snp_file), Path(chain), tree_sites)
    Path(out).write_text("".join(f"{p}\n" for p in lifted))
    Path(summary).write_text(json.dumps(counts, indent=2) + "\n")
    click.echo(json.dumps(counts), err=True)


@cli.command("select-men")
@click.option("--vcf", type=click.Path(exists=True), required=True)
@click.option("--threshold", type=float, default=0.5, show_default=True)
@click.option("--out", type=click.Path(), required=True, help="one sample per line")
@click.option("--summary", type=click.Path(), required=True)
def select_men_cmd(vcf: str, threshold: float, out: str, summary: str) -> None:
    fractions, records = called_fractions(Path(vcf))
    men = [s for s, f in fractions.items() if f >= threshold]
    edges = [i / 10 for i in range(11)]
    histogram, _ = np.histogram(list(fractions.values()), bins=edges)
    Path(out).write_text("".join(f"{s}\n" for s in men))
    record = {
        "records": records,
        "samples": len(fractions),
        "threshold": threshold,
        "men": len(men),
        "not_men": len(fractions) - len(men),
        "called_fraction_histogram": {
            f"{lo:.1f}-{hi:.1f}": int(n)
            for lo, hi, n in zip(edges[:-1], edges[1:], histogram, strict=True)
        },
    }
    Path(summary).write_text(json.dumps(record, indent=2) + "\n")
    click.echo(json.dumps(record), err=True)


@cli.command("run")
@click.option("--vcf", type=click.Path(exists=True), required=True, help="men at tree sites")
@click.option("--tree", type=click.Path(exists=True), required=True)
@click.option("--snps", type=click.Path(exists=True), required=True)
@click.option("--sites-1240k", type=click.Path(exists=True), required=True)
@click.option("--seed", type=int, required=True)
@click.option("--workers", type=int, default=1, show_default=True)
@click.option("--chunk", type=int, default=10, show_default=True)
@click.option("--provenance", type=click.Path(exists=True), multiple=True,
              help="JSON files (downloads, 1240K lift, men) recorded in summary.json")  # fmt: skip
@click.option("--out", type=click.Path(), required=True)
def run_cmd(
    vcf: str,
    tree: str,
    snps: str,
    sites_1240k: str,
    seed: int,
    workers: int,
    chunk: int,
    provenance: tuple[str, ...],
    out: str,
) -> None:
    started = time.time()
    with VCFReader(vcf) as reader:
        samples = list(reader.samples)
    sites = sorted(int(line) for line in Path(sites_1240k).read_text().split())
    chunks = [samples[i : i + chunk] for i in range(0, len(samples), chunk)]
    jobs = [(vcf, c, seed, sites) for c in chunks]
    rows: list[dict[str, object]] = []
    # Load once here: forked workers share the reference data rather than each load it
    _init_worker(tree, snps)
    if workers == 1:
        for job in jobs:
            rows += _work(job)
    else:
        gc.freeze()  # keep the shared pages from being copied by the collector
        context = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(workers, context) as pool:
            for done, part in enumerate(pool.map(_work, jobs), 1):
                rows += part
                click.echo(f"{done}/{len(jobs)} chunks", err=True)
    tree_obj = Tree.from_json(tree)
    summary = {
        "measure": (
            "agreement of a down-sampled call with the same man's full-coverage call, "
            "by the same engine; not accuracy against an independent truth"
        ),
        "yallhap_version": __version__,
        **_git(),
        "python": platform.python_version(),
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "runtime_seconds": round(time.time() - started),
        "args": sys.argv[1:],
        "seed": seed,
        "site_counts": list(SITE_COUNTS),
        "replicates": REPLICATES,
        "engines": ENGINES,
        "interval": f"95% percentile bootstrap over men, {BOOTSTRAP} resamples, seed {seed}",
        "provenance": {Path(p).stem: json.loads(Path(p).read_text()) for p in provenance},
        "men": len(samples),
        "tree": {**_tree_record(tree_obj), "recorded_by": "run"},
        "snp_database": snp_record(Path(snps)),
        "results": summarize_rows(tree_obj, rows, seed),
        "stops_above_major_clade": stops_above_major_clade(tree_obj, rows),
    }
    write_results(Path(out), summary, rows)


def snp_record(snps: Path) -> dict[str, object]:
    """
    The SNP file's name and sha256, and when 'yallhap download' fetched it.

    The date comes from MANIFEST.json beside the file, and only when its sha256 is the
    file's. YBrowse serves only its current file, so the sha256 and date identify it.
    The date is the file's upstream record: for a YBrowse file, which no bundle
    mirrors, when this machine's 'yallhap download' fetched it.
    """
    sha256 = file_sha256(snps)
    manifest = snps.parent / "MANIFEST.json"
    recorded = json.loads(manifest.read_text()).get(snps.name, {}) if manifest.is_file() else {}
    return {
        "file": snps.name,
        "sha256": sha256,
        "downloaded": recorded.get("downloaded") if recorded.get("sha256") == sha256 else None,
        "recorded_by": "run",
    }


def _tree_record(tree: Tree) -> dict[str, object]:
    return {"release": tree.release, "sha256": tree.sha256}


def read_calls(path: Path) -> list[dict[str, object]]:
    """calls.tsv's rows, typed as run wrote them."""
    with open(path, newline="") as fh:
        return [
            {
                **row,
                "replicate": int(row["replicate"]),
                "sites": int(row["sites"]) if row["sites"] else None,
                "call": row["call"] or None,
            }
            for row in csv.DictReader(fh, delimiter="\t")
        ]


@cli.command("rescore")
@click.option("--calls", type=click.Path(exists=True), required=True)
@click.option("--tree", type=click.Path(exists=True), required=True,
              help="the run's tree; if the run did not record one, the tree to infer")  # fmt: skip
@click.option("--summary", type=click.Path(exists=True), required=True, help="rewritten")
def rescore_cmd(calls: str, tree: str, summary: str) -> None:
    """Score calls.tsv again, with the run's seed, and rewrite summary.json's results.

    For new measures of the same calls: nothing is classified again. Every value the
    summary already holds must come out the same. A tree the run recorded is kept, and
    --tree must be it; with none, --tree is recorded as inferred, with the reason.
    """
    tree_obj = Tree.from_json(tree)
    record = json.loads(Path(summary).read_text())
    recorded = record.get("tree")
    if recorded and recorded["sha256"] != tree_obj.sha256:
        raise click.ClickException(f"{tree} is not the run's tree ({recorded['release']})")
    rows = read_calls(Path(calls))
    unknown = {
        c
        for r in rows
        for c in (r["truth"], r["call"])
        if c and c != "NA" and str(c) not in tree_obj
    }
    if unknown:
        raise click.ClickException(f"{len(unknown)} calls are not nodes of {tree}")
    results = summarize_rows(tree_obj, rows, int(record["seed"]))
    changed, kept = _compare(record["results"], results)
    if changed:
        raise click.ClickException(
            f"{changed} earlier value{'s change' if changed > 1 else ' changes'} under {tree}"
        )
    if not recorded:  # one inferred before keeps its reason: it counts the values then
        record["tree"] = {
            **_tree_record(tree_obj),
            "recorded_by": "rescore",
            "reason": (
                f"every call is a node of it, and all {kept} earlier values "
                f"({kept // 3} measures with their intervals) reproduce"
            ),
        }
    record["results"] = results
    record["stops_above_major_clade"] = stops_above_major_clade(tree_obj, rows)
    Path(summary).write_text(json.dumps(record, indent=2) + "\n")


def _compare(before: dict, after: dict) -> tuple[int, int]:
    """How many of `before`'s values differ in `after`, counts included, and how many
    measure values (value, low, high) it holds."""
    changed = total = 0
    for engine, by_arm in before.items():
        for arm, measures in by_arm.items():
            for name, m in measures.items():
                new = after[engine][arm][name]
                if not isinstance(m, dict):  # the arm's counts: men, trials, median_sites...
                    changed += m != new
                    continue
                for bound in ("value", "low", "high"):
                    total += 1
                    changed += m[bound] != new[bound]
    return changed, total


def write_results(out: Path, summary: dict, rows: list[dict[str, object]]) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    with open(out / "calls.tsv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows({k: ("" if v is None else v) for k, v in r.items()} for r in rows)


@cli.command("table")
@click.option("--summary", type=click.Path(exists=True), required=True)
@click.option("--doc", type=click.Path(exists=True), help="rewrite the table between markers")
@click.option("--check", is_flag=True, help="fail if --doc's table differs")
def table_cmd(summary: str, doc: str | None, check: bool) -> None:
    generated = table(json.loads(Path(summary).read_text()))
    if not doc:
        click.echo(generated, nl=False)
        return
    text = Path(doc).read_text()
    start, end = text.index(TABLE_START) + len(TABLE_START), text.index(TABLE_END)
    new = text[:start] + "\n" + generated + text[end:]
    if check:
        if new != text:
            raise click.ClickException(f"{doc}'s table is out of date; run without --check")
        return
    Path(doc).write_text(new)


if __name__ == "__main__":
    cli()
