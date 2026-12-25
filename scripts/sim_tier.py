#!/usr/bin/env python3
"""
Full-tree simulation tier (K6b): accuracy gates per batch, calibration grid per release.

Men are drawn from the real YFull tree and their genotypes simulated with
scripts/simulate_calls.py's model, then called by four configurations
(heuristic, heuristic --ancient, Bayesian, Bayesian --ancient) on each build.
The reference is loaded once per build and workers are forked after it.

Default (per batch): 250 seeded men (100 at full coverage, ~12 s a man against ~3 s for the
others; --men 1000 --full-men 200 takes ~45 min on 12 workers) x 4 scenarios x 4 configurations x 3
builds. Writes a summary JSON (counts per cell, gates, golden diff, timings)
and a calls TSV; compares a fixed subset of the calls with a committed golden
TSV; exits 1 when a gate fails or a golden call changed.

--grid: the calibration grid (6 densities x 3 errors x 3 damage x GQ
{absent, 99} x 4 configurations, 500 men per cell) on one build, with
reliability bins, ECE and the incompatible rate at confidence >= 0.95/0.99.

Example:
    python scripts/sim_tier.py --data ~/yallhap/data --out summary.json
    python scripts/sim_tier.py --data ~/yallhap/data --out grid.json --grid
"""

from __future__ import annotations

import csv
import itertools
import json
import multiprocessing
import os
import random
import resource
import subprocess
import sys
import time
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import click

sys.path.insert(0, str(Path(__file__).resolve().parent))

from simulate_calls import CONFIGS, simulate  # noqa: E402

from yallhap.checksum import file_sha256  # noqa: E402
from yallhap.classifier import HaplogroupClassifier  # noqa: E402
from yallhap.evaluation import (  # noqa: E402
    ANCESTOR,
    DESCENDANT,
    EXACT,
    INCOMPATIBLE,
    NO_CALL,
    score,
)
from yallhap.snps import SNPDatabase  # noqa: E402
from yallhap.tolerance import binomial_tail  # noqa: E402
from yallhap.tree import Tree  # noqa: E402

BUILDS = ("grch38", "grch37", "t2t")
RELATIONS = (EXACT, ANCESTOR, DESCENDANT, INCOMPATIBLE, NO_CALL)
# NAME -> (share of sites called, error rate, deamination rate)
SCENARIOS = {
    "modern_full": (1.0, 0.002, 0.0),
    "udg": (0.10, 0.005, 0.02),
    "non_udg": (0.10, 0.005, 0.15),
    "sparse_2pct": (0.02, 0.002, 0.0),
}
FULL_COVERAGE = "modern_full"
DAMAGE_SCENARIOS = ("udg", "non_udg")
BAYESIAN = "Bayesian"
HEURISTIC = "Heuristic"
ANCIENT_CONFIGS = ("Heuristic, ancient", "Bayesian, ancient")

MIN_BAYESIAN_EXACT = 0.99
MAX_OFF_LINEAGE = 0.02
# At full coverage --ancient may trail plain mode by this share of exact calls (the
# owner's choice: 0.02 in 2.2, 0.08 for the Bayesian engine since its posterior floor of
# 0.7). The floor leaves a man above a last branch whose only SNP is C>T or G>A, which
# damage could have made: 3-8 in 100 without allelic depths, never off lineage
ANCIENT_EXACT_SHORTFALL = {HEURISTIC: 0.02, BAYESIAN: 0.08}
GOLDEN_MEN = 50
CHUNK = 25
CALL_COLUMNS = ("build", "scenario", "man", "target", "config", "called", "relation")

GRID_DENSITIES = (1.0, 0.5, 0.1, 0.02, 0.005, 0.001)
GRID_ERRORS = (0.001, 0.005, 0.02)
GRID_DAMAGES = (0.0, 0.02, 0.15)
GRID_GQ = (None, 99)
GRID_BINS = 10
CONFIDENCE_LEVELS = (0.95, 0.99)
MAX_INCOMPATIBLE_AT_99 = 0.01
#: A cell fails its 1% gate only with at least this many confident calls on another lineage:
#: at 25 men a cell has about 19 confident calls, so a single call would put it over 1%
MIN_INCOMPATIBLE_AT_99_IN_A_CELL = 2
#: Pooled over a configuration's cells, its confident calls fail when a one-sided binomial
#: test rejects "at most 1% on another lineage" at this P
POOLED_P_VALUE = 0.05
#: Every grid build must have these configurations, with and without GQ, or its gate fails
POOLED_CONFIGURATIONS = ("Bayesian", "Bayesian, ancient")
ECE_TOLERANCE = 0.01


def cell_key(build: str, scenario: str, config: str) -> str:
    return f"{build}|{scenario}|{config}"


def tally(rows: list[tuple]) -> dict[str, dict[str, int]]:
    """Counts of each relation per cell, from call rows (CALL_COLUMNS order)."""
    cells: dict[str, Counter] = {}
    for build, scenario, _man, _target, config, _called, relation in rows:
        cells.setdefault(cell_key(build, scenario, config), Counter())[relation] += 1
    return {key: {r: c[r] for r in RELATIONS} for key, c in sorted(cells.items())}


def _rate(counts: dict[str, int], relations: tuple[str, ...]) -> float:
    total = sum(counts.values())
    return sum(counts[r] for r in relations) / total if total else 0.0


def evaluate_gates(cells: dict[str, dict[str, int]]) -> list[dict[str, Any]]:
    """
    The three accuracy gates, per build, from per-cell counts.

    Each result has name, build, measured, threshold, passed (None when its
    cells were not run) so a failure reports the number it failed at.
    """
    results: list[dict[str, Any]] = []
    for build in sorted({k.split("|")[0] for k in cells}):

        def cell(scenario: str, config: str, build: str = build) -> dict[str, int] | None:
            return cells.get(cell_key(build, scenario, config))

        full = cell(FULL_COVERAGE, BAYESIAN)
        if full is not None:
            measured = _rate(full, (EXACT,))
            results.append(
                {
                    "name": "bayesian_exact_at_full_coverage",
                    "build": build,
                    "measured": measured,
                    "threshold": MIN_BAYESIAN_EXACT,
                    "passed": measured >= MIN_BAYESIAN_EXACT,
                }
            )
        for scenario, config in itertools.product(DAMAGE_SCENARIOS, ANCIENT_CONFIGS):
            counts = cell(scenario, config)
            if counts is not None:
                measured = _rate(counts, (INCOMPATIBLE,))
                results.append(
                    {
                        "name": f"off_lineage:{scenario}:{config}",
                        "build": build,
                        "measured": measured,
                        "threshold": MAX_OFF_LINEAGE,
                        "passed": measured <= MAX_OFF_LINEAGE,
                    }
                )
        for plain, ancient in (
            ("Heuristic", "Heuristic, ancient"),
            ("Bayesian", "Bayesian, ancient"),
        ):
            a, p = cell(FULL_COVERAGE, ancient), cell(FULL_COVERAGE, plain)
            if a is not None and p is not None:
                measured = _rate(a, (EXACT,)) - _rate(p, (EXACT,))
                results.append(
                    {
                        "name": f"ancient_not_below:{plain}",
                        "build": build,
                        "measured": measured,
                        "threshold": -ANCIENT_EXACT_SHORTFALL[plain],
                        # 1e-9: 0.98 - 1.0 is a hair below -0.02 in floating point
                        "passed": measured >= -ANCIENT_EXACT_SHORTFALL[plain] - 1e-9,
                    }
                )
    return results


def diff_golden(rows: list[tuple], golden: list[tuple]) -> list[str]:
    """Every golden call that is absent from rows or has a different call."""
    now = {tuple(r[:5]): r[5] for r in rows}
    problems = []
    for r in golden:
        key = tuple(r[:5])
        if key not in now:
            problems.append(f"missing: {key}")
        elif now[key] != r[5]:
            problems.append(f"changed: {key} {r[5]} -> {now[key]}")
    return problems


def golden_subset(rows: list[tuple], men: int = GOLDEN_MEN) -> list[tuple]:
    return [r for r in rows if int(r[2]) < men]


def read_calls(path: Path) -> list[tuple]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if tuple(header) != CALL_COLUMNS:
            raise click.ClickException(f"{path}: unexpected header {header}")
        return [tuple(row) for row in reader]


def write_calls(path: Path, rows: list[tuple]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(CALL_COLUMNS)
        writer.writerows(rows)


def reliability_bins(
    pairs: list[tuple[float, bool]], bins: int = GRID_BINS
) -> list[dict[str, float | int]]:
    """Equal-width confidence bins over [0, 1]: n, mean confidence, share correct."""
    out = []
    for i in range(bins):
        lo, hi = i / bins, (i + 1) / bins
        inside = [(c, ok) for c, ok in pairs if lo <= c < hi or (i == bins - 1 and c == 1.0)]
        n = len(inside)
        out.append(
            {
                "lo": lo,
                "hi": hi,
                "n": n,
                "confidence": sum(c for c, _ in inside) / n if n else 0.0,
                "accuracy": sum(ok for _, ok in inside) / n if n else 0.0,
            }
        )
    return out


def expected_calibration_error(bins: list[dict[str, float | int]]) -> float:
    """Weighted mean gap between confidence and accuracy over the bins."""
    total = sum(int(b["n"]) for b in bins)
    if not total:
        return 0.0
    return sum(int(b["n"]) * abs(b["confidence"] - b["accuracy"]) for b in bins) / total


def incompatible_at(triples: list[tuple[float, str]], level: float) -> dict[str, float | int]:
    """Among calls with confidence >= level: how many, and the share on another lineage."""
    kept = [relation for c, relation in triples if c >= level]
    n = len(kept)
    wrong = sum(1 for r in kept if r == INCOMPATIBLE)
    return {"n": n, "incompatible": wrong, "rate": wrong / n if n else 0.0}


def grid_cell_summary(triples: list[tuple[float, str]]) -> dict[str, Any]:
    """Calibration of one grid cell: ECE against exact and against on-the-true-lineage."""
    called = [(c, r) for c, r in triples if r != NO_CALL]
    exact = reliability_bins([(c, r == EXACT) for c, r in called])
    on_path = reliability_bins([(c, r in (EXACT, ANCESTOR)) for c, r in called])
    return {
        "men": len(triples),
        "no_call": len(triples) - len(called),
        "relations": {r: sum(1 for _, x in triples if x == r) for r in RELATIONS},
        "ece_exact": expected_calibration_error(exact),
        "ece_on_lineage": expected_calibration_error(on_path),
        "bins_exact": exact,
        "incompatible_at": {
            str(level): incompatible_at(called, level) for level in CONFIDENCE_LEVELS
        },
    }


def evaluate_grid_gates(
    cells: dict[str, dict[str, Any]],
    baseline: dict[str, dict[str, Any]] | None,
    builds: list[str] | None = None,
) -> list[dict[str, Any]]:
    """Posterior (Bayesian) cells: confident calls on another lineage within 1%, per cell
    (from MIN_INCOMPATIBLE_AT_99_IN_A_CELL calls) and pooled per configuration, and ECE not
    above the baseline.

    The pooled gates are made for every build in builds (the run's --builds) as well as
    those the cells come from, so a build that produced nothing fails. A run with no
    cells and no builds fails outright.
    """
    if not cells and not builds:
        return [
            {"name": "grid_has_cells", "cell": None, "measured": 0, "threshold": 1, "passed": False}
        ]
    results = []
    pooled: dict[str, list[int]] = {}
    for key, cell in sorted(cells.items()):
        if not key.split("|")[-1].startswith(BAYESIAN):
            continue
        at99 = cell["incompatible_at"]["0.99"]
        results.append(
            {
                "name": "incompatible_at_0.99",
                "cell": key,
                "measured": at99["rate"],
                "incompatible": at99["incompatible"],
                "min_incompatible": MIN_INCOMPATIBLE_AT_99_IN_A_CELL,
                "threshold": MAX_INCOMPATIBLE_AT_99,
                "passed": at99["rate"] <= MAX_INCOMPATIBLE_AT_99
                or at99["incompatible"] < MIN_INCOMPATIBLE_AT_99_IN_A_CELL,
            }
        )
        total = pooled.setdefault(_configuration(key), [0, 0])
        total[0] += at99["incompatible"]
        total[1] += at99["n"]
        if baseline and key in baseline:
            ceiling = baseline[key]["ece_on_lineage"] + ECE_TOLERANCE
            results.append(
                {
                    "name": "ece_not_regressed",
                    "cell": key,
                    "measured": cell["ece_on_lineage"],
                    "threshold": ceiling,
                    "passed": cell["ece_on_lineage"] <= ceiling,
                }
            )
    for build in {key.split("|")[0] for key in cells} | set(builds or ()):
        for gq in GRID_GQ:
            for config in POOLED_CONFIGURATIONS:
                pooled.setdefault(f"{build}|pooled_gq{gq}|{config}", [0, 0])
    for configuration, (wrong, n) in sorted(pooled.items()):
        # a configuration with no confident calls was not tested, so it fails
        p_value = binomial_tail(wrong, n, MAX_INCOMPATIBLE_AT_99) if n else 0.0
        results.append(
            {
                "name": "pooled_incompatible_at_0.99",
                "cell": configuration,
                "measured": wrong / n if n else 0.0,
                "incompatible": wrong,
                "n": n,
                "p_value": p_value,
                "threshold": MAX_INCOMPATIBLE_AT_99,
                "passed": p_value >= POOLED_P_VALUE,
            }
        )
    return results


def _configuration(key: str) -> str:
    """'b|f0.1_e0.005_d0.15_gq99|Bayesian' -> 'b|pooled_gq99|Bayesian'."""
    build, scenario, config = key.split("|")
    return f"{build}|pooled_{scenario.rsplit('_', 1)[-1]}|{config}"


# ---------------------------------------------------------------- workers

_STATE: dict[str, Any] = {}


def _load(data: Path, build: str) -> dict[str, Any]:
    tree = Tree.from_json(data / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(data / f"ybrowse_snps_{build}.csv")
    classifiers = {
        name: HaplogroupClassifier(
            tree, db, reference=build, min_depth=1, min_quality=0, **options  # type: ignore[arg-type]
        )
        for name, options in CONFIGS.items()
    }
    first = next(iter(classifiers.values()))
    candidates = sorted(n for n in first._node_to_snp_info if tree.get(n).depth >= 4)
    return {
        "tree": tree,
        "classifiers": classifiers,
        "sites": first._sites_at_pos,
        "candidates": candidates,
    }


def _batch_chunk(args: tuple) -> list[tuple]:
    build, scenario, start, targets, seed = args
    state = _STATE[build]
    f, flip, damage = SCENARIOS[scenario]
    rows = []
    for offset, target in enumerate(targets):
        i = start + offset
        rng = random.Random(f"k6b:{seed}:{scenario}:{i}")
        calls = simulate(
            state["sites"], set(state["tree"].path_to_root(target)), f, flip, damage, rng
        )
        for config, classifier in state["classifiers"].items():
            called = classifier.classify_variants(calls, f"man{i}").haplogroup
            relation = score(state["tree"], target, called).relation
            rows.append((build, scenario, str(i), target, config, called or "NA", relation))
    return rows


def _grid_chunk(args: tuple) -> list[tuple]:
    build, key, f, flip, damage, gq, start, targets, seed = args
    state = _STATE[build]
    out = []
    for offset, target in enumerate(targets):
        i = start + offset
        rng = random.Random(f"k6b-grid:{seed}:{key}:{i}")
        calls = simulate(
            state["sites"], set(state["tree"].path_to_root(target)), f, flip, damage, rng, gq
        )
        for config, classifier in state["classifiers"].items():
            call = classifier.classify_variants(calls, f"man{i}")
            relation = score(state["tree"], target, call.haplogroup).relation
            out.append((cell_key(build, key, config), call.confidence, relation))
    return out


def _chunks(targets: list[str]) -> list[tuple[int, list[str]]]:
    return [(i, targets[i : i + CHUNK]) for i in range(0, len(targets), CHUNK)]


def _targets(candidates: list[str], men: int, seed: int) -> list[str]:
    return random.Random(seed).sample(candidates, min(men, len(candidates)))


def _map(ctx: Any, workers: int, fn: Any, jobs: list[tuple]) -> Iterator[list[tuple]]:
    """fn over jobs on forked workers, or in this process when workers is 1."""
    if workers == 1:
        yield from map(fn, jobs)
        return
    with ctx.Pool(workers) as pool:
        yield from pool.imap(fn, jobs)


def run_batch(
    data: Path, builds: tuple[str, ...], men: int, full_men: int, workers: int, seed: int
) -> list[tuple]:
    rows: list[tuple] = []
    ctx = multiprocessing.get_context("fork")
    for build in builds:
        _STATE[build] = _load(data, build)
        targets = _targets(_STATE[build]["candidates"], men, seed)
        jobs = [
            (build, scenario, start, chunk, seed)
            for scenario in SCENARIOS
            for start, chunk in _chunks(targets[: full_men if scenario == FULL_COVERAGE else men])
        ]
        for part in _map(ctx, workers, _batch_chunk, jobs):
            rows.extend(part)
        del _STATE[build]
    return sorted(rows, key=lambda r: (r[0], r[1], int(r[2]), r[4]))


def run_grid(
    data: Path, build: str, men: int, workers: int, seed: int
) -> dict[str, dict[str, Any]]:
    _STATE[build] = _load(data, build)
    targets = _targets(_STATE[build]["candidates"], men, seed)
    jobs = []
    for f, flip, damage, gq in itertools.product(
        GRID_DENSITIES, GRID_ERRORS, GRID_DAMAGES, GRID_GQ
    ):
        key = f"f{f:g}_e{flip:g}_d{damage:g}_gq{gq}"
        jobs.extend(
            (build, key, f, flip, damage, gq, start, chunk, seed)
            for start, chunk in _chunks(targets)
        )
    triples: dict[str, list[tuple[float, str]]] = {}
    for part in _map(multiprocessing.get_context("fork"), workers, _grid_chunk, jobs):
        for key, confidence, relation in part:
            triples.setdefault(key, []).append((confidence, relation))
    return {key: grid_cell_summary(sorted(t)) for key, t in sorted(triples.items())}


def reference_files(data: Path, builds: list[str]) -> dict[str, dict[str, Any]]:
    """
    The tree and SNP files a run reads: sha256 and size of each, from the file itself.

    The download time and source come from MANIFEST.json in `data` ('yallhap download'
    writes it), and only when its sha256 is the file's, so a file replaced since then
    gets None rather than another file's date. YBrowse serves only its current SNP file,
    so the sha256 and date are what identify the one a run used.

    "downloaded" and "source" are the file's upstream record in MANIFEST.json: when and
    from where it was first fetched from upstream (or lifted, for "liftover:..."). For a
    file taken from a bundle's mirror that is the bundle's record, not this machine's
    fetch; for a YBrowse file, which no bundle mirrors, it is this download's.
    """
    manifest_path = data / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
    out: dict[str, dict[str, Any]] = {}
    for name in ["yfull_tree.json", *(f"ybrowse_snps_{b}.csv" for b in builds)]:
        path = data / name
        sha256 = file_sha256(path)
        recorded = manifest.get(name, {})
        vouched = recorded.get("sha256") == sha256
        out[name] = {
            "sha256": sha256,
            "size": path.stat().st_size,
            "downloaded": recorded.get("downloaded") if vouched else None,
            "source": recorded.get("url") if vouched else None,
        }
    return out


DEFAULT_GRID_BASELINE = Path(__file__).resolve().parent.parent / "results" / "sim_tier_grid.json"


def _grid_baseline_path(given: Path | None, opted_out: bool) -> Path | None:
    """The --grid baseline: the one given, else the committed record, unless opted out."""
    if given is not None and opted_out:
        raise click.UsageError("give --grid-baseline or --no-grid-baseline, not both")
    if opted_out:
        return None
    path = given or DEFAULT_GRID_BASELINE
    if not path.is_file():
        raise click.UsageError(f"no grid baseline at {path}; pass one or --no-grid-baseline")
    return path


def _baseline_record(path: Path | None, record: dict | None) -> dict[str, Any] | None:
    """Which baseline a grid run's ECE gates used: its file, run commit, sha256 and git blob."""
    if path is None or record is None:
        return None
    try:
        name = str(path.resolve().relative_to(DEFAULT_GRID_BASELINE.parent.parent))
    except ValueError:
        name = str(path)
    try:
        blob: str | None = _git_output(["hash-object", str(path)], path.parent)
    except (OSError, subprocess.CalledProcessError):
        blob = None
    return {
        "file": name,
        "commit": record.get("commit"),
        "sha256": file_sha256(path),
        "git_blob": blob,
    }


def _commit() -> str:
    """HEAD of the checkout this script belongs to, else $YALLHAP_COMMIT, else "unknown".

    git walks up from any directory into an enclosing repository, so a git archive unpacked
    inside another checkout would report that checkout's HEAD; git's answer counts only when
    its top level is this script's own checkout (the directory above scripts/).
    """
    here = Path(__file__).resolve().parent
    try:
        top = _git_output(["rev-parse", "--show-toplevel"], here)
        if Path(top).resolve() == here.parent:
            return _git_output(["rev-parse", "HEAD"], here)
    except (OSError, subprocess.CalledProcessError):
        pass
    return os.environ.get("YALLHAP_COMMIT", "unknown")


def _git_output(args: list[str], cwd: Path) -> str:
    return subprocess.run(
        ["git", *args], capture_output=True, text=True, check=True, cwd=cwd
    ).stdout.strip()


def _peak_rss_gb() -> float:
    children = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    own = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    divisor = 1024**3 if sys.platform == "darwin" else 1024**2  # bytes on macOS, KiB on Linux
    return round(max(own, children) / divisor, 2)


@click.command()
@click.option(
    "--data",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
    help="Directory with yfull_tree.json and ybrowse_snps_{grch38,grch37,t2t}.csv",
)
@click.option("--out", type=click.Path(path_type=Path), required=True, help="Summary JSON to write")
@click.option(
    "--calls-out",
    type=click.Path(path_type=Path),
    default=None,
    help="Calls TSV [default: --out with .calls.tsv]",
)
@click.option(
    "--men",
    type=click.IntRange(min=1),
    default=250,
    show_default=True,
    help="Men per scenario (per cell in --grid)",
)
@click.option(
    "--full-men",
    type=click.IntRange(min=1),
    default=100,
    show_default=True,
    help="Men in the full-coverage scenario, which costs ~12 s a man against ~3 s for the others",
)
@click.option("--builds", default=",".join(BUILDS), show_default=True)
@click.option("--workers", type=click.IntRange(min=1), default=8, show_default=True)
@click.option("--seed", type=int, default=7, show_default=True)
@click.option(
    "--golden",
    type=click.Path(path_type=Path),
    default=None,
    help="Golden calls TSV: any changed call fails the run",
)
@click.option(
    "--update-golden", is_flag=True, help="Rewrite --golden from this run instead of diffing"
)
@click.option("--grid", is_flag=True, help="Run the calibration grid instead of the per-batch tier")
@click.option(
    "--grid-baseline",
    type=click.Path(exists=True, path_type=Path),
    default=None,
    help="An earlier --grid summary: ECE may not rise above it "
    "[default: this checkout's results/sim_tier_grid.json]",
)
@click.option(
    "--no-grid-baseline",
    is_flag=True,
    help="Run --grid without ECE gates (for a run that has no comparable baseline)",
)
def main(
    data: Path,
    out: Path,
    calls_out: Path | None,
    men: int,
    full_men: int,
    builds: str,
    workers: int,
    seed: int,
    golden: Path | None,
    update_golden: bool,
    grid: bool,
    grid_baseline: Path | None,
    no_grid_baseline: bool,
) -> None:
    """Simulate men on the real tree, score four configurations, check the gates."""
    chosen = tuple(b for b in builds.split(",") if b)
    unknown = set(chosen) - set(BUILDS)
    if unknown:
        raise click.BadParameter(f"unknown builds {sorted(unknown)}", param_hint="--builds")
    started = time.time()
    summary: dict[str, Any] = {
        "commit": _commit(),
        "mode": "grid" if grid else "batch",
        "men": men,
        "full_coverage_men": None if grid else min(full_men, men),
        "seed": seed,
        "workers": workers,
        "reference": reference_files(data, list(chosen[:1] if grid else chosen)),
    }
    if grid:
        baseline_path = _grid_baseline_path(grid_baseline, no_grid_baseline)
        baseline_record = json.loads(baseline_path.read_text()) if baseline_path else None
        build = chosen[0]
        cells = run_grid(data, build, men, workers, seed)
        baseline = baseline_record["cells"] if baseline_record else None
        gates = evaluate_grid_gates(cells, baseline, builds=[build])
        summary.update(
            build=build,
            cells=cells,
            gates=gates,
            grid_baseline=_baseline_record(baseline_path, baseline_record),
        )
    else:
        rows = run_batch(data, chosen, men, full_men, workers, seed)
        calls_path = calls_out or out.with_suffix(".calls.tsv")
        write_calls(calls_path, rows)
        gates = evaluate_gates(tally(rows))
        problems: list[str] = []
        if golden is not None and update_golden:
            write_calls(golden, golden_subset(rows))
        elif golden is not None:
            problems = diff_golden(rows, read_calls(golden))
        summary.update(
            builds=list(chosen),
            scenarios={k: {"f": v[0], "error": v[1], "damage": v[2]} for k, v in SCENARIOS.items()},
            cells=tally(rows),
            gates=gates,
            golden={
                "file": str(golden) if golden else None,
                "changed": len(problems),
                "examples": problems[:20],
            },
        )
    summary.update(wall_seconds=round(time.time() - started, 1), peak_rss_gb=_peak_rss_gb())
    failed = [g for g in gates if g["passed"] is False]
    golden_failed = bool(not grid and summary["golden"]["changed"])
    summary["passed"] = not failed and not golden_failed
    out.write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    for g in gates:
        flag = "ok  " if g["passed"] else "FAIL"
        click.echo(
            f"{flag} {g['name']} {g.get('build') or g.get('cell')}: {g['measured']:.4f} (limit {g['threshold']})"
        )
    if golden_failed:
        click.echo(
            f"FAIL golden: {summary['golden']['changed']} calls changed or missing", err=True
        )
    click.echo(
        f"{summary['wall_seconds']} s, peak {summary['peak_rss_gb']} GB, passed={summary['passed']}"
    )
    sys.exit(0 if summary["passed"] else 1)


if __name__ == "__main__":
    main()
