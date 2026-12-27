#!/usr/bin/env python3
"""
Re-run a validation (task C1): every engine and option on the same men.

Inputs are a chrY VCF, Y labels for its men and a reference bundle. Labels
come from an AADR .anno file (--anno) or a sample<TAB>label file
(--labels). Each labelled man is classified by every configuration in
CONFIGS, and each call is scored against the label by its place on the
tree (yallhap.evaluation). Results are paired: the same samples in every
configuration, so configurations are compared with exact McNemar tests.

The labels were called by other tools from the same data: AADR's by its
own pipeline (Lazaridis et al. 2022, YFull 12.03) from the same captures;
1000 Genomes' by yhaplo on the same Phase 3 genotypes; gnomAD's HGDP men's
by yhaplo on their gnomAD genotypes, lifted to GRCh37 (lift_vcf_grch37.py).
Agreement is concordance with those tools, not accuracy against an
independent truth. Neither is scripts/downsample_agreement.py (C5): it
measures agreement with each man's own full-coverage call.

Outputs, in --out:
    calls.tsv     one row per sample: strata, label, and per configuration
                  the call, its relation to the label and its depth difference
    summary.json  provenance, exclusions, per-configuration summaries overall
                  and by chrY call density, and the paired comparisons

Examples:
    python scripts/validate_concordance.py \\
        --vcf work/aadr_v66p1_1240K.males.chrY.vcf.gz \\
        --anno /references/aadr/v66.p1/v66.p1_1240K.aadr.PUB.anno \\
        --bundle /references/yallhap/bundle-2026.10 --out results/aadr_v66p1
    python scripts/validate_concordance.py \\
        --vcf work/1kg_phase3.chrY.vcf.gz --labels work/1kg_yhaplo.tsv \\
        --dataset "1000 Genomes Phase 3 (yhaplo labels)" \\
        --bundle /references/yallhap/bundle-2026.10 --out results/1kg_phase3
    python scripts/validate_concordance.py \\
        --vcf work/gnomad_v312_hgdp.chrY.vcf.gz --labels work/hgdp_yhaplo.tsv \\
        --reference grch38 --dataset "gnomAD v3.1.2 HGDP men (yhaplo labels)" \\
        --bundle /references/yallhap/bundle-2026.10 --out results/gnomad_v312_hgdp
"""

from __future__ import annotations

import csv
import gc
import gzip
import json
import multiprocessing as mp
import os
import platform
import resource
import subprocess
import sys
import time
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from datetime import UTC, datetime
from pathlib import Path
from typing import cast

import click
import numpy as np

import yallhap
from yallhap import __version__
from yallhap.checksum import file_sha256
from yallhap.classifier import SUPPORT_SCORE, HaplogroupClassifier, read_batches
from yallhap.config import DEFAULTS
from yallhap.evaluation import ON_LINEAGE, LabelResolver, Outcome, score, summarize
from yallhap.snps import SNPDatabase
from yallhap.stats import holm, mcnemar_exact
from yallhap.tree import Tree

# name -> HaplogroupClassifier options (the filters are the CLI's, see config_options)
CONFIGS: dict[str, dict[str, object]] = {
    "heuristic": {},
    "heuristic_ancient": {"ancient_mode": True},
    "heuristic_ancient_tv": {"ancient_mode": True, "transversions_only": True},
    "bayes_uniform": {"bayesian": True, "prior_type": "uniform"},
    "bayes_edge": {"bayesian": True, "prior_type": "edge-length"},
    "bayes_ancient": {"bayesian": True, "ancient_mode": True},
    "bayes_ancient_tv": {"bayesian": True, "ancient_mode": True, "transversions_only": True},
}

# Paired comparisons reported: (a, b)
COMPARISONS = [
    ("bayes_uniform", "heuristic"),
    ("bayes_edge", "bayes_uniform"),
    ("bayes_ancient", "heuristic_ancient"),
    ("bayes_ancient_tv", "heuristic_ancient_tv"),
    ("heuristic_ancient", "heuristic"),
    ("bayes_ancient", "bayes_uniform"),
]

# Bins of the share of 1240K chrY sites with a call, as fractions
DENSITY_BINS = [(0.0, 0.01), (0.01, 0.04), (0.04, 0.10), (0.10, 0.25), (0.25, 0.50), (0.50, 1.01)]

# .anno columns (0-based) in AADR v66.p1
COL_ID, COL_SEX, COL_LABEL, COL_MANUAL, COL_DATE_BP = 0, 30, 34, 36, 10

_WORKER: dict[str, object] = {}


SNP_FILES = {"grch37": "ybrowse_snps_grch37.csv", "grch38": "ybrowse_snps_grch38.csv"}


def config_options() -> dict[str, dict[str, object]]:
    """
    Every configuration's classifier options, filters included, as the CLI sets them (C7).

    The depth and quality filters are the defaults of every entry point
    (yallhap.config.DEFAULTS) for the configuration's --ancient, so
    `yallhap classify --ancient` and its row here use the same ones. None, without
    --ancient, is the classifier's own default, which looks at what each call carries;
    a summary that records 10 and 20 was made with those for every call.
    """
    options: dict[str, dict[str, object]] = {}
    for name, own in CONFIGS.items():
        ancient = bool(own.get("ancient_mode"))
        min_depth, min_quality = DEFAULTS.filters(ancient=True) if ancient else (None, None)
        options[name] = {**own, "min_depth": min_depth, "min_quality": min_quality}
    return options


def filter_groups() -> dict[tuple[int | None, int | None], list[str]]:
    """Configurations by (min_depth, min_quality): those in a group can share one VCF read."""
    groups: dict[tuple[int | None, int | None], list[str]] = {}
    for name, opts in config_options().items():
        groups.setdefault((opts["min_depth"], opts["min_quality"]), []).append(name)  # type: ignore[arg-type]
    return groups


def _init_worker(bundle: str, reference: str) -> None:
    """Load the tree and SNP database once and build every configuration's classifier."""
    tree = Tree.from_json(Path(bundle) / "yfull_tree.json")
    db = SNPDatabase.from_ybrowse_gff_csv(Path(bundle) / SNP_FILES[reference])
    _WORKER["classifiers"] = {
        config: HaplogroupClassifier(tree, db, reference=reference, **options)  # type: ignore[arg-type]
        for config, options in config_options().items()
    }


def _classifier(config: str) -> HaplogroupClassifier:
    classifiers: dict[str, HaplogroupClassifier] = _WORKER["classifiers"]  # type: ignore[assignment]
    return classifiers[config]


@contextmanager
def worker_pool(
    workers: int, initializer: Callable[..., None], initargs: tuple[object, ...]
) -> Iterator[ProcessPoolExecutor]:
    """
    A pool whose workers share one load of the reference data, where they can.

    On Linux the parent runs `initializer` and forks the workers, which share its
    tree, SNP database and classifiers copy-on-write (gc.freeze keeps the workers'
    collections from writing to, and so copying, those pages): one load, not one a
    worker, and memory for many more workers. Elsewhere (macOS, where forking a
    process with system libraries' threads is unsafe, and Windows) each worker runs
    `initializer` itself. The pool is shut down, and the GC unfrozen, on leaving; on an
    error the chunks not yet started are cancelled.
    """
    if sys.platform != "darwin" and "fork" in mp.get_all_start_methods():
        initializer(*initargs)
        gc.freeze()
        try:
            yield from _cancelling(ProcessPoolExecutor(workers, mp_context=mp.get_context("fork")))
        finally:
            gc.unfreeze()
    else:
        yield from _cancelling(
            ProcessPoolExecutor(workers, initializer=initializer, initargs=initargs)
        )


def _cancelling(pool: ProcessPoolExecutor) -> Iterator[ProcessPoolExecutor]:
    """Yield the pool, then shut it down; on an error, cancel the chunks not yet started."""
    try:
        yield pool
    except BaseException:
        pool.shutdown(wait=True, cancel_futures=True)
        raise
    pool.shutdown(wait=True)


def peak_rss_gb() -> float:
    """This process's peak resident set so far, in GB (shared pages included)."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    divisor = 1024**3 if sys.platform == "darwin" else 1024**2  # bytes on macOS, KiB on Linux
    return round(peak / divisor, 2)


def memory_record(workers: dict[int, float]) -> dict[str, object]:
    """peak_rss_gb for a summary: the parent's, and each worker's (by its last report), largest first."""
    return {
        "parent": peak_rss_gb(),
        "workers": sorted(workers.values(), reverse=True),
        "note": "per process; shared copy-on-write pages count in each, so don't add them up",
    }


def _classify_chunk(
    vcf: str, samples: list[str]
) -> tuple[dict[str, list[dict[str, object]]], int, float]:
    """_classify in a worker, with the worker's pid and peak RSS."""
    return _classify(vcf, samples), os.getpid(), peak_rss_gb()


def chunks_of(samples: list[str], workers: int, chunk: int | None) -> list[list[str]]:
    """
    The men in chunks for the workers: `chunk` men each, or by default two chunks a worker.

    Each chunk reads the VCF once, so fewer chunks mean fewer passes over it; two a
    worker evens out chunks that take longer than others.
    """
    size = chunk or max(1, -(-len(samples) // (2 * workers)))
    return [samples[i : i + size] for i in range(0, len(samples), size)]


def _classify(vcf: str, samples: list[str]) -> dict[str, list[dict[str, object]]]:
    """Every configuration's calls for one chunk of men, reading the VCF once.

    Reading and converting the genotypes is most of the cost on a dense VCF, so
    one pass serves every configuration: each record is converted once, and each
    group of configurations with the same depth and quality filters gets the
    calls that pass them (read_batches).
    """
    groups = list(filter_groups().values())
    readers = [_classifier(configs[0]) for configs in groups]
    results: dict[str, list[dict[str, object]]] = {}
    for configs, variants in zip(groups, read_batches(readers, vcf, samples), strict=True):
        for config in configs:
            classifier = _classifier(config)
            calls = [classifier.classify_variants(variants[s], s) for s in samples]
            results[config] = [
                {
                    "sample": s,
                    "haplogroup": c.haplogroup,
                    "posterior": c.posterior,
                    "support_score": c.confidence if c.confidence_type == SUPPORT_SCORE else None,
                    "derived": c.snp_stats.derived,
                    "ancestral": c.snp_stats.ancestral,
                }
                for s, c in zip(samples, calls, strict=True)
            ]
    return results


def read_anno(path: Path) -> dict[str, dict[str, str]]:
    """Males of the .anno, by Genetic ID: label, manual override, date, data type."""
    rows: dict[str, dict[str, str]] = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        next(f)
        for line in f:
            col = line.rstrip("\n").split("\t")
            if col[COL_SEX] not in ("M", "M (XYY)"):
                continue
            rows[col[COL_ID]] = {
                "label": col[COL_LABEL].strip(),
                "manual": col[COL_MANUAL].strip(),
                "date_bp": col[COL_DATE_BP].strip(),
                "data_type": col[COL_ID].rsplit(".", 1)[-1] if "." in col[COL_ID] else "",
            }
    return rows


def read_labels(path: Path) -> dict[str, dict[str, str]]:
    """Labels from a sample<TAB>label file (other columns ignored)."""
    rows: dict[str, dict[str, str]] = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and not line.startswith("#"):
                rows[parts[0]] = {"label": parts[1], "manual": "", "date_bp": "", "data_type": ""}
    return rows


def vcf_samples(vcf: Path) -> list[str]:
    """The sample names on the VCF's #CHROM line, as call_density reads them."""
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    return []


def call_density(vcf: Path) -> dict[str, float]:
    """Share of the VCF's sites with a call, per sample."""
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break
        called = np.zeros(len(samples), dtype=np.int64)
        sites = 0
        for line in f:
            # GT is the first FORMAT field; missing is "." or "./." (gnomAD)
            gts = (c.split(":", 1)[0] for c in line.rstrip("\n").split("\t")[9:])
            called += np.fromiter((not g.startswith(".") for g in gts), dtype=bool)
            sites += 1
    return {s: float(c) / sites for s, c in zip(samples, called, strict=True)}


def density_bin(density: float) -> str:
    for low, high in DENSITY_BINS:
        if low <= density < high:
            return f"{low:.0%}-{min(high, 1.0):.0%}"
    return "?"


def _git(repo: Path, *args: str) -> str | None:
    try:
        return subprocess.run(
            ["git", *args], cwd=repo, capture_output=True, text=True, check=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def release_state(repo: Path, version: str, allow_dirty: bool) -> dict[str, object]:
    """
    The commit the numbers come from, refusing a tree that is not a release (C8).

    Published numbers must come from a clean tree whose HEAD carries the tag
    v<version> of the package that ran, imported from that tree's src/. Otherwise
    this raises, unless allow_dirty (development); the summary then records dirty=true.
    """
    commit = _git(repo, "rev-parse", "HEAD")
    if commit is None:
        problems = [f"{repo} is not a git checkout (or git is not installed)"]
    else:
        problems = []
        if _git(repo, "status", "--porcelain", "--untracked-files=no"):
            problems.append("the git tree has uncommitted changes")
        if f"v{version}" not in (_git(repo, "tag", "--points-at", "HEAD") or "").split():
            problems.append(f"HEAD is not tagged v{version} (the package's version)")
        package = Path(yallhap.__file__).resolve()
        if not package.is_relative_to((repo / "src").resolve()):
            problems.append(f"yallhap was imported from {package.parent}, not {repo}/src")
    if problems and not allow_dirty:
        raise click.UsageError(
            "; ".join(problems) + ". Run from a clean checkout at the release tag "
            "(--allow-dirty for development; the summary then says dirty)."
        )
    return {"commit": commit, "dirty": bool(problems)}


@click.command()
@click.option("--vcf", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--anno", type=click.Path(exists=True, path_type=Path), help="AADR .anno labels")
@click.option(
    "--labels", type=click.Path(exists=True, path_type=Path), help="sample<TAB>label file"
)
@click.option("--dataset", default="AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW)", show_default=True)
@click.option(
    "--reference", type=click.Choice(sorted(SNP_FILES)), default="grch37", show_default=True
)
@click.option("--bundle", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--workers", type=click.IntRange(min=1), default=12, show_default=True)
@click.option(
    "--chunk",
    type=click.IntRange(min=1),
    default=None,
    help="Men per chunk; each chunk reads the VCF once [default: two chunks a worker]",
)
@click.option("--limit", type=int, default=None, help="Classify only the first N men (testing)")
@click.option(
    "--allow-dirty",
    is_flag=True,
    help="Run from a dirty tree or an untagged commit (development; recorded as dirty)",
)
def main(
    vcf: Path,
    anno: Path | None,
    labels: Path | None,
    dataset: str,
    reference: str,
    bundle: Path,
    out: Path,
    workers: int,
    chunk: int | None,
    limit: int | None,
    allow_dirty: bool,
) -> None:
    """Classify the labelled men with every configuration and score the calls."""
    if (anno is None) == (labels is None):
        raise click.UsageError("give exactly one of --anno and --labels")
    state = release_state(Path(__file__).resolve().parent.parent, __version__, allow_dirty)
    started = time.time()
    out.mkdir(parents=True, exist_ok=True)
    tree = Tree.from_json(bundle / "yfull_tree.json")
    resolver = LabelResolver(tree)
    men = read_anno(anno) if anno else read_labels(labels)  # type: ignore[arg-type]
    in_vcf = set(vcf_samples(vcf))

    exclusions = {"not_in_vcf": 0, "no_label": 0, "manual_override": 0, "label_unmapped": 0}
    truth: dict[str, str] = {}
    for sample, row in men.items():
        if sample not in in_vcf:
            exclusions["not_in_vcf"] += 1
        elif row["label"] in ("", ".."):
            exclusions["no_label"] += 1
        elif row["manual"] not in ("", ".."):
            exclusions["manual_override"] += 1  # labelled in ISOGG notation; not placed
        elif (node := resolver.resolve(row["label"])) is None:
            exclusions["label_unmapped"] += 1
        else:
            truth[sample] = node
    samples = sorted(truth)[:limit] if limit else sorted(truth)
    click.echo(f"{len(samples)} men to classify; excluded {exclusions}", err=True)

    calls: dict[str, dict[str, dict[str, object]]] = {c: {} for c in CONFIGS}
    chunks = chunks_of(samples, workers, chunk)
    with worker_pool(workers, _init_worker, (str(bundle), reference)) as pool:
        futures = [pool.submit(_classify_chunk, str(vcf), part) for part in chunks]
        # The parent's own pass, while the workers classify
        density = call_density(vcf)
        worker_rss: dict[int, float] = {}
        for done, future in enumerate(futures, 1):
            chunk_calls, pid, rss = future.result()
            worker_rss[pid] = max(rss, worker_rss.get(pid, 0.0))
            for config, results in chunk_calls.items():
                calls[config].update({r["sample"]: r for r in results})  # type: ignore[misc]
            click.echo(f"  {done}/{len(futures)} chunks", err=True)

    outcomes = {
        c: {s: score(tree, truth[s], str(calls[c][s]["haplogroup"])) for s in samples}
        for c in CONFIGS
    }
    _write_calls(out / "calls.tsv", samples, men, density, truth, calls, outcomes)
    summary = {
        "dataset": dataset,
        "label_source": (
            "anno column 35, Y haplogroup in terminal mutation notation (YFull 12.03)"
            if anno
            else str(labels)
        ),
        "reference_build": reference,
        "yallhap_version": __version__,
        "commit": state["commit"],
        "git_sha": state["commit"],
        "dirty": state["dirty"],
        "python": platform.python_version(),
        "created": datetime.now(UTC).isoformat(timespec="seconds"),
        "runtime_seconds": round(time.time() - started),
        "peak_rss_gb": memory_record(worker_rss),
        "args": sys.argv[1:],
        "reference": _reference(bundle),
        "configs": config_options(),
        "n_samples": len(samples),
        "exclusions": exclusions,
        "metric": "yallhap.evaluation: tree relation of the call to the label's node",
        "results": {c: _by_bin(outcomes[c], samples, density) for c in CONFIGS},
        "comparisons": _comparisons(outcomes, samples),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    click.echo(
        f"Wrote {out}/calls.tsv and summary.json in {summary['runtime_seconds']} s", err=True
    )


def _reference(bundle: Path) -> dict[str, object]:
    """
    The tree and SNP files in `bundle`, checksummed from the files themselves.

    YBrowse serves only its current SNP file, so `download --bundle` can fetch a file other
    than the one the bundle names: the bundle is named only when every file here is the
    bundle's. The download time and source of each file come from MANIFEST.json, and only
    when its sha256 is the file's.

    "downloaded" and "source" are the file's upstream record in MANIFEST.json: when and
    from where it was first fetched from upstream (or lifted, for "liftover:..."). For a
    file taken from a bundle's mirror that is the bundle's record, not this machine's
    fetch; for a YBrowse file, which no bundle mirrors, it is this download's.
    """
    claimed = _read_json(bundle / "BUNDLE.json")
    downloaded = _read_json(bundle / "MANIFEST.json")
    files: dict[str, dict[str, object]] = {}
    for name in ("yfull_tree.json", *SNP_FILES.values()):
        path = bundle / name
        if not path.is_file():
            continue
        sha256 = file_sha256(path)
        recorded = downloaded.get(name, {})
        vouched = recorded.get("sha256") == sha256
        files[name] = {
            "sha256": sha256,
            "size": path.stat().st_size,
            "downloaded": recorded.get("downloaded") if vouched else None,
            "source": recorded.get("url") if vouched else None,
        }
    listed = claimed.get("files", {})
    matches = bool(files) and all(
        listed.get(name, {}).get("sha256") == entry["sha256"] for name, entry in files.items()
    )
    return {
        "bundle": claimed.get("bundle") if matches else None,
        "tree_sha256": files.get("yfull_tree.json", {}).get("sha256"),
        "snp_db_sha256": {name: files.get(name, {}).get("sha256") for name in SNP_FILES.values()},
        "files": files,
    }


def _read_json(path: Path) -> dict:
    return cast(dict, json.loads(path.read_text())) if path.is_file() else {}


def _by_bin(
    outcomes: dict[str, Outcome], samples: list[str], density: dict[str, float]
) -> dict[str, object]:
    bins: dict[str, list[Outcome]] = {}
    for s in samples:
        bins.setdefault(density_bin(density[s]), []).append(outcomes[s])
    return {
        "all": summarize(outcomes[s] for s in samples),
        "by_chrY_call_density": {b: summarize(o) for b, o in sorted(bins.items())},
    }


def _comparisons(outcomes: dict[str, dict[str, Outcome]], samples: list[str]) -> list[dict]:
    rows = []
    for first, second in COMPARISONS:
        for measure, ok in (
            ("exact", lambda o: o.relation == "exact"),
            ("on_lineage", lambda o: o.relation in ON_LINEAGE),
        ):
            test = mcnemar_exact(
                [ok(outcomes[first][s]) for s in samples],
                [ok(outcomes[second][s]) for s in samples],
            )
            rows.append({"first": first, "second": second, "measure": measure, **test})
    for row, adjusted in zip(rows, holm([cast(float, r["p_exact"]) for r in rows]), strict=True):
        row["p_holm"] = adjusted
    return rows


def _heuristic(config: str) -> bool:
    return not CONFIGS[config].get("bayesian")


def _write_calls(path, samples, men, density, truth, calls, outcomes) -> None:  # type: ignore[no-untyped-def]
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        header = ["sample", "data_type", "date_bp", "chrY_call_density", "label", "label_node"]
        for c in CONFIGS:
            header += [f"{c}.call", f"{c}.relation", f"{c}.depth_difference", f"{c}.posterior"]
            if _heuristic(c):
                header.append(f"{c}.support_score")
        writer.writerow(header)
        for s in samples:
            row = [s, men[s]["data_type"], men[s]["date_bp"], f"{density[s]:.4f}"]
            row += [men[s]["label"], truth[s]]
            for c in CONFIGS:
                o, call = outcomes[c][s], calls[c][s]
                posterior = call["posterior"]
                row += [
                    call["haplogroup"],
                    o.relation,
                    "" if o.depth_difference is None else o.depth_difference,
                    "" if posterior is None else f"{posterior:.6f}",
                ]
                if _heuristic(c):
                    support = call["support_score"]
                    row.append("" if support is None else f"{support:.4f}")
            writer.writerow(row)


if __name__ == "__main__":
    main()
