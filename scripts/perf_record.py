#!/usr/bin/env python3
"""
Record yallHap's speed and memory on the real reference, and compare with a baseline (K11).

Metrics, each measured in a fresh subprocess so its peak RSS is its own:

  startup_<build>             load the tree and SNP database, build the classifier (grch38, grch37, t2t)
  persample_<kind>_<engine>   classify one simulated sample; kind is "variant_only" (derived calls
                              on the path) or "all_sites" (every tree site called); engine is
                              heuristic or bayesian (grch38)
  batch_<engine>              classify_batch of --batch-samples simulated samples x every tree site
  bam_30x                     classify_from_bam on a simulated 30x BAM over a 2 Mb region
                              (seconds_per_mb is the classify time over the 2 Mb)
  allsites_2mb                classify an all-sites VCF with a record at every position of 2 Mb

Each has "seconds" and "rss_mb" (whole-process peak, so it includes the reference load). Only
simulated genotypes are used. Setup files are written once to --workdir and are not timed.

    python scripts/perf_record.py --data ~/yallhap/data --out perf.json
    python scripts/perf_record.py --data ~/yallhap/data --out perf.json --baseline results/perf/base.json

With --baseline the run exits 1 if any seconds or rss_mb metric is more than --threshold
(default 25%) above the baseline, if any metric failed, timed out or was killed, or if a
baseline metric is missing from the run. A metric new in this run (not in the baseline) is
listed, not failed. Seconds under --min-seconds in both runs are too small to compare and
are skipped. The run refuses to compare at all when the inputs (tree_sites, batch_samples,
region) or the machine type differ from the baseline's (off GCP, where there is no machine
type, the core count, OS and CPU type), unless --allow-mismatch is given; then the differences
are printed as a warning. An unknown --only name is refused. --only with --baseline is still
a full-set gate: every baseline metric the run leaves out fails as missing, so use --only
without --baseline for a spot check.
"""

from __future__ import annotations

import json
import os
import platform
import random
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import click

SCHEMA = 1
THRESHOLD = 0.25
# What must match between a run and its baseline for the comparison to mean anything
MATCHED_INPUTS = ("tree_sites", "batch_samples", "region")
MATCHED_MACHINE = ("machine_type",)
# Off GCP there is no machine type; then the core count, OS and CPU type must match instead.
# Not platform.platform(): it names the kernel and libc, which change with every update.
MATCHED_WITHOUT_MACHINE_TYPE = ("cpu_count", "system", "arch")
MIN_SECONDS = 0.1
BUILDS = ("grch38", "grch37", "t2t")
ENGINES = ("heuristic", "bayesian")
CHRY_LENGTH = {"grch37": 59373566, "grch38": 57227415, "t2t": 62460029}
REGION_MB = 2
BAM_DEPTH = 30
BAM_READ_LENGTH = 150
N_TARGETS = 50
DEPTH = 30
SEED = 1


# --- comparison (pure) ---------------------------------------------------------------------


def flatten(record: dict[str, Any]) -> dict[str, float]:
    """Metric record -> {"name.seconds": x, "name.rss_mb": y, ...}."""
    flat: dict[str, float] = {}
    for name, values in record.get("metrics", {}).items():
        for key in ("seconds", "rss_mb"):
            if key in values:
                flat[f"{name}.{key}"] = float(values[key])
    return flat


def compare(
    baseline: dict[str, Any],
    current: dict[str, Any],
    threshold: float = THRESHOLD,
    min_seconds: float = MIN_SECONDS,
) -> list[dict[str, Any]]:
    """
    One row per metric in either record: baseline, current, ratio, status.

    Status is "ok", "regression" (current above baseline by more than `threshold`),
    "tiny" (a seconds metric under `min_seconds` in both), "missing" (in the baseline but
    not this run), or "new" (in this run but not the baseline).
    """
    base, cur = flatten(baseline), flatten(current)
    rows = []
    for key in sorted(set(base) | set(cur)):
        b, c = base.get(key), cur.get(key)
        row: dict[str, Any] = {"metric": key, "baseline": b, "current": c, "ratio": None}
        if c is None:
            row["status"] = "missing"
        elif b is None:
            row["status"] = "new"
        else:
            row["ratio"] = c / b if b else None
            if key.endswith(".seconds") and b < min_seconds and c < min_seconds:
                row["status"] = "tiny"
            elif c > b * (1 + threshold):
                row["status"] = "regression"
            else:
                row["status"] = "ok"
        rows.append(row)
    return rows


def mismatches(baseline: dict[str, Any], current: dict[str, Any]) -> list[str]:
    """Each input or machine field that differs between the records; [] if comparable."""
    found = []
    machine: tuple[str, ...] = MATCHED_MACHINE
    if (baseline.get("machine") or {}).get("machine_type") is None or (
        current.get("machine") or {}
    ).get("machine_type") is None:
        machine = (*MATCHED_MACHINE, *MATCHED_WITHOUT_MACHINE_TYPE)
    for section, keys in (("inputs", MATCHED_INPUTS), ("machine", machine)):
        b, c = baseline.get(section) or {}, current.get(section) or {}
        found += [
            f"{section}.{key}: baseline {b.get(key)!r}, this run {c.get(key)!r}"
            for key in keys
            if b.get(key) != c.get(key)
        ]
    return found


def gate_failures(current: dict[str, Any], rows: list[dict[str, Any]]) -> list[str]:
    """
    Why the run fails against its baseline; [] if it passes.

    A metric that failed, timed out or was killed fails, as does a baseline metric this run
    lacks and any regression. A metric new in this run does not.
    """
    failures = [f"{name}: {error}" for name, error in (current.get("skipped") or {}).items()]
    failures += [
        f"{r['metric']}: in the baseline, not in this run" for r in rows if r["status"] == "missing"
    ]
    failures += [
        f"{r['metric']}: regressed {r['baseline']:.2f} -> {r['current']:.2f}"
        for r in rows
        if r["status"] == "regression"
    ]
    return failures


def format_table(rows: list[dict[str, Any]]) -> str:
    def cell(v: float | None) -> str:
        return "-" if v is None else f"{v:.2f}"

    lines = [f"{'metric':44} {'baseline':>10} {'current':>10} {'ratio':>7}  status"]
    for r in rows:
        ratio = "-" if r["ratio"] is None else f"{r['ratio']:.2f}"
        lines.append(
            f"{r['metric']:44} {cell(r['baseline']):>10} {cell(r['current']):>10} "
            f"{ratio:>7}  {r['status']}"
        )
    return "\n".join(lines)


# --- machine -------------------------------------------------------------------------------


def machine_info() -> dict[str, Any]:
    """Where the numbers came from: GCP machine type if there is one, cores, load, versions."""
    machine_type = None
    try:
        request = urllib.request.Request(
            "http://metadata.google.internal/computeMetadata/v1/instance/machine-type",
            headers={"Metadata-Flavor": "Google"},
        )
        with urllib.request.urlopen(request, timeout=2) as response:
            machine_type = response.read().decode().rsplit("/", 1)[-1]
    except OSError:
        pass
    import yallhap

    return {
        "machine_type": machine_type,
        "cpu_count": os.cpu_count(),
        "load_average": list(os.getloadavg()),
        "platform": platform.platform(),
        "system": platform.system(),
        "arch": platform.machine(),
        "python": platform.python_version(),
        "yallhap": yallhap.__version__,
    }


# --- simulation (setup, not timed) ---------------------------------------------------------


def _sites(clf: Any) -> dict[int, tuple[str, str]]:
    """Position -> (ancestral, derived) for every tree site, first SNP at the position."""
    alleles: dict[int, tuple[str, str]] = {}
    for info in clf._node_to_snp_info.values():
        for pos, name in info:
            snp = clf._snp_name_to_snp[name]
            alleles.setdefault(pos, (snp.ancestral.upper(), snp.derived.upper()))
    return alleles


def _derived_at(clf: Any, target: str) -> set[int]:
    """Positions where a sample of haplogroup `target` is derived: every site on its path."""
    return {
        pos
        for node in clf.tree.path_to_root(target)
        for pos, _ in clf._node_to_snp_info.get(node, [])
    }


def _targets(clf: Any, n: int, rng: random.Random) -> list[str]:
    """n nodes that have sites, drawn without bias towards depth."""
    nodes = sorted(clf._node_to_snp_info)
    return rng.sample(nodes, min(n, len(nodes)))


def _deepest(clf: Any) -> str:
    nodes = sorted(clf._node_to_snp_info)
    return str(max(nodes, key=lambda n: len(clf.tree.path_to_root(n))))


def _gt_field(call: int) -> str:
    return f"{call}:{DEPTH}:99:{DEPTH},0" if call == 0 else f"{call}:{DEPTH}:99:0,{DEPTH}"


def _write_vcf(
    path: Path, records: Iterable[tuple[int, str, str, list[str]]], names: list[str]
) -> None:
    """Write a bgzipped, tabix-indexed haploid chrY VCF from (pos, ref, alt, sample fields)."""
    import pysam

    plain = path.with_suffix("")
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID=chrY,length={CHRY_LENGTH['grch38']}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        out.write(
            "\t".join(
                ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]
            )
            + "\n"
        )
        for pos, ref, alt, fields in records:
            out.write(
                f"chrY\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP:GQ:AD\t"
                + "\t".join(fields)
                + "\n"
            )
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    plain.unlink(missing_ok=True)


def _densest_window(positions: list[int], width: int) -> int:
    """Start of the `width`-bp window with the most positions (sorted input)."""
    best_start, best_n, j = positions[0], 0, 0
    for i, start in enumerate(positions):
        while positions[j] < start + width:
            j += 1
            if j == len(positions):
                break
        n = j - i
        if n > best_n:
            best_start, best_n = start, n
        if j == len(positions):
            break
    return best_start


def prepare(clf: Any, workdir: Path, batch_samples: int) -> dict[str, Any]:
    """Write the simulated inputs to workdir (skipping any already there) and describe them."""
    import pysam

    rng = random.Random(SEED)
    alleles = _sites(clf)
    positions = sorted(alleles)
    target = _deepest(clf)
    derived = _derived_at(clf, target)
    info: dict[str, Any] = {
        "tree_sites": len(positions),
        "target": target,
        "path_sites": len(derived),
    }

    files = {
        "variant_only": workdir / "variant_only.vcf.gz",
        "all_sites": workdir / "all_sites.vcf.gz",
        "batch": workdir / f"batch_{batch_samples}.vcf.gz",
        "allsites_2mb": workdir / "allsites_2mb.vcf.gz",
        "bam": workdir / "sim30x.bam",
    }
    if not files["variant_only"].exists():
        _write_vcf(
            files["variant_only"],
            ((p, alleles[p][0], alleles[p][1], [_gt_field(1)]) for p in positions if p in derived),
            ["S1"],
        )
    if not files["all_sites"].exists():
        _write_vcf(
            files["all_sites"],
            ((p, alleles[p][0], alleles[p][1], [_gt_field(int(p in derived))]) for p in positions),
            ["S1"],
        )
    if not files["batch"].exists():
        targets = _targets(clf, N_TARGETS, rng)
        derived_by_target = [_derived_at(clf, t) for t in targets]
        columns = [[_gt_field(int(p in d)) for p in positions] for d in derived_by_target]
        assignment = [rng.randrange(len(targets)) for _ in range(batch_samples)]
        _write_vcf(
            files["batch"],
            (
                (p, alleles[p][0], alleles[p][1], [columns[t][i] for t in assignment])
                for i, p in enumerate(positions)
            ),
            [f"S{i}" for i in range(batch_samples)],
        )
    start = _densest_window(positions, REGION_MB * 1_000_000)
    end = start + REGION_MB * 1_000_000
    info["region"] = [start, end]
    if not files["allsites_2mb"].exists():
        _write_vcf(
            files["allsites_2mb"],
            (
                (
                    (p, alleles[p][0], alleles[p][1], [_gt_field(int(p in derived))])
                    if p in alleles
                    else (p, "A", ".", [_gt_field(0)])
                )
                for p in range(start, end)
            ),
            ["S1"],
        )
    if not files["bam"].exists():
        header = pysam.AlignmentHeader.from_dict(
            {
                "HD": {"VN": "1.6", "SO": "coordinate"},
                "SQ": [{"SN": "chrY", "LN": CHRY_LENGTH["grch38"]}],
                "RG": [{"ID": "rg1", "SM": "S1"}],
            }
        )
        step = BAM_READ_LENGTH // BAM_DEPTH
        in_region = [p for p in positions if start <= p < end]
        with pysam.AlignmentFile(str(files["bam"]) + ".unsorted", "wb", header=header) as bam:
            lo = 0
            for read_start in range(start, end - BAM_READ_LENGTH, step):
                bases = ["C"] * BAM_READ_LENGTH
                while lo < len(in_region) and in_region[lo] < read_start:
                    lo += 1
                k = lo
                while k < len(in_region) and in_region[k] < read_start + BAM_READ_LENGTH:
                    p = in_region[k]
                    bases[p - read_start] = alleles[p][1] if p in derived else alleles[p][0]
                    k += 1
                read = pysam.AlignedSegment(header)
                read.query_name = f"r{read_start}"
                read.query_sequence = "".join(bases)
                read.flag = 0
                read.reference_id = 0
                read.reference_start = read_start - 1
                read.mapping_quality = 60
                read.cigartuples = [(0, BAM_READ_LENGTH)]
                read.query_qualities = pysam.qualitystring_to_array("I" * BAM_READ_LENGTH)
                read.set_tag("RG", "rg1")
                bam.write(read)
        os.replace(str(files["bam"]) + ".unsorted", files["bam"])
        pysam.index(str(files["bam"]))
    return info


# --- one metric, run inside its own process ------------------------------------------------


def _load(data: Path, build: str, **config: Any) -> Any:
    from yallhap.classifier import HaplogroupClassifier
    from yallhap.snps import SNPDatabase
    from yallhap.tree import Tree

    tree = Tree.from_json(data / "yfull_tree.json")
    db = SNPDatabase.load(data / f"ybrowse_snps_{build}.csv")
    # The filters the recorded baselines ran with, before Decision 24 changed the defaults
    config = {"min_depth": 1, "min_quality": 20, **config}
    return HaplogroupClassifier(tree, db, reference=build, **config)  # type: ignore[arg-type]


def measure(metric: str, data: Path, workdir: Path, batch_samples: int) -> dict[str, Any]:
    """Run one metric and return its in-process seconds (and any extra fields)."""
    if metric.startswith("startup_"):
        start = time.perf_counter()
        _load(data, metric.removeprefix("startup_"))
        return {"seconds": time.perf_counter() - start}

    engine = metric.rsplit("_", 1)[-1]
    clf = _load(data, "grch38", bayesian=(engine == "bayesian"))
    if metric.startswith("persample_"):
        kind = metric.removeprefix("persample_").removesuffix(f"_{engine}")
        path = workdir / f"{kind}.vcf.gz"
        start = time.perf_counter()
        clf.classify(path)
    elif metric.startswith("batch_"):
        path = workdir / f"batch_{batch_samples}.vcf.gz"
        samples = [f"S{i}" for i in range(batch_samples)]
        start = time.perf_counter()
        clf.classify_batch(path, samples)
    elif metric == "bam_30x":
        start = time.perf_counter()
        clf.classify_from_bam(workdir / "sim30x.bam")
        seconds = time.perf_counter() - start
        return {"seconds": seconds, "seconds_per_mb": seconds / REGION_MB}
    elif metric == "allsites_2mb":
        start = time.perf_counter()
        clf.classify(workdir / "allsites_2mb.vcf.gz")
    else:
        raise click.UsageError(f"Unknown metric {metric}")
    return {"seconds": time.perf_counter() - start}


def metric_names() -> list[str]:
    names = [f"startup_{b}" for b in BUILDS]
    names += [f"persample_{k}_{e}" for k in ("variant_only", "all_sites") for e in ENGINES]
    names += [f"batch_{e}" for e in ENGINES]
    return [*names, "bam_30x", "allsites_2mb"]


def _peak_rss_mb(usage: Any) -> float:
    # ru_maxrss is kilobytes on Linux and bytes on macOS
    return float(usage.ru_maxrss) / (1024 * 1024 if sys.platform == "darwin" else 1024)


def run_child(args: list[str], timeout: float | None) -> tuple[dict[str, Any] | None, float, str]:
    """Run this script with args in a fresh process; return (its JSON, peak RSS MB, error)."""
    with tempfile.TemporaryFile("w+") as out, tempfile.TemporaryFile("w+") as err:
        proc = subprocess.Popen(
            [sys.executable, os.path.abspath(__file__), *args], stdout=out, stderr=err, text=True
        )
        deadline = None if timeout is None else time.monotonic() + timeout
        # wait4 gives this child's own rusage; getrusage(RUSAGE_CHILDREN) is the max over all children
        while True:
            pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
            if pid:
                break
            if deadline is not None and time.monotonic() > deadline:
                proc.kill()
                os.wait4(proc.pid, 0)
                return None, 0.0, f"timed out after {timeout:.0f} s"
            time.sleep(0.5)
        proc.returncode = os.waitstatus_to_exitcode(status)
        rss = _peak_rss_mb(usage)
        out.seek(0)
        err.seek(0)
        stdout, stderr = out.read(), err.read()
    if proc.returncode:
        if proc.returncode < 0:  # SIGKILL here is almost always the out-of-memory killer
            return None, rss, f"killed by signal {-proc.returncode} (out of memory?)"
        return None, rss, stderr.strip().splitlines()[-1] if stderr.strip() else "failed"
    return json.loads(stdout.strip().splitlines()[-1]), rss, ""


# --- command line --------------------------------------------------------------------------


@click.group()
def cli() -> None:
    """Record performance (run) or measure one metric (internal)."""


@cli.command("_measure", hidden=True)
@click.argument("metric")
@click.option("--data", type=click.Path(path_type=Path), required=True)
@click.option("--workdir", type=click.Path(path_type=Path), required=True)
@click.option("--batch-samples", type=int, required=True)
def measure_cmd(metric: str, data: Path, workdir: Path, batch_samples: int) -> None:
    print(json.dumps(measure(metric, data, workdir, batch_samples)))


@cli.command("_prepare", hidden=True)
@click.option("--data", type=click.Path(path_type=Path), required=True)
@click.option("--workdir", type=click.Path(path_type=Path), required=True)
@click.option("--batch-samples", type=int, required=True)
def prepare_cmd(data: Path, workdir: Path, batch_samples: int) -> None:
    workdir.mkdir(parents=True, exist_ok=True)
    print(json.dumps(prepare(_load(data, "grch38"), workdir, batch_samples)))


@cli.command("run")
@click.option(
    "--data",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
    help="Directory with yfull_tree.json and ybrowse_snps_{grch37,grch38,t2t}.csv.",
)
@click.option("--out", type=click.Path(path_type=Path), required=True, help="JSON record to write.")
@click.option(
    "--baseline",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Earlier record; exit 1 if any metric is worse by more than --threshold.",
)
@click.option(
    "--workdir",
    type=click.Path(path_type=Path),
    default=Path("perf_work"),
    show_default=True,
    help="Where simulated inputs are written (reused if present).",
)
@click.option("--threshold", type=float, default=THRESHOLD, show_default=True)
@click.option("--min-seconds", type=float, default=MIN_SECONDS, show_default=True)
@click.option("--batch-samples", type=int, default=1000, show_default=True)
@click.option(
    "--timeout", type=float, default=3600, show_default=True, help="Seconds allowed per metric."
)
@click.option("--only", multiple=True, help="Run only these metrics (repeatable).")
@click.option(
    "--allow-mismatch",
    is_flag=True,
    help="Compare with --baseline even if its inputs or machine type differ (with a warning).",
)
def run_cmd(
    data: Path,
    out: Path,
    baseline: Path | None,
    workdir: Path,
    threshold: float,
    min_seconds: float,
    batch_samples: int,
    timeout: float,
    only: tuple[str, ...],
    allow_mismatch: bool,
) -> None:
    """Measure every metric, write the record, and compare with --baseline."""
    unknown = sorted(set(only) - set(metric_names()))
    if unknown:
        raise click.BadParameter(
            f"unknown metric(s) {', '.join(unknown)}; known: {', '.join(metric_names())}",
            param_hint="--only",
        )
    common = ["--data", str(data), "--workdir", str(workdir), "--batch-samples", str(batch_samples)]
    prep, _, error = run_child(["_prepare", *common], None)
    if prep is None:
        raise click.ClickException(f"setup failed: {error}")
    record: dict[str, Any] = {
        "schema": SCHEMA,
        "machine": machine_info(),
        "inputs": {**prep, "batch_samples": batch_samples},
        "metrics": {},
        "skipped": {},
    }
    for metric in only or metric_names():
        result, rss, error = run_child(["_measure", metric, *common], timeout)
        if result is None:
            record["skipped"][metric] = error
            click.echo(f"{metric}: skipped ({error})", err=True)
            continue
        record["metrics"][metric] = {**result, "rss_mb": round(rss, 1)}
        click.echo(f"{metric}: {result['seconds']:.2f} s, {rss:.0f} MB", err=True)
    out.write_text(json.dumps(record, indent=2) + "\n")
    if baseline is None:
        return
    base = json.loads(baseline.read_text())
    differ = mismatches(base, record)
    if differ and not allow_mismatch:
        raise click.ClickException(
            "this run is not comparable with the baseline (use --allow-mismatch to compare "
            "anyway): " + "; ".join(differ)
        )
    for difference in differ:
        click.echo(f"warning: not like for like: {difference}", err=True)
    rows = compare(base, record, threshold, min_seconds)
    click.echo(format_table(rows))
    failures = gate_failures(record, rows)
    if failures:
        for failure in failures:
            click.echo(f"FAIL {failure}", err=True)
        raise click.ClickException(
            f"{len(failures)} problem(s) against the baseline (regressions over "
            f"{threshold:.0%}, failed or missing metrics)"
        )


def main() -> None:
    # `perf_record.py --data ...` is shorthand for `perf_record.py run --data ...`
    known = {"run", "_measure", "_prepare"}
    if len(sys.argv) > 1 and sys.argv[1] not in known:
        sys.argv.insert(1, "run")
    elif len(sys.argv) == 1:  # no arguments
        sys.argv.append("--help")
    cli()


if __name__ == "__main__":
    main()
