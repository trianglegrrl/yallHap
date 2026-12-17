#!/usr/bin/env python3
"""
Run the Nextflow and Snakemake workflows on the full reference data, and check each merged
TSV equals what `yallhap classify` writes for the same inputs (L9, the VM step).

For each build (grch38 and t2t) it writes simulated inputs from the real tree: a single-sample
VCF, a three-sample VCF read at its second sample, a VCF with no tree site (a no-call), and,
on grch38, a simulated 30x BAM. Only simulated genotypes are used. It then runs `yallhap
classify` on each, `snakemake` and `nextflow run` on the sample sheet, and compares every
column, the sample name included. Run it with `yallhap`, `snakemake` and `nextflow` on PATH,
with yallhap installed from the checkout under test.

    python scripts/pipeline_fullref.py --data ~/yallhap/data --work /tmp/l9 --out l9.json

Exit status 0 when every comparison passed. --out records what ran and each sample's call.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import time
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import click

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import perf_record as perf  # noqa: E402

NA_POSITION = 100  # not a tree site: the sample has no calls


def write_vcf(
    path: Path, build: str, records: list[tuple[int, str, str, list[str]]], names: list[str]
) -> None:
    """Write a bgzipped, indexed haploid chrY VCF whose header names the build's chrY length."""
    import pysam

    plain = path.with_suffix("")
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID=chrY,length={perf.CHRY_LENGTH[build]}>\n")
        for tag, number, kind in (("GT", 1, "String"), ("DP", 1, "Integer"), ("GQ", 1, "Integer")):
            out.write(f'##FORMAT=<ID={tag},Number={number},Type={kind},Description="{tag}">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n')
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


def run(argv: list[str], cwd: Path, log: Path, ok: tuple[int, ...] = (0,)) -> float:
    """Run a command, logging its output; fail the script unless its exit status is in `ok`."""
    start = time.time()
    with open(log, "w") as handle:
        done = subprocess.run(argv, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT)
    if done.returncode not in ok:
        raise click.ClickException(f"{' '.join(argv[:3])} exited {done.returncode}; see {log}")
    return round(time.time() - start, 1)


def simulate(data: Path, build: str, work: Path) -> list[dict[str, str]]:
    """Write this build's inputs under `work`; return its sample sheet rows."""
    clf = perf._load(data, build)
    alleles = perf._sites(clf)
    positions = sorted(alleles)
    nodes = sorted(clf._node_to_snp_info)
    targets = [perf._deepest(clf), nodes[len(nodes) // 3], nodes[2 * len(nodes) // 3]]
    derived = [perf._derived_at(clf, t) for t in targets]

    def records(
        columns: list[set[int]], variant_only: bool
    ) -> Iterator[tuple[int, str, str, list[str]]]:
        for p in positions:
            if variant_only and not any(p in d for d in columns):
                continue
            yield (p, alleles[p][0], alleles[p][1], [perf._gt_field(int(p in d)) for d in columns])

    single = work / "single.vcf.gz"
    write_vcf(single, build, list(records([derived[0]], True)), ["S1"])
    multi = work / "multi.vcf.gz"
    write_vcf(multi, build, list(records(derived, False)), ["M1", "M2", "M3"])
    none = work / "nocall.vcf.gz"
    write_vcf(none, build, [(NA_POSITION, "A", "C", [perf._gt_field(1)])], ["N1"])
    rows = [
        {"sample_id": "S1", "vcf_path": str(single), "sample_name": ""},
        {"sample_id": "M2", "vcf_path": str(multi), "sample_name": "M2"},
        {"sample_id": "N1", "vcf_path": str(none), "sample_name": ""},
    ]
    if build == "grch38":
        (work / "perf").mkdir()
        perf.prepare(clf, work / "perf", 1)
        rows.append(
            {"sample_id": "BAM1", "vcf_path": str(work / "perf" / "sim30x.bam"), "sample_name": ""}
        )
    return rows


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


@click.command()
@click.option("--data", type=click.Path(exists=True, path_type=Path), required=True)
@click.option("--work", type=click.Path(path_type=Path), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--cores", default=4, show_default=True)
def main(data: Path, work: Path, out: Path, cores: int) -> None:
    data, work = data.resolve(), work.resolve()
    if work.exists() and any(work.iterdir()):
        raise click.UsageError(f"--work {work} is not empty; give a new or empty folder")
    record: dict[str, Any] = {
        "yallhap": subprocess.check_output(["yallhap", "--version"], text=True).strip(),
        "builds": {},
    }
    problems: list[str] = []
    for build in ("grch38", "t2t"):
        wd = work / build
        wd.mkdir(parents=True)
        rows = simulate(data, build, wd)
        sheet = wd / "samples.csv"
        with open(sheet, "w", newline="") as handle:
            writer = csv.DictWriter(handle, ["sample_id", "vcf_path", "sample_name"])
            writer.writeheader()
            writer.writerows(rows)
        tree, db = data / "yfull_tree.json", data / f"ybrowse_snps_{build}.csv"

        direct: dict[str, dict[str, str]] = {}
        header: list[str] = []
        for row in rows:
            tsv = wd / f"direct_{row['sample_id']}.tsv"
            argv = [
                "yallhap",
                "classify",
                row["vcf_path"],
                "--tree",
                str(tree),
                "--snp-db",
                str(db),
            ]
            argv += [
                "--reference",
                build,
                "--format",
                "json",
                "--output",
                str(wd / f"direct_{row['sample_id']}.json"),
            ]
            argv += ["--tsv-out", str(tsv)] + (
                ["--sample", row["sample_name"]] if row["sample_name"] else []
            )
            run(argv, wd, wd / f"direct_{row['sample_id']}.log", ok=(0, 1))
            header, direct_rows = read_tsv(tsv)
            direct[row["sample_id"]] = direct_rows[0]

        timings: dict[str, float] = {}
        (wd / "snakemake.yaml").write_text(
            f'samples: "{sheet}"\ntree: "{tree}"\nsnp_db: "{db}"\nreference: "{build}"\noutdir: "{wd / "snakemake_results"}"\n'
        )
        timings["snakemake"] = run(
            [
                "snakemake",
                "--cores",
                str(cores),
                "-s",
                str(ROOT / "pipelines/snakemake/Snakefile"),
                "--directory",
                str(wd),
                "--configfile",
                str(wd / "snakemake.yaml"),
            ],
            wd,
            wd / "snakemake.log",
        )
        timings["nextflow"] = run(
            [
                "nextflow",
                "run",
                str(ROOT / "pipelines/nextflow/main.nf"),
                "-ansi-log",
                "false",
                "-work-dir",
                str(wd / "nf_work"),
                "--input",
                str(sheet),
                "--tree",
                str(tree),
                "--snp_db",
                str(db),
                "--reference",
                build,
                "--outdir",
                str(wd / "nextflow_results"),
            ],
            wd,
            wd / "nextflow.log",
        )
        for engine, merged in (
            ("snakemake", wd / "snakemake_results/yallhap_results.tsv"),
            ("nextflow", wd / "nextflow_results/yallhap_results.tsv"),
        ):
            got_header, got_rows = read_tsv(merged)
            if got_header != header:
                problems.append(f"{build} {engine}: columns {got_header} != {header}")
            if len(got_rows) != len(rows):
                problems.append(f"{build} {engine}: {len(got_rows)} rows, not {len(rows)}")
                continue

            # The engines order rows differently (Nextflow by file name), so compare the rows
            # as a sorted list, with the sample name: a result given to the wrong sample fails
            wanted = sorted(tuple(r[c] for c in header) for r in direct.values())
            if sorted(tuple(r[c] for c in header) for r in got_rows) != wanted:
                problems.append(f"{build} {engine}: rows differ from yallhap classify's")
        calls = {k: v["haplogroup"] for k, v in direct.items()}
        if calls["N1"] != "NA":
            problems.append(f"{build}: the no-call sample was called {calls['N1']}")
        record["builds"][build] = {
            "samples": [r["sample_id"] for r in rows],
            "calls": calls,
            "seconds": timings,
        }
    record["problems"] = problems
    out.write_text(json.dumps(record, indent=2) + "\n")
    for p in problems:
        click.echo(p, err=True)
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
