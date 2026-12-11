#!/usr/bin/env python3
"""
Inputs for running the Nextflow and Snakemake workflows on the minitree fixture,
and the check that their merged TSV equals what `yallhap batch` writes.

    pipeline_fixture.py prepare DIR   write VCFs, samples.csv and snakemake.yaml into DIR
    pipeline_fixture.py compare DIR RESULTS.tsv
                                      run `yallhap batch` on the same inputs and compare

Run it with the package installed from the checkout (CI does; so does a
developer's venv), so the workflows are tested against the code being changed
rather than the pinned container or conda package. The classifier is called
through the `yallhap` on PATH, as the workflows call it.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))

from minitree import (  # noqa: E402
    MINITREE_DIR,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_vcf,
)

from yallhap.classifier import HaplogroupClassifier  # noqa: E402

TREE = MINITREE_DIR / "tree.json"
SNPS = MINITREE_DIR / "snps_grch38.csv"
# sample_id -> (haplogroup, or None for a sample with no calls)
SAMPLES = {"S1": "R-L21", "S2": "J-Y8975", "S3": "E-M2", "S4": None}
# The sheet row for S5 names the second sample of a two-sample VCF
MULTI = {"S5": "R-DF90"}


def prepare(out: Path) -> None:
    """Write the VCFs, the sample sheet (absolute paths) and the Snakemake config."""
    out.mkdir(parents=True, exist_ok=True)
    clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")
    alleles = site_alleles(clf)
    reference_dir = out / "reference"
    reference_dir.mkdir(exist_ok=True)

    def calls(group: str | None) -> dict:
        return true_calls(clf, group) if group else {}

    rows = []
    for name, group in {**SAMPLES, **MULTI}.items():
        # What batch reads: this sample alone, so it is each file's first sample
        alone = write_vcf(reference_dir / f"{name}.vcf.gz", alleles, {name: calls(group)})
        if name in MULTI:
            both = {"OTHER": calls("E-M2"), name: calls(group)}
            sheet_vcf, sample_name = write_vcf(out / "multi.vcf.gz", alleles, both), name
        else:
            sheet_vcf, sample_name = alone, ""
        rows.append({"sample_id": name, "vcf_path": str(sheet_vcf), "sample_name": sample_name})

    with open(out / "samples.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, ["sample_id", "vcf_path", "sample_name"])
        writer.writeheader()
        writer.writerows(rows)
    (out / "snakemake.yaml").write_text(
        f'samples: "{out / "samples.csv"}"\n'
        f'tree: "{TREE}"\n'
        f'snp_db: "{SNPS}"\n'
        f'outdir: "{out / "snakemake_results"}"\n'
    )


def compare(out: Path, results: Path) -> None:
    """Fail unless `results` has, per sample, the same row `yallhap batch` writes."""
    reference = [out / "reference" / f"{name}.vcf.gz" for name in {**SAMPLES, **MULTI}]
    batch_tsv = out / "batch.tsv"
    subprocess.run(
        ["yallhap", "batch", *map(str, reference), "-t", str(TREE), "-s", str(SNPS)]
        + ["-o", str(batch_tsv)],
        check=True,
    )

    def rows(path: Path) -> dict[str, dict[str, str]]:
        with open(path, newline="") as handle:
            return {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}

    expected, got = rows(batch_tsv), rows(results)
    if list(got) != list(expected):
        sys.exit(f"samples differ: {list(got)} != {list(expected)}")
    shared = [c for c in next(iter(got.values())) if c in next(iter(expected.values()))]
    bad = [
        f"{name}.{column}: {got[name][column]!r} != {expected[name][column]!r}"
        for name in expected
        for column in shared
        if got[name][column] != expected[name][column]
    ]
    if not shared or bad:
        sys.exit("merged TSV differs from yallhap batch:\n" + "\n".join(bad))
    print(f"{results}: {len(got)} samples, {len(shared)} columns, equal to yallhap batch")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("prepare").add_argument("dir", type=Path)
    compare_parser = sub.add_parser("compare")
    compare_parser.add_argument("dir", type=Path)
    compare_parser.add_argument("results", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.dir.resolve())
    else:
        compare(args.dir.resolve(), args.results)


if __name__ == "__main__":
    main()
