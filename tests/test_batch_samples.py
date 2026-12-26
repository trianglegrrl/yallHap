"""`yallhap batch` on a VCF's every sample, on BAMs, and on both among several workers."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import (
    MINITREE_DIR,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_bam,
    write_vcf,
)

from yallhap import batch_jobs, cli
from yallhap.batch_jobs import Job, plan
from yallhap.classifier import HaplogroupClassifier
from yallhap.report import call_row

TREE, DB38 = str(MINITREE_DIR / "tree.json"), str(MINITREE_DIR / "snps_grch38.csv")
MEN = {"A": "R-L21", "B": "E-M2", "C": "R-L21", "D": "E-M2", "E": "R-L21"}


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")


@pytest.fixture(scope="module")
def files(clf, tmp_path_factory) -> dict[str, Path]:
    tmp = tmp_path_factory.mktemp("batch")
    alleles = site_alleles(clf)
    calls = {name: true_calls(clf, target) for name, target in MEN.items()}
    return {
        "cohort": write_vcf(tmp / "cohort.vcf.gz", alleles, calls),
        "one": write_vcf(tmp / "one.vcf.gz", alleles, {"Z": calls["B"]}),
        "bam": write_bam(tmp / "s.bam", alleles, calls["A"], sample="BAM1"),
        "broken": _unindexed(tmp / "broken.vcf.gz", alleles, calls),
    }


def _unindexed(path: Path, alleles: dict, calls: dict) -> Path:
    write_vcf(path, alleles, calls)
    Path(f"{path}.tbi").unlink()
    return path


def _batch(tmp_path: Path, *args: object) -> tuple[int, list[dict[str, str]], str]:
    out = tmp_path / "out.tsv"
    argv = ["batch", *map(str, args), "-t", TREE, "-s", DB38, "-o", str(out)]
    result = CliRunner().invoke(cli.main, argv)
    rows = []
    if out.exists():
        rows = list(csv.DictReader(out.read_text().splitlines(), delimiter="\t"))
    return result.exit_code, rows, result.output


def test_without_the_flag_a_vcfs_first_sample_is_classified_and_the_rest_noted(files, tmp_path):
    code, rows, printed = _batch(tmp_path, files["cohort"], files["one"])

    assert code == 0, printed
    assert [(r["sample"], r["haplogroup"]) for r in rows] == [("A", "R-L21"), ("Z", "E-M2")]
    assert "cohort.vcf.gz has 5 samples and only the first, A, is classified" in printed
    assert "one.vcf.gz has" not in printed


@pytest.mark.parametrize("threads", [1, 3])
def test_all_samples_gives_a_row_each_in_the_files_order(files, tmp_path, threads, monkeypatch):
    monkeypatch.setattr(batch_jobs, "MIN_SAMPLES_PER_JOB", 2)

    code, rows, printed = _batch(
        tmp_path, files["cohort"], files["one"], "--all-samples", "--threads", threads
    )

    assert code == 0, printed
    assert [r["sample"] for r in rows] == [*MEN, "Z"]
    assert [r["haplogroup"] for r in rows] == [*MEN.values(), "E-M2"]
    assert [r["input"] for r in rows] == [str(files["cohort"])] * 5 + [str(files["one"])]
    assert "is classified" not in printed


def test_all_samples_rows_are_classifys(clf, files, tmp_path):
    _, rows, _ = _batch(tmp_path, files["cohort"], "--all-samples")

    for row in rows:
        expected = call_row(clf.classify(files["cohort"], row["sample"]))
        assert [row[c] for c in list(row)[2:-1]] == expected


@pytest.mark.parametrize("threads", [1, 2])
def test_a_bam_gets_a_row_beside_the_vcfs(files, tmp_path, threads):
    code, rows, printed = _batch(
        tmp_path, files["bam"], files["one"], files["bam"], "--threads", threads, "--min-depth", 1
    )

    assert code == 0, printed
    assert [(r["sample"], r["haplogroup"]) for r in rows] == [
        ("BAM1", "R-L21"),
        ("Z", "E-M2"),
        ("BAM1", "R-L21"),
    ]


def test_a_bams_pileup_options_are_passed_on(files, tmp_path):
    code, rows, _ = _batch(tmp_path, files["bam"], "--min-depth", 1, "--min-mapping-quality", 61)

    assert code == 0
    assert rows[0]["haplogroup"] == "NA"


@pytest.mark.parametrize("threads", [1, 3])
def test_a_file_that_fails_gets_one_row_and_the_others_their_calls(
    files, tmp_path, threads, monkeypatch
):
    monkeypatch.setattr(batch_jobs, "MIN_SAMPLES_PER_JOB", 2)

    code, rows, printed = _batch(
        tmp_path, files["broken"], files["cohort"], "--all-samples", "--threads", threads
    )

    assert code == 1
    assert [r["status"] for r in rows] == ["error", *["ok"] * 5]
    assert "has no index" in rows[0]["error"] and rows[0]["sample"] == ""
    assert "1 of 2 files failed" in printed


class TestPlan:
    PATHS = [Path("a.vcf.gz"), Path("b.bam"), Path("c.vcf.gz")]
    NAMES = [[f"s{i}" for i in range(100)], None, ["only"]]

    def test_first_samples_are_one_job_a_file(self):
        jobs = plan(self.PATHS, self.NAMES, False, 8, 20, 20)

        assert [(j.path, j.samples, j.file) for j in jobs] == [
            (self.PATHS[0], None, 0),
            (self.PATHS[1], None, 1),
            (self.PATHS[2], None, 2),
        ]

    def test_all_samples_are_shared_among_the_workers_in_order(self):
        jobs = plan(self.PATHS, self.NAMES, True, 3, 13, 7)

        own = [j for j in jobs if j.file == 0]
        assert [len(j.samples) for j in own] == [34, 34, 32]
        assert [s for j in own for s in j.samples] == self.NAMES[0]
        assert [(j.path, j.samples) for j in jobs[3:]] == [
            (self.PATHS[1], None),
            (self.PATHS[2], ("only",)),
        ]
        assert {(j.min_base_quality, j.min_mapping_quality) for j in jobs} == {(13, 7)}

    def test_a_job_is_never_fewer_samples_than_a_second_read_is_worth(self):
        jobs = plan(self.PATHS[:1], self.NAMES[:1], True, 40, 20, 20)

        assert [len(j.samples) for j in jobs] == [25, 25, 25, 25]

    def test_a_job_can_cross_to_a_worker(self):
        import pickle

        job = Job(Path("a.vcf.gz"), ("x", "y"), 20, 20, 3)
        assert pickle.loads(pickle.dumps(job)) == job
