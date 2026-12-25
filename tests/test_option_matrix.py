"""
One option matrix across every entry point (task K2).

For each engine option, one sample where the option changes the call, and the
same answer from every way in: `classify` JSON and TSV, `batch` (one and two
workers), `yallhap.classify()`, a `HaplogroupClassifier` built with the CLI's
configuration, and `classify_batch`; for a BAM, `classify` and the API only
(`batch` reads VCFs). The expected answer is the class run with the CLI's
configuration; each case also asserts that dropping the option gives a different
answer, so an entry point that ignores the option cannot agree with it by accident.
"""

from __future__ import annotations

import csv
import json
import random
from pathlib import Path
from typing import Any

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

import yallhap
from yallhap import cli, report
from yallhap.classifier import HaplogroupClassifier
from yallhap.contamination import ContaminationResult, estimate_contamination

TREE = MINITREE_DIR / "tree.json"
DB = MINITREE_DIR / "snps_grch38.csv"

# CLI flag for each option; the API and the class spell prior and ancient differently
FLAGS = {
    "estimate_contamination": "--estimate-contamination",
    "ancient": "--ancient",
    "transversions_only": "--transversions-only",
    "damage_rescale": "--damage-rescale",
    "bayesian": "--bayesian",
    "prior": "--prior",
    "error_rate": "--error-rate",
    "damage_rate": "--damage-rate",
    "min_quality": "--min-quality",
    "min_depth": "--min-depth",
    "branch_p_value": "--branch-p-value",
    "branch_error_rate": "--branch-error-rate",
    "min_path_derived": "--min-path-derived",
    "min_posterior": "--min-posterior",
}
BOOLEAN = {"estimate_contamination", "ancient", "transversions_only", "bayesian"}
# The extra keys `classify` writes beside the call
CLI_ONLY = ("branch_p_value", "branch_error_rate", "min_path_derived", "min_posterior")

Opts = dict[str, Any]


def _cli_args(opts: Opts) -> list[str]:
    args: list[str] = []
    for key, value in opts.items():
        if key in BOOLEAN:
            args += [FLAGS[key]] if value else []
        else:
            args += [FLAGS[key], str(value)]
    return args


def _config(opts: Opts) -> Opts:
    """The classifier arguments `yallhap classify` builds from these options."""
    ancient = opts.get("ancient", False)
    return {
        "min_depth": opts.get("min_depth", 1 if ancient else None),
        "min_quality": opts.get("min_quality", 0 if ancient else None),
        "ancient_mode": ancient,
        "transversions_only": opts.get("transversions_only", False),
        "damage_rescale": opts.get("damage_rescale", "none"),
        "bayesian": opts.get("bayesian", False),
        "prior_type": opts.get("prior", "uniform"),
        "error_rate": opts.get("error_rate", 0.001),
        "damage_rate": opts.get("damage_rate", 0.1),
        "branch_p_value": opts.get("branch_p_value", 0.001),
        "branch_error_rate": opts.get("branch_error_rate", 0.05),
        "min_path_derived": opts.get(
            "min_path_derived",
            yallhap.classifier.default_min_path_derived(opts.get("bayesian", False)),
        ),
        "min_posterior": opts.get("min_posterior", 0.7),
    }


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


@pytest.fixture(scope="module")
def base(tree, snp_db) -> HaplogroupClassifier:
    return HaplogroupClassifier(tree, snp_db, reference="grch38")


def _expected(tree, snp_db, opts: Opts) -> HaplogroupClassifier:
    return HaplogroupClassifier(tree, snp_db, reference="grch38", **_config(opts))


@pytest.fixture(scope="module")
def inputs(tmp_path_factory, base) -> dict[str, Path]:
    """VCFs and BAMs, each shaped so some option changes what is called."""
    out = tmp_path_factory.mktemp("matrix")
    alleles = site_alleles(base)
    l21 = true_calls(base, "R-L21")
    both = {"S1": l21, "S2": true_calls(base, "E-M2")}

    # R-L21 with one ancestral call on its path: only a threshold of 1 rejects it
    flipped = dict(l21)
    on_path = sorted(pos for pos, _ in base.lineage_sites("R-L21"))
    flipped[on_path[len(on_path) // 2]] = 0
    # a few derived calls survive among no-calls: the prior and the floor matter
    rng = random.Random(7)
    sparse = {pos: (call if rng.random() < 0.12 else None) for pos, call in l21.items()}

    def vcf(name: str, samples: dict, **kwargs: Any) -> Path:
        return write_vcf(out / f"{name}.vcf.gz", alleles, samples, **kwargs)

    files = {
        "hq": vcf("hq", both),
        "lowgq": vcf("lowgq", both, quality=25),
        "lowdp": vcf("lowdp", both, depth=5),
        "contam": vcf("contam", both, contamination=0.1),
        "flipped": vcf("flipped", {"S1": flipped, "S2": both["S2"]}),
        "sparse": vcf("sparse", {"S1": sparse, "S2": both["S2"]}),
    }
    bams = {
        "bam_hq": write_bam(out / "hq.bam", alleles, l21, depth=12),
        "bam_lowdp": write_bam(out / "lowdp.bam", alleles, l21, depth=5),
        "bam_contam": write_bam(out / "contam.bam", alleles, l21, depth=20, contamination=0.1),
        "bam_flipped": write_bam(out / "flipped.bam", alleles, flipped, depth=12),
        "bam_sparse": write_bam(out / "sparse.bam", alleles, sparse, depth=12),
    }
    return {**files, **bams}


# (id, input, options under test, options of the answer it must differ from)
# Each option is set to a value that changes the call on that input.
VCF_CASES = [
    # contaminated reads stop the damage-like calls from counting (H1b), so --ancient
    # sets them aside
    ("ancient", "contam", {"ancient": True}, {}),
    ("transversions-only", "hq", {"transversions_only": True}, {}),
    ("damage-rescale", "lowgq", {"damage_rescale": "moderate"}, {}),
    ("bayesian", "hq", {"bayesian": True}, {}),
    ("prior", "sparse", {"bayesian": True, "prior": "edge-length"}, {"bayesian": True}),
    ("error-rate", "contam", {"bayesian": True, "error_rate": 0.2}, {"bayesian": True}),
    (
        "damage-rate",
        "contam",
        {"bayesian": True, "ancient": True, "damage_rate": 0.4},
        {"bayesian": True, "ancient": True},
    ),
    ("min-quality", "lowgq", {"min_quality": 30}, {}),
    ("min-depth", "lowdp", {"min_depth": 3}, {"min_depth": 10}),
    # above the input's depth 5, so the call is lost; a `batch` that dropped the option
    # would fall back to the class's own default and still call the sample
    ("min-depth-above", "lowdp", {"min_depth": 6}, {"min_depth": 1}),
    ("branch-p-value", "flipped", {"ancient": True, "branch_p_value": 1.0}, {"ancient": True}),
    # a rate so low that the one flipped call is improbable on its branch
    (
        "branch-error-rate",
        "flipped",
        {"ancient": True, "branch_error_rate": 1e-9},
        {"ancient": True},
    ),
    ("min-path-derived", "hq", {"min_path_derived": 500}, {}),
    ("min-posterior", "hq", {"bayesian": True, "min_posterior": 1.0}, {"bayesian": True}),
]
BAM_CASES = [
    ("ancient", "bam_contam", {"ancient": True}, {}),
    ("transversions-only", "bam_hq", {"transversions_only": True}, {}),
    ("bayesian", "bam_hq", {"bayesian": True}, {}),
    ("prior", "bam_sparse", {"bayesian": True, "prior": "edge-length"}, {"bayesian": True}),
    ("error-rate", "bam_contam", {"bayesian": True, "error_rate": 0.2}, {"bayesian": True}),
    (
        "damage-rate",
        "bam_contam",
        {"bayesian": True, "ancient": True, "damage_rate": 0.4},
        {"bayesian": True, "ancient": True},
    ),
    ("min-depth", "bam_lowdp", {"min_depth": 3}, {}),
    ("branch-p-value", "bam_flipped", {"ancient": True, "branch_p_value": 1.0}, {"ancient": True}),
    ("min-path-derived", "bam_hq", {"min_path_derived": 500}, {}),
    ("min-posterior", "bam_hq", {"bayesian": True, "min_posterior": 1.0}, {"bayesian": True}),
]


def _run(args: list[str]) -> Any:
    result = CliRunner().invoke(cli.main, args)
    assert result.exit_code in (0, 1), result.output
    return result


def _classify_json(path: Path, opts: Opts) -> dict:
    args = ["classify", str(path), "-t", str(TREE), "-s", str(DB), *_cli_args(opts)]
    return json.loads(_run(args).stdout)


def _classify_tsv(path: Path, opts: Opts) -> dict[str, str]:
    args = ["classify", str(path), "-t", str(TREE), "-s", str(DB), "--format", "tsv"]
    lines = _run(args + _cli_args(opts)).stdout.splitlines()
    return dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))


def _api(path: Path, opts: Opts) -> dict:
    return yallhap.classify(path, TREE, DB, **opts).to_dict()


def _row(call) -> dict[str, str]:
    return dict(zip(report.CALL_COLUMNS, report.call_row(call), strict=True))


def _check_json(js: dict, opts: Opts, want: dict) -> None:
    config = _config(opts)
    for key in CLI_ONLY:
        assert js.pop(key) == config[key]
    assert js == want


@pytest.mark.parametrize(
    ("key", "opts", "without"), [pytest.param(*c[1:], id=c[0]) for c in VCF_CASES]
)
class TestVcf:
    def test_every_entry_point_agrees(self, tree, snp_db, inputs, tmp_path, key, opts, without):
        vcf = inputs[key]
        clf = _expected(tree, snp_db, opts)
        want_call = clf.classify(vcf)
        want = want_call.to_dict()
        row = _row(want_call)

        # the option changes the answer (so an entry point that drops it disagrees)
        assert _expected(tree, snp_db, without).classify(vcf).to_dict() != want

        _check_json(_classify_json(vcf, opts), opts, want)
        tsv = _classify_tsv(vcf, opts)
        assert {k: tsv[k] for k in row} == row
        if clf.bayesian:
            assert tsv["posterior"] == f"{want['posterior']:.4f}"
        assert _api(vcf, opts) == want
        assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S2"])] == [
            want,
            clf.classify(vcf, "S2").to_dict(),
        ]
        # two files so that two workers really start
        for threads in ("1", "2"):
            out = tmp_path / f"batch{threads}.tsv"
            args = ["batch", str(vcf), str(vcf), "-t", str(TREE), "-s", str(DB), "-o", str(out)]
            _run(args + ["--threads", threads, *_cli_args(opts)])
            with out.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            assert [{k: r[k] for k in row} for r in rows] == [row, row]


@pytest.mark.parametrize(
    ("key", "opts", "without"), [pytest.param(*c[1:], id=c[0]) for c in BAM_CASES]
)
def test_bam_entry_points_agree(tree, snp_db, inputs, key, opts, without):
    bam = inputs[key]
    clf = _expected(tree, snp_db, opts)
    want = clf.classify_from_bam(bam).to_dict()

    assert _expected(tree, snp_db, without).classify_from_bam(bam).to_dict() != want

    _check_json(_classify_json(bam, opts), opts, want)
    assert _api(bam, opts) == want


# --estimate-contamination is a `classify` option: batch has none, and the API returns the call only
CONTAMINATION_CASES = [
    ("plain", {}, {}),
    ("error-rate", {"error_rate": 0.05}, {}),
    ("transversions-only", {"transversions_only": True}, {}),
    ("min-depth", {"min_depth": 31}, {}),
]
CONTAMINATION_KEYS = [
    "contamination_rate",
    "contamination_ci_low",
    "contamination_ci_high",
    "contamination_sites",
    "contamination_reads",
]


def _library_estimate(tree, snp_db, path: Path, opts: Opts):
    clf = _expected(tree, snp_db, opts)
    bam = path.suffix == ".bam"
    call = clf.classify_from_bam(path) if bam else clf.classify(path)
    if call.haplogroup == "NA":  # nothing called, so nothing to estimate from
        return call, ContaminationResult(None, None, None, 0, 0)
    variants = clf.read_bam_variants(path)[0] if bam else clf._read_vcf_variants(path)[0]
    estimate = estimate_contamination(
        variants,
        clf.lineage_sites(call.haplogroup),
        error_rate=clf.error_rate,
        min_depth=clf.min_depth if bam else clf._paired_min_depth,
        transversions_only=clf.transversions_only,
    )
    return call, estimate


@pytest.mark.parametrize("opts", [pytest.param(c[1], id=c[0]) for c in CONTAMINATION_CASES])
@pytest.mark.parametrize("key", ["contam", "bam_contam"])
def test_contamination_estimate_matches_the_library(tree, snp_db, inputs, key, opts):
    path = inputs[key]
    call, estimate = _library_estimate(tree, snp_db, path, opts)
    if opts:  # the option changes the estimate, so a CLI that drops it disagrees
        assert _library_estimate(tree, snp_db, path, {})[1] != estimate

    js = _classify_json(path, {**opts, "estimate_contamination": True})
    tsv = _classify_tsv(path, {**opts, "estimate_contamination": True})

    assert {k: js[k] for k in CONTAMINATION_KEYS} == dict(
        zip(
            CONTAMINATION_KEYS,
            [estimate.rate, estimate.ci_low, estimate.ci_high, estimate.n_sites, estimate.n_reads],
            strict=True,
        )
    )
    assert {k: tsv[k] for k in CONTAMINATION_KEYS} == {
        k: report.tsv_value(js[k]) for k in CONTAMINATION_KEYS
    }
    # without the flag the estimate is absent, and a called sample's estimate is a number
    assert (estimate.rate is None) == (call.haplogroup == "NA")
    assert "contamination_rate" not in _classify_json(path, opts)


def test_batch_has_no_contamination_option(inputs, tmp_path):
    args = ["batch", str(inputs["contam"]), "-t", str(TREE), "-s", str(DB)]
    result = CliRunner().invoke(
        cli.main, [*args, "-o", str(tmp_path / "o.tsv"), "--estimate-contamination"]
    )

    assert result.exit_code == 2


@pytest.mark.parametrize("opts", [{"min_quality": 90}, {"damage_rescale": "aggressive"}], ids=str)
def test_bam_ignores_genotype_quality_options(tree, snp_db, inputs, opts):
    # a pileup has no GQ: the options are no-ops for a BAM, in the CLI and the API alike
    bam = inputs["bam_hq"]
    want = _expected(tree, snp_db, {}).classify_from_bam(bam).to_dict()

    assert _expected(tree, snp_db, opts).classify_from_bam(bam).to_dict() == want
    _check_json(_classify_json(bam, opts), opts, want)
    assert _api(bam, opts) == want
