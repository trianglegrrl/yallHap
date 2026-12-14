"""scripts/downsample_agreement.py on the minitree (task C5): agreement with the full-coverage call."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupClassifier

SCRIPT = Path(__file__).parent.parent / "scripts" / "downsample_agreement.py"
spec = importlib.util.spec_from_file_location("downsample_agreement", SCRIPT)
assert spec is not None and spec.loader is not None
da = importlib.util.module_from_spec(spec)
spec.loader.exec_module(da)

TREE = str(MINITREE_DIR / "tree.json")
SNPS = str(MINITREE_DIR / "snps_grch38.csv")
TARGETS = ["R-L21", "E-M2", "I-FTB22815"]


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")


@pytest.fixture(scope="module")
def cohort(clf, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Three men with every tree site called, and a woman with none."""
    samples = {t: true_calls(clf, t) for t in TARGETS}
    samples["WOMAN"] = {}
    out = tmp_path_factory.mktemp("cohort") / "cohort.vcf.gz"
    return write_vcf(out, site_alleles(clf), samples)


@pytest.fixture(scope="module")
def men_vcf(clf, tmp_path_factory: pytest.TempPathFactory) -> Path:
    out = tmp_path_factory.mktemp("men") / "men.vcf.gz"
    return write_vcf(out, site_alleles(clf), {t: true_calls(clf, t) for t in TARGETS})


def test_an_unreleased_version_is_named_by_its_development_line() -> None:
    line = da._version_line({"yallhap_version": "2.1.0", "commit": "21a178b8e1bf4914"})
    assert "2.2.0 development line" in line and "Decision 15" in line
    assert da._version_line({"yallhap_version": "2.2.0", "commit": "abc"}).startswith(
        "yallHap 2.2.0 at `abc`"
    )


def test_the_measure_is_named_agreement_not_accuracy() -> None:
    doc = da.__doc__
    assert "agreement with the man's own full-coverage call" in doc
    assert "not accuracy against an independent truth" in doc


def test_select_men_keeps_the_men_and_records_the_threshold(cohort, tmp_path: Path) -> None:
    out, summary = tmp_path / "men.txt", tmp_path / "men.json"
    result = CliRunner().invoke(
        da.cli, ["select-men", "--vcf", str(cohort), "--out", str(out), "--summary", str(summary)]
    )
    assert result.exit_code == 0, result.output
    assert out.read_text().split() == TARGETS
    record = json.loads(summary.read_text())
    assert (record["threshold"], record["men"], record["not_men"]) == (0.5, 3, 1)
    assert record["called_fraction_histogram"]["0.0-0.1"] == 1
    assert record["called_fraction_histogram"]["0.9-1.0"] == 3


def test_tree_sites_are_the_classifiers_sites(clf, tmp_path: Path) -> None:
    out = tmp_path / "sites.tsv"
    result = CliRunner().invoke(
        da.cli, ["tree-sites", "--tree", TREE, "--snps", SNPS, "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    lines = out.read_text().splitlines()
    assert [int(line.split("\t")[1]) for line in lines] == sorted(clf._sites_at_pos)
    assert all(line.startswith("chrY\t") for line in lines)


def _chain(path: Path, offset: int) -> Path:
    """A chain moving chrY 1,000-2,000,000 (0-based) by `offset`."""
    size = 2_000_000 - 1_000
    path.write_text(
        f"chain 1000 chrY 57227415 + 1000 2000000 chrY 57227415 + {1000 + offset} "
        f"{2000000 + offset} 1\n{size}\n\n"
    )
    return path


def test_lift_1240k_counts_what_lifts_and_lands_on_tree_sites(tmp_path: Path) -> None:
    snp = tmp_path / "x.snp"
    snp.write_text(
        "rs1 24 0.0 5000 A G\n"  # lifts to 5,100
        "rs2 Y 0.0 6000 C T\n"  # lifts to 6,100
        "rs3 24 0.0 3000000 A C\n"  # outside the chain
        "rs4 1 0.0 5000 A G\n"  # not chrY
    )
    lifted, counts = da.lift_1240k(snp, _chain(tmp_path / "c.chain", 100), {5100, 7000})
    assert lifted == [5100, 6100]
    assert counts["chrY_sites"] == 3
    assert (counts["lifted"], counts["unmapped"], counts["on_tree_sites"]) == (2, 1, 1)


def test_lift_1240k_at_the_edges_of_a_chain_block(tmp_path: Path) -> None:
    """The block covers 1-based 1,001 to 2,000,000: both ends lift, one past either doesn't."""
    snp = tmp_path / "edges.snp"
    snp.write_text(
        "first 24 0.0 1001 A G\n"
        "last 24 0.0 2000000 A G\n"
        "before 24 0.0 1000 A G\n"
        "after 24 0.0 2000001 A G\n"
    )
    lifted, counts = da.lift_1240k(snp, _chain(tmp_path / "c.chain", 100), set())
    assert lifted == [1101, 2000100]
    assert (counts["lifted"], counts["unmapped"]) == (2, 2)


class TestArms:
    def _variants(self, clf):
        from yallhap.vcf import Variant

        return {
            p: Variant(chrom="chrY", position=p, ref="A", alt=("G",), genotype=0)
            for p in sorted(clf._sites_at_pos)[:50]
        }

    def test_draws_are_seeded_by_man_count_and_replicate(self, clf) -> None:
        variants = self._variants(clf)
        first = list(da.arms(variants, "S1", 7, set(), counts=[10], replicates=2))
        again = list(da.arms(variants, "S1", 7, set(), counts=[10], replicates=2))
        assert [sorted(s) for _, _, s in first] == [sorted(s) for _, _, s in again]
        (_, _, r1), (_, _, r2), _ = first
        assert len(r1) == len(r2) == 10 and sorted(r1) != sorted(r2)
        other_man = list(da.arms(variants, "S2", 7, set(), counts=[10], replicates=1))
        assert sorted(other_man[0][2]) != sorted(r1)

    def test_a_man_with_too_few_sites_has_no_draw(self, clf) -> None:
        variants = self._variants(clf)
        drawn = list(da.arms(variants, "S1", 7, set(), counts=[50, 100], replicates=1))
        assert [(arm, s) for arm, _, s in drawn[:2]] == [("50", None), ("100", None)]

    def test_the_1240k_arm_is_the_mans_calls_at_those_sites(self, clf) -> None:
        variants = self._variants(clf)
        chosen = set(sorted(variants)[:5])
        *_, (arm, replicate, subset) = da.arms(variants, "S1", 7, chosen, counts=[10])
        assert (arm, replicate, set(subset)) == (da.ARM_1240K, 1, chosen)


def test_judge_scores_each_relation() -> None:
    tree = load_tree()
    assert da.judge(tree, "R-L21", "R-L21") == {
        "exact": True, "same_major_clade": True, "on_lineage": True,
        "above_major_clade": False, "off_lineage": False,
        "off_lineage_in_major_clade": False, "no_call": False,
    }  # fmt: skip
    above = da.judge(tree, "R-L21", "P")
    assert (above["on_lineage"], above["same_major_clade"], above["above_major_clade"]) == (
        True,
        False,
        True,
    )
    sister = da.judge(tree, "R-L21", "R-U106")
    assert (sister["off_lineage"], sister["off_lineage_in_major_clade"]) == (True, True)
    ancestor = da.judge(tree, "R-L21", "R")
    assert (ancestor["exact"], ancestor["same_major_clade"], ancestor["on_lineage"]) == (
        False,
        True,
        True,
    )
    off = da.judge(tree, "R-L21", "E-M2")
    assert (off["off_lineage"], off["same_major_clade"]) == (True, False)
    assert not off["off_lineage_in_major_clade"]
    assert da.judge(tree, "R-L21", "NA")["no_call"]


def test_the_full_coverage_truth_is_classifys_call(clf, men_vcf) -> None:
    classifiers = da._classifiers(load_tree(), load_snp_db("grch38"))
    rows = da.classify_men(classifiers, men_vcf, TARGETS, 1, set(), counts=[5], replicates=2)
    full = {(r["sample"], r["engine"]): r["truth"] for r in rows if r["arm"] == "full"}
    for target in TARGETS:
        assert full[(target, "heuristic")] == clf.classify(men_vcf, target).haplogroup == target
    per_man = [r for r in rows if r["sample"] == "R-L21" and r["engine"] == "bayesian"]
    assert [(r["arm"], r["replicate"]) for r in per_man] == [
        ("full", 1), ("5", 1), ("5", 2), (da.ARM_1240K, 1),
    ]  # fmt: skip
    assert per_man[1]["sites"] == 5


def test_run_writes_the_summary_calls_and_a_table_that_checks(men_vcf, tmp_path: Path) -> None:
    sites = tmp_path / "1240k.txt"
    sites.write_text("".join(f"{p}\n" for p in sorted(site_alleles_positions())[:20]))
    out = tmp_path / "out"
    args = ["run", "--vcf", str(men_vcf), "--tree", TREE, "--snps", SNPS]
    result = CliRunner().invoke(
        da.cli, [*args, "--sites-1240k", str(sites), "--seed", "3", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    summary = json.loads((out / "summary.json").read_text())
    assert summary["measure"].startswith("agreement of a down-sampled call")
    assert summary["seed"] == 3 and summary["men"] == 3
    ten = summary["results"]["heuristic"]["10"]
    assert ten["men"] == 3 and ten["trials"] == 9
    assert 0 <= ten["exact"]["low"] <= ten["exact"]["value"] <= ten["exact"]["high"] <= 1
    # The minitree has 2,197 sites, so every man has enough for 1,000
    thousand = summary["results"]["heuristic"]["1000"]
    assert (thousand["too_few_sites"], thousand["trials"]) == (0, 9)
    header = (out / "calls.tsv").read_text().splitlines()[0]
    assert header == "sample\tengine\tarm\treplicate\tsites\ttruth\tcall"

    doc = tmp_path / "doc.md"
    doc.write_text(f"Intro\n{da.TABLE_START}\nold\n{da.TABLE_END}\nEnd\n")
    table = ["table", "--summary", str(out / "summary.json"), "--doc", str(doc)]
    assert CliRunner().invoke(da.cli, [*table, "--check"]).exit_code != 0
    assert CliRunner().invoke(da.cli, table).exit_code == 0
    assert CliRunner().invoke(da.cli, [*table, "--check"]).exit_code == 0
    text = doc.read_text()
    assert "| heuristic | 10 | 3 |" in text
    assert "| Exact | Same major clade | On lineage, above the major clade | Off-lineage |" in text
    assert "count under both Same major clade and Off-lineage" in text

    # Each row's columns, with the overlap counted once, add up to every draw
    for by_arm in summary["results"].values():
        for r in by_arm.values():
            parts = ["same_major_clade", "above_major_clade", "off_lineage", "no_call"]
            total = sum(r[m]["value"] for m in parts) - r["off_lineage_in_major_clade"]["value"]
            assert total == pytest.approx(1.0)

    # Rescoring calls.tsv gives the same results and records the tree
    rescored = CliRunner().invoke(
        da.cli,
        ["rescore", "--calls", str(out / "calls.tsv"), "--tree", TREE]
        + ["--summary", str(out / "summary.json")],
    )
    assert rescored.exit_code == 0, rescored.output
    again = json.loads((out / "summary.json").read_text())
    assert again["results"] == summary["results"]
    assert again["tree"]["sha256"] == summary["tree"]["sha256"] == load_tree().sha256


def site_alleles_positions() -> set[int]:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    return set(site_alleles(clf))


def test_the_committed_page_is_generated_from_the_committed_results() -> None:
    repo = SCRIPT.parent.parent
    summary = repo / "results" / "downsample_agreement" / "summary.json"
    if not summary.exists():
        pytest.skip("no results/ (running from the sdist)")
    doc = repo / "docs" / "validation" / "downsample_agreement.md"
    result = CliRunner().invoke(
        da.cli, ["table", "--summary", str(summary), "--doc", str(doc), "--check"]
    )
    assert result.exit_code == 0, result.output
    assert json.loads(summary.read_text())["measure"].endswith(
        "not accuracy against an independent truth"
    )
