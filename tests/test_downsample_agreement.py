"""scripts/downsample_agreement.py on the minitree (task C5): agreement with the full-coverage call."""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.checksum import file_sha256
from yallhap.classifier import HaplogroupClassifier
from yallhap.heuristic import WALK_MIN_SUBTREE_DERIVED
from yallhap.tree import Tree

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
    # The run records the tree and the SNP database it used
    assert summary["tree"] == {
        "release": load_tree().release,
        "sha256": load_tree().sha256,
        "recorded_by": "run",
    }
    assert summary["snp_database"] == {
        "file": "snps_grch38.csv",
        "sha256": file_sha256(Path(SNPS)),
        "downloaded": None,
        "recorded_by": "run",
    }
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
    assert f"- SNP database: `snps_grch38.csv`, sha256 `{file_sha256(Path(SNPS))}`." in text
    assert "inferred" not in text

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
    assert again["tree"] == summary["tree"]  # the run's record is kept


def _run_summary(men_vcf: Path, tmp_path: Path) -> Path:
    sites = tmp_path / "1240k.txt"
    sites.write_text("".join(f"{p}\n" for p in sorted(site_alleles_positions())[:20]))
    out = tmp_path / "out"
    args = ["run", "--vcf", str(men_vcf), "--tree", TREE, "--snps", SNPS, "--seed", "3"]
    result = CliRunner().invoke(da.cli, [*args, "--sites-1240k", str(sites), "--out", str(out)])
    assert result.exit_code == 0, result.output
    return out


def _rescore(out: Path) -> object:
    return CliRunner().invoke(
        da.cli,
        ["rescore", "--calls", str(out / "calls.tsv"), "--tree", TREE]
        + ["--summary", str(out / "summary.json")],
    )


def _as_a_run_that_recorded_neither(out: Path) -> dict:
    """The summary as 21a178b's run wrote it: no tree, no SNP database, the old measures."""
    path = out / "summary.json"
    summary = json.loads(path.read_text())
    del summary["tree"], summary["snp_database"]
    for by_arm in summary["results"].values():
        for r in by_arm.values():
            del r["above_major_clade"], r["off_lineage_in_major_clade"]
    path.write_text(json.dumps(summary))
    return summary


def test_rescore_marks_a_tree_it_inferred(men_vcf, tmp_path: Path) -> None:
    out = _run_summary(men_vcf, tmp_path)
    _as_a_run_that_recorded_neither(out)

    result = _rescore(out)

    assert result.exit_code == 0, result.output
    tree = json.loads((out / "summary.json").read_text())["tree"]
    assert tree["recorded_by"] == "rescore"
    assert (tree["release"], tree["sha256"]) == (load_tree().release, load_tree().sha256)
    # 2 engines x 6 arms x 5 earlier measures, each a value and its two bounds
    assert tree["reason"] == (
        "every call is a node of it, and all 180 earlier values (60 measures with their "
        "intervals) reproduce"
    )
    doc = tmp_path / "doc.md"
    doc.write_text(f"{da.TABLE_START}\n{da.TABLE_END}\n")
    table = ["table", "--summary", str(out / "summary.json"), "--doc", str(doc)]
    assert CliRunner().invoke(da.cli, table).exit_code == 0
    text = doc.read_text()
    assert f"inferred when re-scored, not recorded by the run: {tree['reason']}." in text
    assert "- SNP database: not recorded by the run." in text

    # Re-scoring again keeps the inferred tree, and its reason, as it was
    assert _rescore(out).exit_code == 0
    assert json.loads((out / "summary.json").read_text())["tree"] == tree


def test_rescore_refuses_a_tree_under_which_an_earlier_value_changes(
    men_vcf, tmp_path: Path
) -> None:
    out = _run_summary(men_vcf, tmp_path)
    summary = _as_a_run_that_recorded_neither(out)
    summary["results"]["heuristic"]["10"]["no_call"]["value"] += 0.01
    (out / "summary.json").write_text(json.dumps(summary))

    result = _rescore(out)

    assert result.exit_code != 0
    assert "1 earlier value changes" in result.output


@pytest.mark.parametrize(
    "entry", ["men", "trials", "too_few_sites", "truth_no_call", "median_sites"]
)
def test_rescore_refuses_a_tree_under_which_an_arms_count_changes(
    men_vcf, tmp_path: Path, entry: str
) -> None:
    out = _run_summary(men_vcf, tmp_path)
    summary = _as_a_run_that_recorded_neither(out)
    arm = summary["results"]["bayesian"][da.ARM_1240K if entry == "median_sites" else "10"]
    arm[entry] = (arm[entry] or 0) + 1
    (out / "summary.json").write_text(json.dumps(summary))

    result = _rescore(out)

    assert result.exit_code != 0
    assert "1 earlier value changes" in result.output


def _above(above: dict[str, float]) -> dict:
    return {arm: {"above_major_clade": {"value": v}} for arm, v in above.items()}


def test_the_backbone_note_lists_arms_that_are_not_contiguous() -> None:
    summary = {
        "results": {
            "heuristic": _above({"10": 0.2, "30": 0.0, "100": 0.3, "300": 0.0, "1000": 0.5}),
            "bayesian": _above({"10": 0.2, "30": 0.05, "100": 0.3, "300": 0.0, "1000": 0.0}),
        }
    }
    note = da.backbone_note(summary)
    assert note.startswith("At 10, 100 and 1,000 sites the heuristic often stops")
    assert "stops above the major clade at 10 and 100 sites (up to 30.0% at 100)" in note


def test_the_backbone_note_drops_the_heuristic_sentence_when_it_rarely_stops() -> None:
    summary = {
        "results": {
            "heuristic": _above({"10": 0.0, "100": 0.05, "1000": 0.0}),
            "bayesian": _above({"10": 0.2, "100": 0.3, "1000": 0.01}),
        }
    }
    assert da.backbone_note(summary) == (
        "The Bayesian engine stops above the major clade at 10 to 100 sites (up to 30.0% at "
        "100), for lack of evidence, but by 1,000 sites only 1.0% of its calls do."
    )


def test_the_backbone_note_is_empty_when_neither_engine_often_stops() -> None:
    quiet = _above({"10": 0.0, "100": 0.05, "1000": 0.0})
    summary = {"results": {"heuristic": quiet, "bayesian": quiet}}
    assert da.backbone_note(summary) == ""


def test_the_backbone_note_is_generated_from_the_results() -> None:
    summary = {
        "results": {
            "heuristic": _above({"10": 0.0, "100": 0.077, "300": 0.453, "1000": 0.634}),
            "bayesian": _above({"10": 0.112, "100": 0.482, "300": 0.29, "1000": 0.023}),
        }
    }
    note = da.backbone_note(summary)
    assert note == (
        "At 300 to 1,000 sites the heuristic often stops on the backbone. From "
        "the branch its tiers choose, it walks down (G11) into a child only when exactly one "
        "child's subtree holds 2 or more derived calls (`WALK_MIN_SUBTREE_DERIVED` in "
        "`src/yallhap/heuristic.py`), and stops where none does or more than one does. "
        "The Bayesian engine also stops above the major clade at 10 to 300 sites (up to "
        "48.2% at 100), for lack of evidence, but by 1,000 sites only 2.3% of its calls do."
    )


def test_the_backbone_note_states_the_walks_threshold_from_the_heuristic() -> None:
    summary = {"results": {"heuristic": _above({"300": 0.3}), "bayesian": _above({"300": 0.0})}}
    assert f"holds {WALK_MIN_SUBTREE_DERIVED} or more derived calls" in da.backbone_note(summary)
    assert "shuts out" not in da.backbone_note(summary)  # what G11 removed


def test_the_job_pins_its_reference_bundle() -> None:
    job = (SCRIPT.parent / "downsample_agreement.sh").read_text()
    assert "BUNDLE=${BUNDLE:-2026.10}" in job
    assert 'yallhap download --bundle "$BUNDLE" --data-dir data' in job
    assert '--provenance "$bundle"' in job


def test_the_job_can_use_an_existing_data_directory_instead() -> None:
    """V4: the private copy of YBrowse's 2026-12-14 files, which no bundle download can give."""
    job = (SCRIPT.parent / "downsample_agreement.sh").read_text()
    assert 'if [ -n "${DATA:-}" ]; then' in job
    # BUNDLE.json is provenance only when the data directory has one
    assert 'bundle=data/BUNDLE.json; [ -f "$bundle" ] || bundle=' in job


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


def _bundle(tree: str, snps: str) -> dict:
    files = {"yfull_tree.json": {"sha256": tree}, "ybrowse_snps_grch38.csv": {"sha256": snps}}
    return {"bundle": "2026.10", "files": files}


def test_the_page_names_a_recorded_bundle_tree_and_snp_database() -> None:
    summary = {
        "provenance": {"BUNDLE": _bundle(tree="ab", snps="cd")},
        "tree": {"release": "14.06.0", "sha256": "ab", "recorded_by": "run"},
        "snp_database": {"file": "ybrowse_snps_grch38.csv", "sha256": "cd", "recorded_by": "run"},
    }
    assert da._reference_lines(summary) == [
        "- Reference bundle 2026.10.",
        "- Tree: YFull 14.06.0, sha256 `ab`.",
        "- SNP database: `ybrowse_snps_grch38.csv`, sha256 `cd`.",
    ]


def test_the_snp_record_takes_its_download_date_from_the_manifest_beside_it(
    tmp_path: Path,
) -> None:
    snps = tmp_path / "ybrowse_snps_grch38.csv"
    shutil.copy(SNPS, snps)
    (tmp_path / "MANIFEST.json").write_text(
        json.dumps(
            {snps.name: {"sha256": file_sha256(snps), "downloaded": "2026-12-14T14:05:39+00:00"}}
        )
    )
    assert da.snp_record(snps)["downloaded"] == "2026-12-14T14:05:39+00:00"
    (tmp_path / "MANIFEST.json").write_text(
        json.dumps({snps.name: {"sha256": "0" * 64, "downloaded": "2026-12-14T14:05:39+00:00"}})
    )
    assert da.snp_record(snps)["downloaded"] is None


def test_the_page_says_when_the_ybrowse_file_was_fetched_and_that_it_is_gone() -> None:
    summary = {
        "provenance": {},
        "snp_database": {
            "file": "ybrowse_snps_grch38.csv",
            "sha256": "cd",
            "downloaded": "2026-12-14T14:05:39+00:00",
            "recorded_by": "run",
        },
    }
    lines = da._reference_lines(summary)
    assert "- SNP database: `ybrowse_snps_grch38.csv`, sha256 `cd`, fetched 2026-12-14." in lines
    assert any("can't be fetched again" in line for line in lines)


def test_the_data_block_puts_the_files_where_the_job_reads_them(tmp_path: Path) -> None:
    """The checkout already has data/ (data/.gitkeep): the files must land in it, not below."""
    job = (SCRIPT.parent / "downsample_agreement.sh").read_text().splitlines()
    start = job.index('if [ -n "${DATA:-}" ]; then')
    block = "\n".join(job[start : job.index("fi", start) + 1])
    kept = tmp_path / "kept"
    (kept / "liftover").mkdir(parents=True)
    (kept / "yfull_tree.json").write_text("{}")
    (kept / "liftover" / "a.chain").write_text("")
    checkout = tmp_path / "checkout"
    (checkout / "data").mkdir(parents=True)
    (checkout / "data" / ".gitkeep").write_text("")
    subprocess.run(
        ["bash", "-c", "set -euo pipefail\n" + block],
        cwd=checkout,
        env={**os.environ, "DATA": str(kept)},
        check=True,
    )
    assert (checkout / "data" / "yfull_tree.json").read_text() == "{}"
    assert (checkout / "data" / "liftover" / "a.chain").exists()


def test_the_page_names_the_bundle_only_when_the_files_read_are_its() -> None:
    """A BUNDLE.json beside other YBrowse files must not make the page name the bundle."""
    summary = {
        "provenance": {"BUNDLE": _bundle(tree="ab", snps="old")},
        "tree": {"release": "14.06.0", "sha256": "ab", "recorded_by": "run"},
        "snp_database": {"file": "ybrowse_snps_grch38.csv", "sha256": "cd", "recorded_by": "run"},
    }
    lines = da._reference_lines(summary)
    assert "- Reference bundle 2026.10." not in lines
    assert lines[0] == "- Reference bundle: none; the files read are not all bundle 2026.10's."


def test_the_fetch_sentence_names_the_runs_bundle_or_none() -> None:
    snps = {
        "file": "ybrowse_snps_grch38.csv",
        "sha256": "cd",
        "downloaded": "2026-12-14T14:05:39+00:00",
        "recorded_by": "run",
    }
    plain = da._reference_lines({"provenance": {}, "snp_database": snps})
    assert any("`yallhap download` fetches whatever YBrowse serves" in x for x in plain)
    summary = {
        "provenance": {"BUNDLE": {**_bundle(tree="ab", snps="cd"), "bundle": "2027.01"}},
        "tree": {"release": "14.06.0", "sha256": "ab", "recorded_by": "run"},
        "snp_database": snps,
    }
    named = da._reference_lines(summary)
    assert any("`yallhap download --bundle 2027.01` fetches" in x for x in named)


def _run_data_block(checkout: Path, data: str) -> subprocess.CompletedProcess:
    job = (SCRIPT.parent / "downsample_agreement.sh").read_text().splitlines()
    start = job.index('if [ -n "${DATA:-}" ]; then')
    block = "\n".join(job[start : job.index("fi", start) + 1])
    (checkout / "data").mkdir(parents=True, exist_ok=True)
    return subprocess.run(
        ["bash", "-c", "set -euo pipefail\n" + block],
        cwd=checkout,
        env={**os.environ, "DATA": data},
        capture_output=True,
        text=True,
    )


def test_a_relative_data_directory_is_linked_by_its_absolute_path(tmp_path: Path) -> None:
    (tmp_path / "kept").mkdir()
    (tmp_path / "kept" / "yfull_tree.json").write_text("{}")
    checkout = tmp_path / "checkout"
    result = _run_data_block(checkout, "../kept")
    assert result.returncode == 0, result.stderr
    link = checkout / "data" / "yfull_tree.json"
    assert link.read_text() == "{}" and Path(os.readlink(link)).is_absolute()


@pytest.mark.parametrize("files", [[], ["other.csv"]])
def test_a_data_directory_without_a_tree_stops_the_job(tmp_path: Path, files) -> None:
    kept = tmp_path / "kept"
    kept.mkdir()
    for name in files:
        (kept / name).write_text("")
    checkout = tmp_path / "checkout"
    result = _run_data_block(checkout, str(kept))
    assert result.returncode != 0
    assert "yfull_tree.json" in result.stderr
    assert not any((checkout / "data").iterdir())


def test_the_usage_header_names_data() -> None:
    head = (SCRIPT.parent / "downsample_agreement.sh").read_text().split("set -euo")[0]
    assert "DATA=" in head


def test_stops_above_the_major_clade_are_judged_on_the_tree() -> None:
    tree = Tree.from_json(TREE)
    rows = [
        {"engine": "heuristic", "arm": "300", "truth": t, "call": c}
        for t, c in [
            ("F1", "F"),  # F1 is in F: the man's own clade, not a stop above it
            ("F3", "CT"),  # a dashless truth stopped on the backbone
            ("G", "F"),  # F is above G's clade
            ("E", "F"),  # off the lineage
            ("E", "D"),  # off the lineage
            ("R", "P-P337"),  # a SNP-named stop above R
            ("R", "NA"),  # no call
        ]
    ] + [{"engine": "bayesian", "arm": "300", "truth": "F3", "call": "CT"}]
    stops = da.stops_above_major_clade(tree, rows)
    assert stops == {
        "heuristic": {"300": {"CT": 1, "F": 1, "P-P337": 1}},
        "bayesian": {"300": {"CT": 1}},
    }


def test_the_backbone_note_names_the_commonest_stops_from_the_summary() -> None:
    summary = {
        "results": {"heuristic": _above({"300": 0.3}), "bayesian": _above({"300": 0.0})},
        "stops_above_major_clade": {
            "heuristic": {"300": {"CT": 3, "F": 2, "P-P337": 2, "BT": 1}},
            "bayesian": {"300": {"DE": 9}},
        },
    }
    assert da.backbone_note(summary).startswith(
        "At 300 sites the heuristic often stops on the backbone, most often at CT (3 draws), "
        "F (2) and P-P337 (2). From"
    )


def test_a_run_records_its_stops_above_the_major_clade(men_vcf, tmp_path: Path) -> None:
    summary = json.loads((_run_summary(men_vcf, tmp_path) / "summary.json").read_text())
    stops = summary["stops_above_major_clade"]
    assert set(stops) == set(da.ENGINES)
    for engine, by_arm in stops.items():
        for arm, counts in by_arm.items():
            result = summary["results"][engine][arm]
            assert sum(counts.values()) <= result["trials"]
            assert (sum(counts.values()) == 0) == ((result["above_major_clade"]["value"] or 0) == 0)


def test_rescore_adds_the_stops_and_keeps_every_value(men_vcf, tmp_path: Path) -> None:
    out = _run_summary(men_vcf, tmp_path)
    path = out / "summary.json"
    before = json.loads(path.read_text())
    stops = before.pop("stops_above_major_clade")
    path.write_text(json.dumps(before, indent=2) + "\n")

    result = _rescore(out)

    assert result.exit_code == 0, result.output
    after = json.loads(path.read_text())
    assert after.pop("stops_above_major_clade") == stops
    assert after == before
