"""
Tests for scripts/score_attainable.py.
"""

from __future__ import annotations

import importlib.util
import json
import random
import shutil
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import (
    MINITREE_DIR,
    as_variants,
    damaged_calls,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_vcf,
)

from yallhap.damage_evidence import damage_rate_is_low
from yallhap.liftover import CHRY_LENGTH

SCRIPT = Path(__file__).parent.parent / "scripts" / "score_attainable.py"


def _load():
    spec = importlib.util.spec_from_file_location("score_attainable", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestCountedRoute:
    """
    The attainable node is the deepest one on the label's path where the
    configuration's classifier counts a call (C4b).
    """

    LABEL, POS = "F3", 14496387  # F3's only SNP, M481, is a C>T transition

    @staticmethod
    def _attainable(variants, **options) -> str:
        mod = _load()
        opts = {"min_depth": 1, "min_quality": 0, **options}
        clf = mod.config_classifier(load_tree(), load_snp_db("grch37"), "grch37", opts)
        return mod.attainable_from_counts(
            clf.tree, TestCountedRoute.LABEL, mod.counted_nodes(clf, variants)
        )

    @pytest.fixture(scope="class")
    @staticmethod
    def calls():
        from yallhap.classifier import HaplogroupClassifier

        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch37"), reference="grch37")
        alleles = site_alleles(clf)
        return alleles, true_calls(clf, TestCountedRoute.LABEL)

    def test_plain_config_reaches_the_transition_branch(self, calls) -> None:
        assert self._attainable(as_variants(*calls)) == self.LABEL

    def test_transversions_only_cannot_use_the_transition_site(self, calls) -> None:
        variants = as_variants(*calls)
        assert self._attainable(variants, ancient_mode=True, transversions_only=True) == "F"

    def test_bayesian_ancient_models_damage_and_keeps_the_site(self, calls) -> None:
        variants = as_variants(*calls)
        # one read, which the heuristic's --ancient would not count
        variants[self.POS] = replace(variants[self.POS], allele_depth=(0, 1))
        assert self._attainable(variants, bayesian=True, ancient_mode=True) == self.LABEL
        assert self._attainable(variants, ancient_mode=True) == "F"

    def test_a_site_without_a_call_is_not_informative(self, calls) -> None:
        alleles, truth = calls
        variants = as_variants(alleles, {p: c for p, c in truth.items() if p != self.POS})
        assert self._attainable(variants) == "F"

    def test_a_filtered_call_is_not_informative(self, calls) -> None:
        variants = as_variants(*calls)
        variants[self.POS] = replace(variants[self.POS], quality=10)
        assert self._attainable(variants, min_quality=20) == "F"
        assert self._attainable(variants, min_quality=0) == self.LABEL


class TestHeuristicAncientFollowsH1b:
    """
    The heuristic's --ancient attainable node comes from the calls it counts (H1b):
    a damage-like derived call counts with unanimous reads, or, without read counts,
    in a sample whose damage is clearly low.
    """

    LABEL, POS = "F3", 14496387  # F3's only SNP, M481, is a C>T transition

    @pytest.fixture(scope="class")
    @staticmethod
    def clf():
        from yallhap.classifier import HaplogroupClassifier

        return HaplogroupClassifier(
            load_tree(), load_snp_db("grch37"), reference="grch37", ancient_mode=True
        )

    def _attainable(self, clf, variants) -> str:
        mod = _load()
        return mod.attainable_from_counts(clf.tree, self.LABEL, mod.counted_nodes(clf, variants))

    def test_a_low_damage_sample_without_read_counts_reaches_the_label(self, clf) -> None:
        variants = as_variants(site_alleles(clf), true_calls(clf, self.LABEL))
        assert self._attainable(clf, variants) == self.LABEL

    def test_a_damaged_sample_without_read_counts_stops_above_it(self, clf) -> None:
        alleles = site_alleles(clf)
        calls = damaged_calls(alleles, true_calls(clf, self.LABEL), 0.3, random.Random(1))
        calls[self.POS] = 1
        variants = as_variants(alleles, calls)
        scores, set_aside, exposed = clf._count_sites(variants, True)
        assert not damage_rate_is_low(*clf._damage_estimate(scores, set_aside, exposed))

        assert self._attainable(clf, variants) == "F"

    @pytest.mark.parametrize(("ad", "expected"), [((0, 2), "F3"), ((0, 1), "F"), ((1, 5), "F")])
    def test_read_counts_decide_the_call(self, clf, ad, expected) -> None:
        variants = as_variants(site_alleles(clf), true_calls(clf, self.LABEL))
        variants[self.POS] = replace(variants[self.POS], allele_depth=ad)
        assert self._attainable(clf, variants) == expected


class TestMedianGap:
    """The median levels a label lies below its attainable node counts only men who fall short."""

    def test_men_at_the_label_do_not_pull_it_to_zero(self) -> None:
        assert _load().median_gap(Counter([0, 0, 0, 0, 3, 5, 4])) == 4

    def test_even_count_takes_the_upper_median(self) -> None:
        assert _load().median_gap(Counter([1, 2, 3, 4])) == 3

    def test_no_man_short_is_none(self) -> None:
        assert _load().median_gap(Counter([0, 0])) is None


class TestMain:
    """
    main() scores each configuration against its own attainable node (C4b): the
    branches its classifier counts calls on, read with its own depth and quality
    filters (summary.json's, else validate_concordance's).
    """

    LABEL, POS = "F3", 14496387  # F3's only SNP is a C>T transition

    def _run(
        self,
        tmp_path: Path,
        configs: dict,
        order: list[str],
        depth: int = 30,
        quality: int | None = 99,
    ) -> dict:
        bundle = tmp_path / "bundle"
        bundle.mkdir()
        shutil.copy(MINITREE_DIR / "tree.json", bundle / "yfull_tree.json")
        shutil.copy(MINITREE_DIR / "snps_grch37.csv", bundle / "ybrowse_snps_grch37.csv")
        vcf = write_vcf(
            tmp_path / "m.vcf.gz",
            {self.POS: ("C", "T")},
            {"S1": {self.POS: 1}},
            depth=depth,
            quality=quality,
            contig_length=CHRY_LENGTH["grch37"],  # main() reads GRCh37 by default
        )
        results = tmp_path / "results"
        results.mkdir()
        header = ["sample", "label_node"] + [f"{c}.call" for c in order]
        row = ["S1", self.LABEL] + [self.LABEL] * len(order)
        (results / "calls.tsv").write_text("\t".join(header) + "\n" + "\t".join(row) + "\n")
        (results / "summary.json").write_text(json.dumps({"configs": configs}))

        result = CliRunner().invoke(
            _load().main, [str(results), "--vcf", str(vcf), "--bundle", str(bundle)]
        )

        assert result.exit_code == 0, result.output
        return json.loads((results / "summary_attainable.json").read_text())

    def test_refuses_a_calls_file_shorter_than_its_summary(self, tmp_path: Path) -> None:
        """Scoring fewer men than summary.json counts would pass for the summary's men."""
        results = tmp_path / "results"
        results.mkdir()
        (results / "calls.tsv").write_text(
            f"sample\tlabel_node\theuristic.call\nS1\t{self.LABEL}\t{self.LABEL}\n"
        )
        (results / "summary.json").write_text(json.dumps({"configs": {}, "n_samples": 3}))

        vcf = tmp_path / "unread.vcf.gz"
        vcf.write_bytes(b"")

        result = CliRunner().invoke(
            _load().main, [str(results), "--vcf", str(vcf), "--bundle", str(tmp_path)]
        )

        assert result.exit_code != 0
        assert "calls.tsv has 1 rows but summary.json counts 3 men" in result.output
        assert not (results / "summary_attainable.json").exists()

    @staticmethod
    def _rates(summary: dict, config: str) -> dict:
        return summary["results_by_config"][config]["rates"]

    def test_one_read_cannot_vouch_under_heuristic_ancient(self, tmp_path: Path) -> None:
        configs = {"heuristic_ancient": {"ancient_mode": True}}
        summary = self._run(tmp_path, configs, ["heuristic_ancient"], depth=1)

        # its one read can't vouch for the C>T call (H1b), so the call at the label is
        # below the attainable node
        assert self._rates(summary, "heuristic_ancient")["descendant"] == 1.0

    def test_heuristic_ancient_counts_a_call_its_reads_vouch_for(self, tmp_path: Path) -> None:
        configs = {"heuristic": {}, "heuristic_ancient": {"ancient_mode": True}}
        summary = self._run(tmp_path, configs, ["heuristic_ancient", "heuristic"], depth=30)

        # 30 derived reads and none ancestral: H1b counts the C>T call
        assert self._rates(summary, "heuristic_ancient")["exact"] == 1.0
        assert self._rates(summary, "heuristic")["exact"] == 1.0

    def test_heuristic_ancient_keeps_a_call_below_gq_20(self, tmp_path: Path) -> None:
        # --ancient runs at min-quality 0 (validate_concordance's config_options), so
        # a GQ 10 call it counts is attainable
        configs = {"heuristic_ancient": {"ancient_mode": True}}
        summary = self._run(tmp_path, configs, ["heuristic_ancient"], quality=10)

        assert self._rates(summary, "heuristic_ancient")["exact"] == 1.0

    @pytest.mark.parametrize(("depth", "quality"), [(5, 99), (30, 10)])
    def test_a_modern_filter_drops_the_call(self, tmp_path: Path, depth, quality) -> None:
        # a run recorded at min-depth 10 and min-quality 20 never saw this call: the
        # label's only site is not attainable for it
        configs = {"heuristic": {"min_depth": 10, "min_quality": 20}}
        summary = self._run(tmp_path, configs, ["heuristic"], depth=depth, quality=quality)

        assert self._rates(summary, "heuristic")["descendant"] == 1.0

    def test_the_default_filters_drop_a_sample_of_shallow_calls(self, tmp_path: Path) -> None:
        summary = self._run(tmp_path, {"heuristic": {}}, ["heuristic"], depth=5, quality=10)

        assert self._rates(summary, "heuristic")["exact"] == 0.0

    def test_filters_recorded_in_summary_json_win(self, tmp_path: Path) -> None:
        configs = {"heuristic": {"min_depth": 1, "min_quality": 0}}
        summary = self._run(tmp_path, configs, ["heuristic"], depth=5, quality=10)

        assert self._rates(summary, "heuristic")["exact"] == 1.0

    def test_an_unknown_config_without_filters_is_refused(self, tmp_path: Path) -> None:
        with pytest.raises(AssertionError, match="min_depth"):
            self._run(tmp_path, {"mystery": {}}, ["mystery"])

    def test_one_read_serves_every_filter_group(self, tmp_path: Path, monkeypatch) -> None:
        from yallhap import classifier

        reads = []
        original = classifier.read_batches

        def counting(classifiers, vcf, samples):
            reads.append(sorted((c.min_depth, c.min_quality) for c in classifiers))
            return original(classifiers, vcf, samples)

        monkeypatch.setattr(classifier, "read_batches", counting)
        configs = {
            "heuristic": {},
            "bayes_uniform": {"bayesian": True},
            "heuristic_ancient": {"ancient_mode": True},
            "bayes_ancient": {"bayesian": True, "ancient_mode": True},
        }
        self._run(tmp_path, configs, list(configs))

        assert reads == [[(1, 0), (10, 20)]]

    def test_the_gap_is_reported_for_a_config_without_site_restrictions(
        self, tmp_path: Path
    ) -> None:
        configs = {"heuristic": {}, "heuristic_ancient": {"ancient_mode": True}}
        # the ancient config comes first in calls.tsv, so taking the first config would
        # report a gap
        summary = self._run(tmp_path, configs, ["heuristic_ancient", "heuristic"])

        assert summary["label_equals_attainable"] == 1
        assert summary["label_deeper_than_attainable"] == 0
        assert summary["median_levels_label_below_attainable"] is None
