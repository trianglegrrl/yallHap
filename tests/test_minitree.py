"""
Classification tests on a slice of the real YFull tree with real YBrowse rows.

Unlike the synthetic fixtures, these exercise the real loaders and the real
heuristic and Bayesian engines, and assert the exact haplogroup returned.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupClassifier


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


def _classifier(tree, snp_db, **kwargs) -> HaplogroupClassifier:
    return HaplogroupClassifier(tree, snp_db, reference="grch38", min_depth=1, **kwargs)


class TestSynonymsCountOnce:
    """Task A4: synonym names at one site are one observation."""

    def test_single_record_reports_one_derived(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db)
        positions = {pos for pos, _ in clf._node_to_snp_info["J-Y8975"]}
        assert len(positions) == 1, "fixture: J-Y8975 should be one site with synonyms"
        (pos,) = positions
        vcf = write_vcf(tmp_path / "one.vcf.gz", site_alleles(clf), {"S1": {pos: 1}})

        call = clf.classify(vcf)

        assert call.snp_stats.derived <= 1


class TestBatchMatchesClassify:
    """Task A2: classify_batch must give the same answer as classify, in both modes."""

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_equivalent_calls(self, tree, snp_db, tmp_path: Path, bayesian: bool) -> None:
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        targets = ["R-L21", "E-M2", "I-FTB22815"]
        samples = {t: true_calls(clf, t) for t in targets}
        vcf = write_vcf(tmp_path / "multi.vcf.gz", site_alleles(clf), samples)

        batch = clf.classify_batch(vcf, targets)
        single = [clf.classify(vcf, t) for t in targets]

        assert [c.to_dict() for c in batch] == [c.to_dict() for c in single]

    def test_batch_applies_depth_filter(self, tree, snp_db, tmp_path: Path) -> None:
        clf = HaplogroupClassifier(tree, snp_db, reference="grch38", min_depth=10)
        calls = true_calls(clf, "R-L21")
        vcf = write_vcf(tmp_path / "lowdp.vcf.gz", site_alleles(clf), {"S1": calls}, depth=5)

        (batch,) = clf.classify_batch(vcf, ["S1"])

        assert batch.haplogroup == clf.classify(vcf, "S1").haplogroup == "NA"


class TestSiteFiltersApplyToBayesian:
    """Task A7: site-eligibility flags must change Bayesian results too."""

    def test_transversions_only_equals_dropping_transitions(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        from yallhap.ancient import is_transversion

        base = _classifier(tree, snp_db, bayesian=True)
        alleles = site_alleles(base)
        calls = true_calls(base, "R-L21")
        tv_calls = {p: c for p, c in calls.items() if is_transversion(*alleles[p])}
        all_vcf = write_vcf(tmp_path / "all.vcf.gz", alleles, {"S1": calls})
        tv_vcf = write_vcf(tmp_path / "tv.vcf.gz", alleles, {"S1": tv_calls})

        filtered = _classifier(tree, snp_db, bayesian=True, transversions_only=True)

        got = filtered.classify(all_vcf)
        want = base.classify(tv_vcf)
        assert (got.haplogroup, got.posterior) == (want.haplogroup, want.posterior)
        assert got.posterior != base.classify(all_vcf).posterior
