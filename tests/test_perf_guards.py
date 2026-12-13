"""
Count-based performance guards (K11): how much work is done, never how long it takes.

Each guard states today's behaviour as a ceiling, and an xfail(strict=True) twin states
the target. When the task named in the twin lands, its xfail turns into an unexpected
pass, which fails the run; then delete the ceiling test and the xfail marker.
"""

from __future__ import annotations

import random

import pytest
from minitree import as_variants, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap import bayesian
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNP

N_OFF_TREE = 300
TARGET = "R-L21"


@pytest.fixture(scope="module")
def tree():
    return load_tree()


def _tree_names(tree) -> set[str]:
    return {
        part.strip() for node in tree.nodes.values() for g in node.snps for part in g.split(",")
    }


def _classifier(tree, snp_db=None, **kwargs) -> HaplogroupClassifier:
    return HaplogroupClassifier(
        tree, snp_db or load_snp_db(), reference="grch38", min_depth=1, **kwargs
    )


@pytest.fixture(scope="module")
def off_tree_vcf(tree, tmp_path_factory):
    """A chrY VCF with a call at every tree site and N_OFF_TREE positions the tree never uses."""
    clf = _classifier(tree)
    alleles = site_alleles(clf)
    calls = true_calls(clf, TARGET)
    rng = random.Random(1)
    free = [p for p in range(2_650_000, 2_650_000 + 5 * N_OFF_TREE) if p not in alleles]
    for pos in rng.sample(free, N_OFF_TREE):
        alleles[pos] = ("A", "G")
        calls[pos] = 0
    path = write_vcf(tmp_path_factory.mktemp("perf") / "off.vcf", alleles, {"S1": calls})
    return path, len(site_alleles(clf)), len(alleles)


def _count_kept(clf, vcf_path) -> int:
    return len(clf.read_batch(vcf_path, ["S1"])["S1"])


def test_read_batch_keeps_only_tree_positions(tree, off_tree_vcf):
    """Every tree site is called in the fixture, so exactly the tree's sites are kept."""
    path, n_tree, _ = off_tree_vcf
    assert _count_kept(_classifier(tree), path) == n_tree


def test_classify_builds_only_tree_positions(tree, off_tree_vcf, monkeypatch):
    """F9: classify() builds no Variant for a chrY record the tree never uses."""
    path, n_tree, _ = off_tree_vcf
    built = []
    from yallhap import vcf

    real = vcf.record_to_variant
    monkeypatch.setattr(vcf, "record_to_variant", lambda r, s: built.append(1) or real(r, s))
    _classifier(tree).classify(path)
    assert 0 < len(built) <= n_tree


@pytest.fixture(scope="module")
def multi_sample_vcf(tree, tmp_path_factory):
    clf = _classifier(tree)
    alleles = site_alleles(clf)
    calls = true_calls(clf, TARGET)
    path = write_vcf(
        tmp_path_factory.mktemp("perf") / "multi.vcf",
        alleles,
        {"S1": calls, "S2": calls, "S3": calls},
    )
    return path


def _samples_decoded(clf_call, monkeypatch):
    """How many samples each converted record still carried when it was converted."""
    from yallhap import vcf

    widths = []
    real = vcf.record_to_variant
    monkeypatch.setattr(
        vcf, "record_to_variant", lambda r, s: widths.append(len(r.samples)) or real(r, s)
    )
    clf_call()
    return widths


def test_classify_decodes_only_its_sample(tree, multi_sample_vcf, monkeypatch):
    """F6: classify() of one sample in a 3-sample VCF decodes one sample per record."""
    widths = _samples_decoded(
        lambda: _classifier(tree).classify(multi_sample_vcf, "S2"), monkeypatch
    )
    assert widths and set(widths) == {1}


def test_read_batch_decodes_only_requested_samples(tree, multi_sample_vcf, monkeypatch):
    widths = _samples_decoded(
        lambda: _classifier(tree).read_batch(multi_sample_vcf, ["S1", "S3"]), monkeypatch
    )
    assert widths and set(widths) == {2}


def _index_sizes(tree):
    """A SNP database holding 500 SNPs the tree never names, on top of the tree's own."""
    db = load_snp_db()
    for i in range(500):
        db._add_snp(SNP(f"EXTRA{i}", position_grch38=3_000_000 + i, ancestral="A", derived="G"))
    clf = _classifier(tree, db)
    used = _tree_names(tree)
    return clf, used


def test_name_index_holds_extra_names_today(tree):
    """Pinned: the name maps hold every database name today (F1 limits them to tree names)."""
    clf, used = _index_sizes(tree)
    assert len(clf._snp_name_to_snp) == len(load_snp_db()) + 500
    assert len(clf._snp_name_to_snp) == len(clf._snp_name_to_pos)


@pytest.mark.xfail(
    strict=True, raises=AssertionError, reason="F1: name maps only for names the tree uses"
)
def test_name_index_only_tree_names(tree):
    clf, used = _index_sizes(tree)
    assert set(clf._snp_name_to_snp) <= used


@pytest.mark.xfail(
    strict=True, raises=AssertionError, reason="F1: drop _pos_to_snp (every database position)"
)
def test_no_position_index_beyond_tree_sites(tree):
    clf, _ = _index_sizes(tree)
    assert len(getattr(clf, "_pos_to_snp", {})) <= len(clf._sites_at_pos)


def _count_branch_likelihoods(tree, monkeypatch):
    created = []
    real_init = bayesian.BranchLikelihood.__init__

    def counting(self, *a, **kw):
        created.append(a[0] if a else kw["branch_id"])
        real_init(self, *a, **kw)

    monkeypatch.setattr(bayesian.BranchLikelihood, "__init__", counting)
    clf = _classifier(tree, bayesian=True)
    alleles = site_alleles(clf)
    # Calls at one lineage's sites only, so most of the tree is unreached
    calls = {pos: c for pos, c in true_calls(clf, TARGET).items() if c == 1}
    created.clear()
    clf.classify_variants(as_variants(alleles, calls), "S1")
    reached = {
        node for node, info in clf._node_to_snp_info.items() if any(pos in calls for pos, _ in info)
    }
    return created, reached


def test_branch_likelihoods_cover_whole_tree_today(tree, monkeypatch):
    """Pinned: one object per tree node today, reached or not (F4 cuts it to reached nodes)."""
    created, reached = _count_branch_likelihoods(tree, monkeypatch)
    assert len(reached) < len(tree.nodes)
    assert len(created) == len(tree.nodes)


@pytest.mark.xfail(
    strict=True, raises=AssertionError, reason="F4: BranchLikelihood only for reached nodes"
)
def test_branch_likelihoods_only_reached_nodes(tree, monkeypatch):
    created, reached = _count_branch_likelihoods(tree, monkeypatch)
    assert len(created) <= len(reached)
