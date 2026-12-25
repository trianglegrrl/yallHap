"""
Golden numbers for both engines on the minitree (task K8).

Each expected value below is worked by hand from the formulas in
classifier.py (heuristic QC scores), scoring.py (call weight) and bayesian.py
(likelihood ratio, prior, collapse of unobserved nodes), not read off the
program's output. The samples are sparse on purpose: calls at a few sites of
the E-M5479 > E-P147 > E-P177 lineage (and the sibling E-M132), so every
branch's counts are known and the arithmetic fits in a comment.

Tree facts used (YFull slice in tests/fixtures/minitree/tree.json):

    node      sites  mutation_count  nodes in its subtree
    E-M5479     5          5          24  (itself, E-M5479*, E-FTA45776, and E-P147's 21)
    E-P147      9          9          21  (itself, E-P147*, E-M132, and E-P177's 18)
    E-P177     12         13          18
    E-P177's subtree has six zero-length nodes (the starred paragroups)
    the whole tree has 409 nodes
"""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import load_snp_db, load_tree, site_alleles, write_vcf

from yallhap.ancient import is_transversion
from yallhap.classifier import HaplogroupClassifier


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


def _classifier(tree, snp_db, **kwargs) -> HaplogroupClassifier:
    kwargs.setdefault("min_depth", 1)
    return HaplogroupClassifier(tree, snp_db, reference="grch38", **kwargs)


def _sites(clf: HaplogroupClassifier, node: str, transversions: bool = False) -> list[int]:
    """A node's sites in the fixture's order, optionally only the transversions."""
    alleles = site_alleles(clf)
    return [
        pos
        for pos, _ in clf._node_to_snp_info[node]
        if not transversions or is_transversion(*alleles[pos])
    ]


def _calls(derived: list[int], ancestral: list[int]) -> dict[int, int]:
    return {**dict.fromkeys(derived, 1), **dict.fromkeys(ancestral, 0)}


class TestHeuristicGolden:
    """
    Calls (derived / ancestral) by branch: E-M5479 3/0, E-P147 2/2, E-P177 3/0,
    E 0/2, E-M132 2/0. No other branch has a call.
    """

    def test_exact_support_score_and_qc(self, tree, snp_db, tmp_path: Path) -> None:
        # Walk-through
        # ------------
        # Branches on a candidate's path that carry any call (derived + ancestral > 0)
        # are what QC1 and QC3 look at; the root and the branches without calls do not
        # count. E-P177's path: E-P177, E-P147, E-M5479, E (the other branches have none).
        #
        #   E-P177:  QC2 = 3 / (3 + 0)                        = 1
        #            QC3 = ancestors E-P147 (2 >= 2: yes), E-M5479 (3 >= 0: yes), E (0 < 2: no)
        #                = 2 / 3
        #            QC1 = branches with a derived call: E-P177, E-P147, E-M5479 yes, E no
        #                = 3 / 4
        #   E-M132:  QC2 = 2/2 = 1; QC3 = 2/3 (same ancestors); QC1 = 3/4
        #   E-P147:  QC2 = 2/4; QC1 = 2/3 (E-P147, E-M5479 yes; E no)
        #   E-M5479: QC2 = 1;   QC1 = 1/2 (E-M5479 yes; E no)
        #
        # Selection: no candidate has QC1 >= 0.9, so every tier needing it is empty;
        # the (QC1 >= 0.7, derived >= 2) tier keeps E-P177 and E-M132. Both have one
        # ancestor with >= 3 derived calls (E-M5479), the same depth, and E-P177 has
        # more derived calls (3 > 2): E-P177 is the call.
        #
        #   support_score = (QC1 x QC2 x QC3) ^ (1/3) = (3/4 x 1 x 2/3) ^ (1/3)
        #                 = (1/2) ^ (1/3) = 0.79370
        #
        # Alternatives: branches off the call's path with more than half their calls
        # derived: E-M132 only (2/2 = 1.0). The call and its ancestors are not listed.
        clf = _classifier(tree, snp_db)
        derived = (
            _sites(clf, "E-M5479")[:3]
            + _sites(clf, "E-P147")[:2]
            + _sites(clf, "E-P177")[:3]
            + _sites(clf, "E-M132")[:2]
        )
        ancestral = _sites(clf, "E-P147")[2:4] + _sites(clf, "E")[:2]
        vcf = write_vcf(
            tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _calls(derived, ancestral)}
        )

        call = clf.classify(vcf)

        assert call.haplogroup == "E-P177"
        assert call.confidence_type == "support_score"
        assert call.confidence == pytest.approx(0.5 ** (1 / 3), rel=1e-9)  # 0.79370
        assert call.qc_scores.qc1_backbone == pytest.approx(3 / 4)
        assert call.qc_scores.qc2_terminal == pytest.approx(1.0)
        assert call.qc_scores.qc3_path == pytest.approx(2 / 3)
        assert call.alternatives == [("E-M132", 1.0)]
        stats = call.snp_stats
        # own branch: 12 sites, 3 derived; path: derived 3 + 2 + 3 = 8, ancestral 2 + 2 = 4
        assert (stats.informative_tested, stats.derived, stats.ancestral, stats.missing) == (
            12,
            3,
            0,
            9,
        )
        assert (stats.path_derived, stats.path_ancestral) == (8, 4)

    def test_qc1_counts_a_branch_with_one_derived_call(self, tree, snp_db, tmp_path: Path) -> None:
        # E-P147 has exactly one derived call (and no ancestral one) on E-P177's path, so
        # QC1 = branches with a derived call / branches with any call = E-P177, E-P147,
        # E-M5479 yes, E (0/2) no = 3/4; a test of `derived > 1` would give 2/4.
        clf = _classifier(tree, snp_db)
        derived = _sites(clf, "E-M5479")[:3] + _sites(clf, "E-P147")[:1] + _sites(clf, "E-P177")[:3]
        vcf = write_vcf(
            tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _calls(derived, _sites(clf, "E")[:2])}
        )

        call = clf.classify(vcf)

        assert call.haplogroup == "E-P177"
        assert call.qc_scores.qc1_backbone == pytest.approx(3 / 4)


class TestBayesianGolden:
    """
    Posterior of a node with no call of its own is added to its nearest observed
    ancestor, so with a uniform prior the mass of an observed branch r is

        n(r) x exp(LL(r))   normalised over the observed branches,

    n(r) being the nodes that collapse into it and LL(r) the log-likelihood ratios
    summed down its path. With the calls of the first two tests (E-M5479 3 derived,
    E-P147 2 derived, E-P177 1 derived and 1 ancestral) LL is 3u, 5u, 5u for
    E-M5479, E-P147, E-P177 (the ancestral call cancels one derived), 0 at the
    root, u being one site's log-likelihood ratio. n is:

        E-P177  18  its subtree
        E-P147   3  21 - 18: itself, E-P147*, E-M132
        E-M5479  3  24 - 21: itself, E-M5479*, E-FTA45776
        root   385  409 - 24: everything outside E-M5479's subtree
    """

    @staticmethod
    def _sample(
        clf: HaplogroupClassifier, tmp_path: Path, quality: int | None, transversions=False
    ):
        derived = (
            _sites(clf, "E-M5479", transversions)[: 1 if transversions else 3]
            + _sites(clf, "E-P147", transversions)[:2]
            + _sites(clf, "E-P177", transversions)[:1]
        )
        ancestral = _sites(clf, "E-P177", transversions)[1:2]
        return write_vcf(
            tmp_path / "s.vcf.gz",
            site_alleles(clf),
            {"S1": _calls(derived, ancestral)},
            quality=quality,
        )

    def test_uniform_prior_posterior_credible_set_and_alternatives(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        # Genotype quality 10 sets the site's error to 10^-1 = 0.1, above --error-rate
        # (M4), and GQ never raises the weight above a GQ-less call's: with full AD
        # support that is sqrt(0.5 x 1 x (1 - 0.001)) = 0.70675, so
        # u = 0.70675 x ln(0.9 / 0.1) = 0.70675 x ln 9 = 1.55290, exp(5u) = 2355.4
        # and exp(3u) = 105.50:
        #
        #   E-P177   18 x exp(5u)                 -> 0.8452
        #   E-P147    3 x exp(5u)                 -> 0.1409
        #   root    385 x 1                       -> 0.0077
        #   E-M5479   3 x exp(3u)                 -> 0.0063
        #
        # with the normaliser 18 e^5u + 385 + 3 e^5u + 3 e^3u. E-P177 leads only by its
        # 18 nodes: its two markers disagree, so the call steps up to E-P147, whose
        # clade holds 0.8452 + 0.1409 = 0.9861 (also the 95% credible set).
        clf = _classifier(tree, snp_db, bayesian=True, min_quality=0)
        vcf = self._sample(clf, tmp_path, quality=10)

        call = clf.classify(vcf)

        root = tree.root.name
        assert call.haplogroup == "E-P147"
        assert call.confidence_type == "posterior"
        assert call.posterior == pytest.approx(0.9861, abs=1e-4)
        assert call.credible_set_95 == ["E-P177", "E-P147"]
        assert [hg for hg, _ in call.alternatives] == ["E-P177", root, "E-M5479"]
        assert [p for _, p in call.alternatives] == pytest.approx(
            [0.8452, 0.0077, 0.0063], abs=5e-5
        )

    @pytest.mark.parametrize("ancient", [False, True])
    def test_gq_99_and_no_gq_give_the_same_call(
        self, tree, snp_db, tmp_path: Path, ancient: bool
    ) -> None:
        # G8: GQ 99's error (10^-9.9) is below --error-rate (and --ancient's floor),
        # and GQ never raises the weight above a GQ-less call's (M4), so the same
        # calls with GQ 99 and with no GQ give the same call and posteriors.
        clf = _classifier(tree, snp_db, bayesian=True, ancient_mode=ancient, min_quality=0)
        (tmp_path / "gq").mkdir()
        (tmp_path / "nogq").mkdir()
        with_gq = clf.classify(self._sample(clf, tmp_path / "gq", quality=99))
        without = clf.classify(self._sample(clf, tmp_path / "nogq", quality=None))

        assert with_gq.haplogroup == without.haplogroup == "E-P147"
        assert with_gq.posterior == pytest.approx(without.posterior)
        assert with_gq.credible_set_95 == without.credible_set_95
        assert [hg for hg, _ in with_gq.alternatives] == [hg for hg, _ in without.alternatives]
        assert [p for _, p in with_gq.alternatives] == pytest.approx(
            [p for _, p in without.alternatives]
        )

    def test_edge_length_prior_weights_a_zero_length_branch_by_a_half(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        # The edge-length prior of a node is its mutation count, 0.5 for a node with
        # none (ZERO_LENGTH_WEIGHT), so n(r) above becomes the sum of those weights:
        #
        #   E-P177   13 (itself) + 0.5 x 6 (P177*, M5557*, V38*, M2*, FT183172*, Y1705*)
        #            + 15 + 15 + 15 + 15 + 15 + 8 + 6 + 15 + 15 + 15 + 15
        #            (M5557, V38, M329, M2, FT183172, FT185527, Y231599, Y1705,
        #             Y20829, V43, M215)                                         = 165
        #   E-P147    9 + 0.5 (E-P147*) + 15 (E-M132)                            = 24.5
        #
        # Genotype quality 99 counts as a call without GQ (M4): with full AD support
        # u = sqrt(0.5 x 0.999) x ln 999 = 4.88 per site, and the E-P147 and E-P177
        # paths have the same LL (5u), so they split the mass 165 : 24.5 and the
        # other branches (e^-2u and e^-5u smaller) add nothing at four places:
        #   E-P177 165 / 189.5 = 0.8707,  E-P147 24.5 / 189.5 = 0.1293
        # (a zero-length weight of 0 would give 0.8710, of 1 0.8705). E-P177's two
        # markers disagree, so the call is E-P147, with both shares.
        clf = _classifier(tree, snp_db, bayesian=True, prior_type="edge-length")
        vcf = self._sample(clf, tmp_path, quality=99)

        call = clf.classify(vcf)

        assert call.haplogroup == "E-P147"
        assert call.posterior == pytest.approx(1.0, abs=1e-4)
        assert call.credible_set_95 == ["E-P177", "E-P147"]
        assert [hg for hg, _ in call.alternatives] == ["E-P177", "E-M5479", tree.root.name]
        assert call.alternatives[0][1] == pytest.approx(0.8707, abs=5e-5)
        assert call.alternatives[1][1] == pytest.approx(0.0, abs=5e-5)

    def test_ancient_error_floor_of_one_percent(self, tree, snp_db, tmp_path: Path) -> None:
        # In ancient mode the error rate is at least 0.01, so on a transversion (no
        # damage term) one site's ratio is ln(0.99 / 0.01) = ln 99 = 4.5951, times
        # the weight of a GQ-less call with full AD support (GQ 99 counts for no
        # more, M4): sqrt(0.5 x 1 x 0.999) = 0.70675, so u = 3.2476.
        # Calls: E-M5479 1 derived, E-P147 2 derived, E-P177 1 derived and 1
        # ancestral, all transversions: LL = u, 3u, 3u and 0 at the root.
        #
        #   E-P177   18 x exp(3u) = 18 x 17031.9 -> 0.8560
        #   E-P147    3 x exp(3u)                -> 0.1427
        #   root    385 x 1                      -> 0.0011
        #   E-M5479   3 x exp(u)                 -> 0.0002
        #
        # The old floor of 0.05 gave 0.8259 and 0.0343 for the root, none (0.001)
        # 0.8571 and 0.0000: only 0.01 gives these four places. E-P177's two markers
        # disagree, so the call is E-P147, with 0.8560 + 0.1427.
        clf = _classifier(tree, snp_db, bayesian=True, ancient_mode=True)
        vcf = self._sample(clf, tmp_path, quality=99, transversions=True)

        call = clf.classify(vcf)

        root = tree.root.name
        assert call.haplogroup == "E-P147"
        assert call.posterior == pytest.approx(0.9987, abs=1e-4)
        assert call.credible_set_95 == ["E-P177", "E-P147"]
        assert [hg for hg, _ in call.alternatives] == ["E-P177", root, "E-M5479"]
        assert [p for _, p in call.alternatives] == pytest.approx(
            [0.8560, 0.0011, 0.0002], abs=5e-5
        )


def _counts(derived: int, ancestral: int) -> dict[str, int]:
    return {"derived": derived, "ancestral": ancestral, "missing": 0}


class TestQCByMajorClade:
    """
    QC3 looks only at ancestors inside the call's major clade, found on the tree
    rather than by a letter in the name (task M2). QC1 counts a branch as
    consistent only when its derived calls are at least its ancestral ones.
    """

    def test_qc3_stops_at_the_major_clade(self, tree, snp_db) -> None:
        # I-L121's path: I-L121, I1, I, IJ, IJK, HIJK, ... Its major clade is I, so
        # QC3 looks at I1 and I. IJ and HIJK contain the letter "I" but sit above
        # the clade, so their ancestral calls don't count: QC3 = 2/2, not 2/4.
        clf = _classifier(tree, snp_db)
        scores = {
            "I-L121": _counts(3, 0),
            "I1": _counts(3, 0),
            "I": _counts(3, 0),
            "IJ": _counts(0, 3),
            "HIJK": _counts(0, 3),
        }

        assert clf._calculate_path_score("I-L121", scores) == pytest.approx(1.0)

    def test_qc3_leaves_out_a_clade_above_whose_name_holds_the_letter(self, tree, snp_db) -> None:
        # DE holds "E" but is E's parent, outside the E clade.
        clf = _classifier(tree, snp_db)
        scores = {
            "E-P177": _counts(3, 0),
            "E-P147": _counts(2, 0),
            "E": _counts(2, 0),
            "DE": _counts(0, 4),
        }

        assert clf._calculate_path_score("E-P177", scores) == pytest.approx(1.0)

    def test_an_a_lineage_major_clade_has_no_same_clade_ancestor(self, tree, snp_db) -> None:
        # A1b1 is a major clade itself. Its parent A1b holds "A", as does the
        # root's name ("Adam"); neither is inside A1b1.
        clf = _classifier(tree, snp_db)
        scores = {"A1b1": _counts(3, 0), "A1b": _counts(0, 3)}

        assert clf._calculate_path_score("A1b1", scores) == pytest.approx(1.0)

    def test_an_r_call_stops_at_r_not_at_the_clades_that_contain_it(self, tree, snp_db) -> None:
        # P and K are major clades too, but they contain R; QC3 for an R call stops at R.
        clf = _classifier(tree, snp_db)
        scores = {
            "R-L21": _counts(3, 0),
            "R-P312": _counts(3, 0),
            "R": _counts(3, 0),
            "P": _counts(0, 3),
            "K": _counts(0, 3),
        }

        assert clf._calculate_path_score("R-L21", scores) == pytest.approx(1.0)

    @pytest.mark.parametrize("backbone", ["BT", "CT", "CF", "DE"])
    def test_a_backbone_call_has_no_same_clade_ancestor(self, tree, snp_db, backbone) -> None:
        # A backbone node sits above every major clade, so QC3 has nothing to score: 1.0.
        clf = _classifier(tree, snp_db)
        parent = tree.path_to_root(backbone)[1]
        scores = {backbone: _counts(3, 0), parent: _counts(0, 3)}

        assert clf._calculate_path_score(backbone, scores) == pytest.approx(1.0)

    def test_qc1_does_not_count_a_mostly_ancestral_branch(self, tree, snp_db) -> None:
        # E-P147 has 1 derived and 5 ancestral calls: it is not consistent, so
        # QC1 = 2/3 (E-P177, E-M5479), not 3/3.
        clf = _classifier(tree, snp_db)
        scores = {
            "E-P177": _counts(3, 0),
            "E-P147": _counts(1, 5),
            "E-M5479": _counts(3, 0),
        }

        assert clf._calculate_backbone_score("E-P177", scores) == pytest.approx(2 / 3)

    def test_qc1_counts_a_branch_with_as_many_derived_as_ancestral(self, tree, snp_db) -> None:
        clf = _classifier(tree, snp_db)
        scores = {"E-P177": _counts(3, 0), "E-P147": _counts(2, 2)}

        assert clf._calculate_backbone_score("E-P177", scores) == pytest.approx(1.0)
