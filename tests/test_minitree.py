"""
Classification tests on a slice of the real YFull tree with real YBrowse rows.

Unlike the synthetic fixtures, these exercise the real loaders and the real
heuristic and Bayesian engines, and assert the exact haplogroup returned.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import (
    MINITREE_DIR,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_bam,
    write_vcf,
)

from yallhap.classifier import HaplogroupClassifier
from yallhap.liftover import CHRY_LENGTH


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

    def test_threads_change_neither_calls_nor_order(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db)
        targets = ["R-L21", "E-M2", "I-FTB22815", "R-P312"]
        samples = {t: true_calls(clf, t) for t in targets}
        vcf = write_vcf(tmp_path / "multi.vcf.gz", site_alleles(clf), samples)
        order = ["R-P312", "R-L21", "I-FTB22815", "E-M2"]

        serial = clf.classify_batch(vcf, order, threads=1)
        with pytest.deprecated_call():  # F5: threads= is deprecated and runs serially
            parallel = clf.classify_batch(vcf, order, threads=4)

        assert [c.sample for c in parallel] == order
        assert [c.to_dict() for c in parallel] == [c.to_dict() for c in serial]
        assert {c.sample: c.haplogroup for c in parallel} == {t: t for t in targets}

    def test_read_batch_then_classify_variants_matches_classify_batch(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        clf = _classifier(tree, snp_db)
        targets = ["R-L21", "E-M2"]
        samples = {t: true_calls(clf, t) for t in targets}
        vcf = write_vcf(tmp_path / "multi.vcf.gz", site_alleles(clf), samples)

        variants = clf.read_batch(vcf, targets)
        calls = [clf.classify_variants(variants[t], t) for t in targets]

        assert [c.to_dict() for c in calls] == [
            c.to_dict() for c in clf.classify_batch(vcf, targets)
        ]
        assert [c.haplogroup for c in calls] == targets

    def test_unknown_sample_is_an_error_and_no_samples_is_empty(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        clf = _classifier(tree, snp_db)
        vcf = write_vcf(
            tmp_path / "one.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, "R-L21")}
        )

        with pytest.raises(ValueError, match="Sample INVALID not found"):
            clf.classify_batch(vcf, ["INVALID"])
        assert clf.classify_batch(vcf, []) == []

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


TARGETS = ["R-L21", "R-S461", "R-P312", "R-L52", "E-M2"]


class TestShortTerminalBranches:
    """Task A13: a fully supported branch wins even when it has fewer than 5 SNPs."""

    @pytest.mark.parametrize("target", TARGETS)
    def test_noiseless_sample_gets_exact_node(self, tree, snp_db, tmp_path: Path, target) -> None:
        clf = _classifier(tree, snp_db)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, target)})

        assert clf.classify(vcf).haplogroup == target

    def test_ancestral_call_on_short_branch_rejects_it(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db)
        calls = true_calls(clf, "R-L21")
        l21_positions = [pos for pos, _ in clf._node_to_snp_info["R-L21"]]
        calls[l21_positions[0]] = 0
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})

        assert clf.classify(vcf).haplogroup == "R-S461"

    def test_one_derived_call_is_not_enough(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db)
        assert len(clf._node_to_snp_info["J-Y8975"]) == 1
        vcf = write_vcf(
            tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, "J-Y8975")}
        )

        assert clf.classify(vcf).haplogroup == tree.path_to_root("J-Y8975")[1]


@pytest.fixture(scope="module")
def mapper(tree):
    from yallhap.isogg import ISOGGDatabase, ISOGGMapper

    return ISOGGMapper(tree, ISOGGDatabase.from_file(MINITREE_DIR / "isogg_grch38.txt"))


class TestISOGGOnRealSlice:
    """Task A9: on real YFull/ISOGG rows, labels stay in the node's clade."""

    def test_every_label_is_on_the_lineage(self, tree, mapper) -> None:
        from yallhap.isogg import clade_letters

        off = {}
        for node in tree.iter_depth_first():
            label = mapper.to_isogg(node.name)
            if label is None:
                continue
            lineage = {clade_letters(name) for name in tree.path_to_root(node.name)}
            if clade_letters(label) not in lineage:
                off[node.name] = label
        assert off == {}

    @pytest.mark.parametrize(
        ("yfull", "isogg"),
        [
            ("NO", "NO1[K1a1]"),
            ("R-DF90", "R1b1a1b1a1a2b1"),
            ("R-L21", "R1b1a1b1a1a2c1"),
            ("R", "R"),
        ],
    )
    def test_known_pairs_from_aadr(self, mapper, yfull: str, isogg: str) -> None:
        assert mapper.to_isogg(yfull) == isogg


class TestEdgeLengthPrior:
    """Task A10: the edge-length prior must actually weight by branch length."""

    def test_branch_length_counts_mutation_events(self, tree) -> None:
        # "YP2787, FGC25750/YP2704/V2222, ..." : commas separate events, "/" synonyms
        assert tree.get("A00").mutation_count == 15

    def test_prior_is_proportional_to_branch_length(self, tree) -> None:
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(tree, prior_type="edge-length")
        uniform = compute_coalescent_prior(tree, prior_type="uniform")

        assert prior != uniform
        assert abs(sum(prior.values()) - 1.0) < 1e-9
        long, short = tree.get("R-M269"), tree.get("R-L21")
        ratio = prior[long.name] / prior[short.name]
        assert ratio == pytest.approx(long.mutation_count / short.mutation_count)

    def test_zero_length_paragroup_loses_tie_to_parent(self, tree) -> None:
        from yallhap.bayesian import compute_coalescent_prior

        prior = compute_coalescent_prior(tree, prior_type="edge-length")
        star = next(n for n in prior if n.endswith("*") and tree.get(n).mutation_count == 0)

        assert prior[star] < prior[tree.get(star).parent_name]

    def test_coalescent_is_an_alias(self, tree) -> None:
        from yallhap.bayesian import compute_coalescent_prior

        assert compute_coalescent_prior(tree, "coalescent") == compute_coalescent_prior(
            tree, "edge-length"
        )

    def test_cli_exposes_prior(self) -> None:
        from click.testing import CliRunner

        from yallhap import cli

        res = CliRunner().invoke(cli.main, ["classify", "--help"])
        assert "--prior" in res.output
        res = CliRunner().invoke(cli.main, ["batch", "--help"])
        assert "--prior" in res.output


class TestPosteriorOverDistinguishableNodes:
    """Task A14: mass of nodes the data can't tell apart is merged, ties broken explicitly."""

    def _call(self, tree, snp_db, tmp_path: Path, calls):
        clf = _classifier(tree, snp_db, bayesian=True)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls(clf)})
        return clf.classify(vcf)

    def test_paragroup_does_not_split_the_posterior(self, tree, snp_db, tmp_path: Path) -> None:
        result = self._call(tree, snp_db, tmp_path, lambda c: true_calls(c, "R-L21"))

        assert result.haplogroup == "R-L21"
        assert result.posterior > 0.99
        assert "R-L21*" not in [hg for hg, _ in result.alternatives]

    def test_variant_only_vcf_is_not_diluted(self, tree, snp_db, tmp_path: Path) -> None:
        def derived_only(clf):
            return {p: c for p, c in true_calls(clf, "R-L21").items() if c == 1}

        result = self._call(tree, snp_db, tmp_path, derived_only)

        assert result.haplogroup == "R-L21"
        assert result.posterior > 0.9
        assert len(result.credible_set_95) <= 3


def test_bayesian_ties_go_to_the_shallower_then_first_name() -> None:
    from yallhap.bayesian import BayesianClassifier
    from yallhap.snps import SNP, SNPDatabase
    from yallhap.tree import Tree
    from yallhap.vcf import Variant

    tree = Tree.from_dict(
        {
            "id": "",
            "snps": "",
            "children": [
                {"id": "B", "snps": "SB", "children": []},
                {"id": "A", "snps": "SA", "children": []},
            ],
        }
    )
    db = SNPDatabase()
    for name, pos in (("SA", 100), ("SB", 200)):
        db._add_snp(SNP(name=name, position_grch38=pos, ancestral="C", derived="T"))
    variants = {
        pos: Variant(chrom="Y", position=pos, ref="C", alt=("T",), genotype=1, depth=30)
        for pos in (100, 200)
    }

    classifier = BayesianClassifier(tree, db, reference="grch38")

    assert [hg for hg, _ in classifier.compute_posteriors(variants)][:2] == ["A", "B"]
    # Split evenly between two lineages, the call backs off to their parent (M3)
    assert classifier.classify(variants)[0] == tree.root.name


YBROWSE_HEADER = (
    '"seqid","source","type","start","end","score","strand","phase","Name","ID",'
    '"allele_anc","allele_der","YCC_haplogroup","ISOGG_haplogroup","mutation",'
    '"count_tested","count_derived","ref","comment"\n'
)


def _ybrowse_row(seqid: str, pos: int, name: str) -> str:
    return f'"{seqid}","point","snp","{pos}","{pos}",".","+",".","{name}","{name}","G","C",' + (
        '"x","x","G to C","1","0","r",""\n'
    )


class TestBuildMismatch:
    """Task A16: wrong builds and foreign rows are caught, not silently mis-indexed."""

    def test_rows_from_other_assemblies_are_skipped(self, tmp_path: Path) -> None:
        from yallhap.snps import SNPDatabase

        csv_path = tmp_path / "db.csv"
        csv_path.write_text(
            YBROWSE_HEADER + _ybrowse_row("chrY", 100, "S1") + _ybrowse_row("CP086569.1", 200, "S2")
        )
        db = SNPDatabase.from_ybrowse_gff_csv(csv_path)

        assert "S1" in db and "S2" not in db
        assert db.get_by_position(200, "grch38") == []

    def test_duplicate_rows_are_indexed_once(self, tmp_path: Path) -> None:
        from yallhap.snps import SNPDatabase

        csv_path = tmp_path / "db.csv"
        csv_path.write_text(YBROWSE_HEADER + _ybrowse_row("chrY", 100, "S1") * 2)

        assert len(SNPDatabase.from_ybrowse_gff_csv(csv_path).get_by_position(100, "grch38")) == 1

    def test_database_without_positions_for_build_is_an_error(self, tree, snp_db) -> None:
        with pytest.raises(ValueError, match="grch37"):
            HaplogroupClassifier(tree, snp_db, reference="grch37")

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_vcf_from_another_build_is_an_error(
        self, tree, snp_db, tmp_path: Path, bayesian: bool
    ) -> None:
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        calls = {"S1": true_calls(clf, "R-L21")}
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), calls, contig_length=59373566)

        with pytest.raises(ValueError, match="GRCh37"):
            clf.classify(vcf)
        with pytest.raises(ValueError, match="GRCh37"):
            clf.classify_batch(vcf, ["S1"])


class TestMalformedAndConflictingSNPs:
    """Task A18: same-allele rows are dropped; polarity-conflicting synonyms are not evidence."""

    def test_same_allele_rows_are_dropped_and_counted(self, tmp_path: Path) -> None:
        from yallhap.snps import SNPDatabase

        bad = _ybrowse_row("chrY", 300, "S3").replace('"G","C"', '"G","G"')
        csv_path = tmp_path / "db.csv"
        csv_path.write_text(YBROWSE_HEADER + _ybrowse_row("chrY", 100, "S1") + bad)

        db = SNPDatabase.from_ybrowse_gff_csv(csv_path)

        assert "S3" not in db
        assert db.skipped["same_alleles"] == 1

    def _conflict_setup(self):
        from yallhap.snps import SNP, SNPDatabase
        from yallhap.tree import Tree

        tree = Tree.from_dict(
            {"id": "", "snps": "", "children": [{"id": "A", "snps": "S1/S2, S3", "children": []}]}
        )
        db = SNPDatabase()
        db._add_snp(SNP(name="S1", position_grch38=100, ancestral="C", derived="T"))
        db._add_snp(SNP(name="S2", position_grch38=100, ancestral="T", derived="C"))
        db._add_snp(SNP(name="S3", position_grch38=200, ancestral="G", derived="A"))
        return tree, db

    def test_conflicting_site_is_not_used_by_either_engine(self) -> None:
        tree, db = self._conflict_setup()
        clf = HaplogroupClassifier(tree, db, reference="grch38", bayesian=True)

        assert [pos for pos, _ in clf._node_to_snp_info["A"]] == [200]
        assert clf.polarity_conflicts == {"A": [100]}
        bayes_positions = {
            s.position_grch38 for s in clf._bayesian_classifier._haplogroup_snps["A"]
        }
        assert bayes_positions == {200}


class TestMaxTolerance:
    """B6, B6c: in ancient mode, --branch-p-value limits contradicting calls on the path."""

    def _vcf(self, clf, tmp_path: Path) -> Path:
        calls = true_calls(clf, "R-L21")
        m269 = [pos for pos, _ in clf._node_to_snp_info["R-M269"]]
        for pos in m269[:2]:  # two true-path sites read as ancestral
            calls[pos] = 0
        return write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})

    def test_call_changes_with_the_threshold(self, tree, snp_db, tmp_path: Path) -> None:
        loose = _classifier(tree, snp_db, ancient_mode=True, branch_p_value=0.001)
        strict = _classifier(tree, snp_db, ancient_mode=True, branch_p_value=1.0)
        vcf = self._vcf(loose, tmp_path)

        assert loose.classify(vcf).haplogroup == "R-L21"
        strict_call = strict.classify(vcf).haplogroup
        assert strict_call == "R-P297"  # the parent of R-M269

    def test_scattered_flips_at_full_coverage_keep_the_call(self, tree, snp_db, tmp_path) -> None:
        # B6b: one ancestral read on each of five path branches is five in total, but
        # no branch has more than one; more data must not give a shallower call
        clf = _classifier(tree, snp_db, ancient_mode=True)
        calls = true_calls(clf, "R-L21")

        def flippable(node: str) -> int | None:
            # a site whose ancestral call ancient mode counts (not damage-like)
            for pos, name in clf._node_to_snp_info.get(node, ()):
                snp = clf._snp_name_to_snp[name]
                if not clf._is_damage_like(snp, snp.ancestral):
                    return pos
            return None

        sites = [
            pos
            for node in tree.path_to_root("R-L21")
            if len(clf._node_to_snp_info.get(node, ())) >= 3 and (pos := flippable(node))
        ][:5]
        assert len(sites) == 5
        for pos in sites:
            calls[pos] = 0
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})
        scores = clf._score_haplogroups(clf._read_vcf_variants(vcf)[0])
        assert clf._snp_stats("R-L21", scores).path_ancestral == 5

        assert clf.classify(vcf).haplogroup == "R-L21"


def _deaminate(clf, calls: dict) -> dict:
    """Damage every true derived C/G that would read as the ancestral T/A."""
    alleles = site_alleles(clf)
    return {
        pos: (
            0
            if call == 1 and (alleles[pos][1], alleles[pos][0]) in {("C", "T"), ("G", "A")}
            else call
        )
        for pos, call in calls.items()
    }


class TestDamageCanFakeAncestral:
    """Task A8: deamination of a derived C/G reads as ancestral at T>C / A>G sites."""

    def test_bayesian_discounts_damage_like_ancestral_call(self) -> None:
        from yallhap.bayesian import compute_branch_likelihood
        from yallhap.snps import SNP
        from yallhap.vcf import Variant

        def ancestral_cost(anc: str, der: str, ancient: bool) -> float:
            snp = SNP(name="S", position_grch38=100, ancestral=anc, derived=der)
            variant = Variant(chrom="Y", position=100, ref=anc, alt=(der,), genotype=0, quality=99)
            return compute_branch_likelihood(
                "X", [snp], {100: variant}, is_ancient=ancient
            ).log_likelihood

        # Derived C deaminated to T reads as the ancestral T
        assert ancestral_cost("T", "C", ancient=True) > ancestral_cost("T", "G", ancient=True)
        assert ancestral_cost("T", "C", ancient=False) == ancestral_cost("T", "G", ancient=False)

    def test_heuristic_ancient_mode_does_not_count_damage_like_ancestral(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        clf = _classifier(tree, snp_db, ancient_mode=True)
        damaged = _deaminate(clf, true_calls(clf, "R-L21"))
        variants, _ = clf._read_vcf_variants(
            write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": damaged})
        )

        scores = clf._score_haplogroups(variants)

        assert all(scores[n]["ancestral"] == 0 for n in tree.path_to_root("R-L21") if n in scores)

    def test_bayesian_ancient_stays_on_lineage_under_heavy_damage(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        clf = _classifier(tree, snp_db, bayesian=True, ancient_mode=True)
        damaged = _deaminate(clf, true_calls(clf, "R-L21"))
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": damaged})

        assert clf.classify(vcf).haplogroup == "R-L21"


def _score_every_site(clf, variants) -> dict[str, dict[str, int]]:
    """Reference scoring: visit every indexed tree site, as the engine first did."""
    from yallhap.damage_evidence import damage_rate_is_low, read_support, reads_vouch

    scores = {}
    set_aside: dict[str, int] = {}
    exposed: dict[str, int] = {}
    for node, snp_info in clf._node_to_snp_info.items():
        counts = scores[node] = {"derived": 0, "ancestral": 0, "missing": 0, "damage": 0}
        for pos, name in snp_info:
            snp = clf._snp_name_to_snp[name]
            variant = variants.get(pos)
            called = variant.called_allele if variant else None
            if (
                called is None
                or not clf._site_usable(snp, variant)
                or called not in (snp.derived, snp.ancestral)
            ):
                counts["missing"] += 1
                continue
            reads = read_support(snp, variant)
            if clf.ancient_mode and clf._is_damage_like(snp, called):
                vouched = called == snp.derived and reads is not None and reads_vouch(*reads)
                if not vouched:
                    counts["missing"] += 1
                    counts["damage"] += 1
                    if called == snp.derived and reads is None:
                        set_aside[node] = set_aside.get(node, 0) + 1
                    continue
            if called == snp.derived:
                counts["derived"] += 1
            else:
                counts["ancestral"] += 1
                if clf.ancient_mode and reads is None and clf._is_damage_like(snp, snp.derived):
                    exposed[node] = exposed.get(node, 0) + 1
    # The sample's damage-like rate, on branches with an ancestral call that is not
    # itself a trial and no counted derived call
    hits = trials = 0
    for node, counts in scores.items():
        if counts["derived"] == 0 and counts["ancestral"] - exposed.get(node, 0) >= 1:
            hits += set_aside.get(node, 0)
            trials += set_aside.get(node, 0) + exposed.get(node, 0)
    if not (set_aside and damage_rate_is_low(hits, trials)):
        return scores
    for node, n in set_aside.items():
        scores[node]["derived"] += n
        scores[node]["missing"] -= n
        scores[node]["damage"] -= n
    return scores


class TestScoringVisitsOnlyCalledSites:
    """C1: scoring cost follows a sample's calls, not the size of the tree."""

    @pytest.mark.parametrize(
        "mode",
        [
            {},
            {"ancient_mode": True},
            {"transversions_only": True},
            {"ancient_mode": True, "transversions_only": True},
        ],
    )
    def test_matches_scoring_every_site(self, tree, snp_db, tmp_path: Path, mode) -> None:
        clf = _classifier(tree, snp_db, **mode)
        calls = _deaminate(clf, true_calls(clf, "R-L21"))
        # sparse, like 1240K capture: a third of sites called, a third no-call, the rest absent
        sparse = {
            pos: (c if i % 3 == 0 else None)
            for i, (pos, c) in enumerate(sorted(calls.items()))
            if i % 3 != 2
        }
        variants, _ = clf._read_vcf_variants(
            write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": sparse})
        )

        assert clf._score_haplogroups(variants) == _score_every_site(clf, variants)

    def test_no_calls_leaves_every_site_missing(self, tree, snp_db) -> None:
        clf = _classifier(tree, snp_db)

        scores = clf._score_haplogroups({})

        assert scores == {
            node: {"derived": 0, "ancestral": 0, "missing": len(info), "damage": 0}
            for node, info in clf._node_to_snp_info.items()
        }


def _sparse_variants(clf, tmp_path: Path) -> dict:
    """A damaged R-L21 sample with 1240K-like coverage: called, no-call and absent sites."""
    calls = sorted(_deaminate(clf, true_calls(clf, "R-L21")).items())
    sparse = {pos: (c if i % 3 == 0 else None) for i, (pos, c) in enumerate(calls) if i % 3 != 2}
    vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": sparse})
    return clf._read_vcf_variants(vcf)[0]


BAYES_MODES = [
    {},
    {"ancient_mode": True},
    {"ancient_mode": True, "transversions_only": True},
]


class TestBayesianVisitsOnlyCalledSites:
    """C1: Bayesian cost follows a sample's calls, not the size of the tree or database."""

    @pytest.mark.parametrize("mode", BAYES_MODES)
    def test_branch_likelihoods_match_every_node(self, tree, snp_db, tmp_path, mode) -> None:
        from yallhap.bayesian import compute_branch_likelihood

        clf = _classifier(tree, snp_db, bayesian=True, **mode)
        bayes = clf._bayesian_classifier
        variants = _sparse_variants(clf, tmp_path)
        ancient = clf.ancient_mode

        expected = {
            hg: compute_branch_likelihood(
                hg,
                bayes._haplogroup_snps.get(hg, []),
                variants,
                error_rate=bayes.error_rate,
                damage_rate=bayes.damage_rate if ancient else 0.0,
                is_ancient=ancient,
                reference=bayes.reference,
                site_filter=bayes.site_filter,
            )
            for hg in tree.nodes
        }

        assert bayes._compute_all_branch_likelihoods(variants, ancient) == expected


class TestMinimumEvidence:
    """A14b, G2: one or two derived calls are not a call; every result says why it is NA."""

    LEAF = "R-L21"

    def _sparse(self, clf, tmp_path: Path, n_derived: int, quality: int | None) -> Path:
        # only the leaf's own sites are called, and only n of them, derived
        positions = [pos for pos, _ in clf._node_to_snp_info[self.LEAF]][:n_derived]
        calls = dict.fromkeys(positions, 1)
        return write_vcf(
            tmp_path / f"s{n_derived}{quality}.vcf.gz",
            site_alleles(clf),
            {"S1": calls},
            quality=quality,
        )

    @pytest.mark.parametrize("bayesian", [False, True])
    @pytest.mark.parametrize("n_derived", [1, 2])
    @pytest.mark.parametrize("quality", [None, 99])
    def test_one_or_two_sites_are_low_evidence_not_a_call(
        self, tree, snp_db, tmp_path: Path, bayesian, n_derived, quality
    ) -> None:
        clf = _classifier(tree, snp_db, bayesian=bayesian, min_path_derived=3)

        call = clf.classify(self._sparse(clf, tmp_path, n_derived, quality))

        assert call.haplogroup == "NA"
        assert call.call_status == "low_evidence"

    @pytest.mark.parametrize("bayesian, floor", [(False, 3), (True, 1)])
    def test_the_default_floor_depends_on_the_engine(self, tree, snp_db, bayesian, floor) -> None:
        # From the full-tree sweep: at 0.1% of sites called and 1% error a floor of
        # 3 turns 108 of the heuristic's 173 off-lineage calls into NA for 15 good
        # ones, but costs the Bayesian engine 113 good calls for 10 wrong ones
        clf = HaplogroupClassifier(tree, snp_db, reference="grch38", bayesian=bayesian)

        assert clf.min_path_derived == floor

    def test_a_bayesian_call_from_one_site_with_gq_stands_by_default(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        # Chosen, not accidental (TASKS-2.2 Decision 1): a higher Bayesian floor removes
        # good and bad calls alike; the overconfidence is Decision 2's to fix
        clf = HaplogroupClassifier(tree, snp_db, reference="grch38", bayesian=True, min_depth=1)

        call = clf.classify(self._sparse(clf, tmp_path, 1, 99))

        assert (call.haplogroup, call.call_status) == (self.LEAF, "ok")

    def test_a_bayesian_call_from_two_sites_stands_by_default(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        clf = HaplogroupClassifier(tree, snp_db, reference="grch38", bayesian=True, min_depth=1)

        call = clf.classify(self._sparse(clf, tmp_path, 2, 99))

        assert call.call_status == "ok"

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_low_evidence_keeps_the_evidence(self, tree, snp_db, tmp_path: Path, bayesian) -> None:
        # G2 review: a low_evidence NA says what it saw, unlike an empty sample
        clf = _classifier(tree, snp_db, bayesian=bayesian, min_path_derived=3)

        call = clf.classify(self._sparse(clf, tmp_path, 2, 99))

        assert call.call_status == "low_evidence"
        assert call.snp_stats.path_derived == 2
        assert self.LEAF in [name for name, _ in call.alternatives]

    def test_damage_set_aside_is_low_evidence_not_no_call(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        # G2 review: heuristic --ancient counts damage-like derived calls as damage;
        # the sample still had derived calls, so it is low_evidence as in Bayesian
        clf = _classifier(tree, snp_db, ancient_mode=True, min_path_derived=3)
        damage_like = [
            pos
            for pos, name in (site for node in clf._node_to_snp_info.values() for site in node)
            if clf._is_damage_like(clf._snp_name_to_snp[name], clf._snp_name_to_snp[name].derived)
        ][:2]
        assert len(damage_like) == 2
        vcf = write_vcf(
            tmp_path / "d.vcf.gz", site_alleles(clf), {"S1": dict.fromkeys(damage_like, 1)}
        )

        call = clf.classify(vcf)

        assert (call.haplogroup, call.call_status) == ("NA", "low_evidence")

    def test_a_bayesian_root_call_is_low_evidence(
        self, tree, snp_db, tmp_path, monkeypatch
    ) -> None:
        # On the full tree one or two derived calls put ~0.99 of the posterior on the
        # root (the mass of every branch the data doesn't reach); the minitree is too
        # small for that, so the posterior is stubbed
        clf = _classifier(tree, snp_db, bayesian=True, min_path_derived=1)
        root = tree.root.name
        monkeypatch.setattr(
            clf._bayesian_classifier,
            "compute_posteriors",
            lambda *_a, **_k: [(root, 0.99), (self.LEAF, 0.01)],
        )

        call = clf.classify(self._sparse(clf, tmp_path, 1, 99))

        assert (call.haplogroup, call.call_status) == ("NA", "low_evidence")

    def test_enough_evidence_is_ok(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db, min_path_derived=3)
        vcf = write_vcf(
            tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, self.LEAF)}
        )

        call = clf.classify(vcf)

        assert (call.haplogroup, call.call_status) == (self.LEAF, "ok")
        assert call.to_dict()["call_status"] == "ok"

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_no_derived_call_is_no_call(self, tree, snp_db, tmp_path: Path, bayesian) -> None:
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        calls = dict.fromkeys(list(site_alleles(clf))[:20], 0)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})

        call = clf.classify(vcf)

        assert (call.haplogroup, call.call_status) == ("NA", "no_call")

    def test_exactly_the_floor_plus_a_stray_call_is_ok(self, tree, snp_db, tmp_path) -> None:
        # three derived calls on the R-M269 path (the floor exactly: guards `<` in
        # _below_floor) and one stray derived call on E-M2's branch
        clf = _classifier(tree, snp_db, min_path_derived=3)
        r_sites = [
            pos
            for node in tree.path_to_root("R-M269")
            for pos, _ in clf._node_to_snp_info.get(node, ())
        ]
        calls = dict.fromkeys(r_sites[:3], 1)
        calls[clf._node_to_snp_info["E-M2"][0][0]] = 1
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})

        call = clf.classify(vcf)

        assert call.haplogroup == "R-M269"
        assert call.call_status == "ok"


class TestDamageRescaleBothDirections:
    """A8b: --damage-rescale penalises a damage-like call whichever allele it is."""

    @staticmethod
    def _site(anc: str, der: str, called: str, gq: int = 30):
        from yallhap.snps import SNP
        from yallhap.vcf import Variant

        snp = SNP(name="S", position_grch38=100, ancestral=anc, derived=der)
        genotype = 0 if called == anc else 1
        return snp, Variant(
            chrom="Y", position=100, ref=anc, alt=(der,), genotype=genotype, quality=gq
        )

    @pytest.mark.parametrize(
        "anc, der, called, usable",
        [
            ("T", "C", "T", False),  # a derived C deaminated reads as the ancestral T
            ("A", "G", "A", False),  # the same on the other strand
            ("C", "T", "T", False),  # a damage-like derived T, penalised before too
            ("T", "C", "C", False),  # a derived C at T>C: 25% off as before (18.75 < 20)
            ("A", "T", "A", True),  # transversion: never penalised
            ("C", "T", "C", True),  # an ancestral C can't be damage: no penalty
            ("G", "A", "G", True),  # nor an ancestral G
        ],
    )
    def test_damage_like_calls_fall_below_min_quality(
        self, tree, snp_db, anc, der, called, usable
    ) -> None:
        clf = _classifier(tree, snp_db, damage_rescale="moderate", min_quality=20)

        # GQ 25: a 25% penalty leaves 18.75 (dropped), a 50% one 12.5, none 25
        assert clf._site_usable(*self._site(anc, der, called, gq=25)) is usable


class TestISOGGLabelsNest:
    """Task A9b: every mapped label fits under its parent's mapped label."""

    def test_label_fits_under_parent_label(self, tree, mapper) -> None:
        from yallhap.isogg import _fits_under

        bad = {}
        for node in tree.iter_depth_first():
            label = mapper.to_isogg(node.name)
            parent = mapper.to_isogg(node.parent_name) if node.parent_name else None
            if label is not None and not _fits_under(label, parent, node.name):
                bad[node.name] = (parent, label)
        assert bad == {}

    def test_approximate_parent_does_not_force_sibling_label(self, mapper) -> None:
        """E-V38 is E1b1a1~; its child M329 is E1b1a2a~, not its sibling's label."""
        assert mapper.to_isogg("E-V38") == "E1b1a1~"
        assert mapper.to_isogg("E-M329") == "E1b1a2a~"


def test_grch37_bam_with_a_bare_y_contig_is_called_and_named_from_the_read_group(
    tree, tmp_path: Path
) -> None:
    """A GRCh37 BAM names chrY "Y"; its sample name is the @RG SM, not the file name."""
    clf = HaplogroupClassifier(
        tree, load_snp_db("grch37"), reference="grch37", min_depth=1, min_quality=0
    )
    bam = write_bam(
        tmp_path / "file_name.bam",
        site_alleles(clf),
        true_calls(clf, "R-L21"),
        sample="NA12345",
        contig="Y",
        contig_length=CHRY_LENGTH["grch37"],
    )

    call = clf.classify_from_bam(bam)

    assert call.haplogroup == "R-L21"
    assert call.sample == "NA12345"
