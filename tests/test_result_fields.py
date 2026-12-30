"""
What the fields of a result mean, in both engines (tasks G1 and G4).

`derived`/`ancestral`/`missing` count the sites of the called branch and the
`path_*` fields the sites of every branch from the root to the call, whichever
engine made the call. The heuristic's confidence is a support score, not a
probability, and its QC ratios don't exist in Bayesian mode.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest
from minitree import as_variants, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupCall, HaplogroupClassifier, QCScores, SNPStats
from yallhap.cli import BATCH_COLUMNS
from yallhap.report import write_result as _write_result

TARGET = "R-L21"


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


def _classifier(tree, snp_db, **kwargs) -> HaplogroupClassifier:
    return HaplogroupClassifier(tree, snp_db, reference="grch38", min_depth=1, **kwargs)


def _calls_with_gaps(clf: HaplogroupClassifier) -> dict[int, int | None]:
    """An R-L21 sample with one no-call and one ancestral call on a long ancestral branch."""
    calls = dict(true_calls(clf, TARGET))
    ancestors = clf.tree.path_to_root(TARGET)[1:]
    long_branch = max(ancestors, key=lambda node: len(clf._node_to_snp_info.get(node, ())))
    positions = [pos for pos, _ in clf._node_to_snp_info[long_branch]]
    assert len(positions) >= 10, "fixture: need a long branch above R-L21"
    calls[positions[0]] = None
    calls[positions[1]] = 0
    return calls


def _expected_stats(
    clf: HaplogroupClassifier, calls: dict[int, int | None], haplogroup: str
) -> dict[str, int]:
    def tally(nodes: list[str]) -> tuple[int, int, int]:
        states = [
            calls.get(pos) for node in nodes for pos, _ in clf._node_to_snp_info.get(node, [])
        ]
        return states.count(1), states.count(0), states.count(None)

    derived, ancestral, missing = tally([haplogroup])
    path_derived, path_ancestral, path_missing = tally(clf.tree.path_to_root(haplogroup))
    return {
        "informative_tested": derived + ancestral + missing,
        "derived": derived,
        "ancestral": ancestral,
        "missing": missing,
        "path_tested": path_derived + path_ancestral + path_missing,
        "path_derived": path_derived,
        "path_ancestral": path_ancestral,
        "path_missing": path_missing,
        "filtered_damage": 0,
    }


@pytest.fixture(scope="module")
def results(tree, snp_db, tmp_path_factory) -> dict[bool, tuple[HaplogroupCall, dict[str, int]]]:
    """bayesian flag -> (call, expected stats) for the same sample."""
    out = {}
    for bayesian in (False, True):
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        calls = _calls_with_gaps(clf)
        vcf = write_vcf(
            tmp_path_factory.mktemp("fields") / "s.vcf.gz", site_alleles(clf), {"S1": calls}
        )
        call = clf.classify(vcf)
        out[bayesian] = (call, _expected_stats(clf, calls, call.haplogroup))
    return out


class TestSnpStats:
    """G4: the counts cover the called branch and the called path, in both engines."""

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_counts_branch_and_path_sites(self, results, bayesian: bool) -> None:
        call, expected = results[bayesian]

        assert call.haplogroup == TARGET
        assert call.to_dict()["snp_stats"] == expected
        assert expected["path_ancestral"] == 1 and expected["path_missing"] == 1

    def test_engines_report_the_same_counts_for_the_same_call(self, results) -> None:
        assert results[False][0].snp_stats == results[True][0].snp_stats

    def test_ancient_filter_reports_the_calls_it_set_aside(self, tree, snp_db, tmp_path) -> None:
        clf = _classifier(tree, snp_db, ancient_mode=True)
        calls = true_calls(clf, TARGET)
        # one read per site: too few for a damage-like derived call to count (H1b)
        vcf = write_vcf(tmp_path / "a.vcf.gz", site_alleles(clf), {"S1": calls}, depth=1)

        call = clf.classify(vcf)

        # Every path site is derived here, so the damage-like ones are the C>T and G>A SNPs
        damage_like = sum(
            (snp.ancestral, snp.derived) in {("C", "T"), ("G", "A")}
            for _, snp in clf.lineage_sites(call.haplogroup)
        )
        assert damage_like > 0
        assert call.snp_stats.filtered_damage == damage_like
        assert call.snp_stats.path_missing == damage_like


class TestWhatACallCarries:
    """A result names its sample and what it was called on, whether or not it is a call."""

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_call_carries_its_sample_path_snps_reference_and_tree(
        self, tree, snp_db, tmp_path, bayesian: bool
    ) -> None:
        """A call carries the sample's name, the path from the root to the call, the
        called branch's SNPs, the reference and the tree's version, in both engines."""
        # Classified here, not in the module's shared fixture: mutmut runs a test
        # against a function's mutants only if the test itself reached the function
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _calls_with_gaps(clf)})
        call = clf.classify(vcf)

        assert call.sample == "S1"
        assert call.path == tree.path_from_root(TARGET)
        # Each step is the child of the one before, read from the tree's own links
        assert [tree.get(n).parent_name for n in call.path[1:]] == call.path[:-1]
        assert (call.path[0], call.path[-1]) == ('ROOT (Y-Chromosome "Adam")', TARGET)
        assert call.defining_snps == ["L21", "M529", "S145, L459"]
        assert call.reference == "grch38"
        assert call.tree_version == tree.version_string
        assert "SNPs, hash: " in call.tree_version

    def test_sample_no_branch_can_place_keeps_its_name_status_and_candidates(
        self, tree, snp_db
    ) -> None:
        """A sample derived on one branch and ancestral everywhere above it is NA with
        status low_evidence, under its own name, with that branch as an alternative."""
        clf = _classifier(tree, snp_db)
        branch = {pos for pos, _ in clf._node_to_snp_info[TARGET]}
        calls = {pos: int(pos in branch) for pos in site_alleles(clf)}

        call = clf.classify_variants(as_variants(site_alleles(clf), calls), "S1")

        assert (call.haplogroup, call.confidence) == ("NA", 0.0)
        assert call.sample == "S1"
        assert call.confidence_type == "support_score"
        assert call.call_status == "low_evidence"
        assert call.alternatives == [(TARGET, 1.0)]
        assert call.snp_stats == SNPStats()

    def test_call_below_the_path_floor_keeps_its_name_and_counts(self, tree, snp_db) -> None:
        """A sample with fewer derived calls than the floor is NA under its own name,
        with a support score of 0 and the rejected call's counts and candidates."""
        clf = _classifier(tree, snp_db)
        branch = [pos for pos, _ in clf._node_to_snp_info[TARGET]]
        assert len(branch) < clf.min_path_derived, "fixture: the branch must be under the floor"

        call = clf.classify_variants(as_variants(site_alleles(clf), dict.fromkeys(branch, 1)), "S1")

        assert (call.haplogroup, call.confidence) == ("NA", 0.0)
        assert call.sample == "S1"
        assert call.confidence_type == "support_score"
        assert call.call_status == "low_evidence"
        assert call.alternatives == [(TARGET, 1.0)]
        assert call.snp_stats.path_derived == len(branch)


class TestConfidenceAndQc:
    """G1: the heuristic's confidence is a support score and is labelled as one."""

    def test_heuristic_confidence_is_a_support_score(self, results) -> None:
        call, _ = results[False]
        out = call.to_dict()

        assert out["confidence_type"] == "support_score"
        assert "posterior" not in out
        assert set(out["quality_scores"]) == {"qc1_backbone", "qc2_terminal", "qc3_path"}
        qc = out["quality_scores"]
        expected = (qc["qc1_backbone"] * qc["qc2_terminal"] * qc["qc3_path"]) ** (1 / 3)
        assert out["confidence"] == pytest.approx(expected)

    def test_bayesian_confidence_is_the_posterior_and_has_no_qc_ratios(self, results) -> None:
        call, _ = results[True]
        out = call.to_dict()

        assert out["confidence_type"] == "posterior"
        assert out["confidence"] == out["posterior"]
        assert out["quality_scores"] == {
            "qc1_backbone": None,
            "qc2_terminal": None,
            "qc3_path": None,
        }

    def test_heuristic_alternatives_are_other_branches_scored_by_derived_ratio(
        self, results, tree
    ) -> None:
        call, _ = results[False]
        alternatives = call.to_dict()["alternative_calls"]

        assert all(set(alt) == {"haplogroup", "derived_ratio"} for alt in alternatives)
        on_path = set(tree.path_to_root(call.haplogroup))
        assert not on_path & {alt["haplogroup"] for alt in alternatives}

    def test_bayesian_alternatives_carry_posteriors(self, results) -> None:
        call, _ = results[True]

        for alt in call.to_dict()["alternative_calls"]:
            assert set(alt) == {"haplogroup", "posterior"}


class TestTsvColumns:
    def _row(self, call: HaplogroupCall) -> dict[str, str]:
        out = io.StringIO()
        _write_result(call, out, "tsv")
        header, row = (line.split("\t") for line in out.getvalue().rstrip("\n").split("\n"))
        return dict(zip(header, row, strict=True))

    def test_heuristic_row(self) -> None:
        call = HaplogroupCall(
            sample="S1",
            haplogroup="R-L21",
            confidence=0.9,
            confidence_type="support_score",
            qc_scores=QCScores(0.98, 0.95, 0.92),
            snp_stats=SNPStats(
                informative_tested=3,
                derived=2,
                ancestral=0,
                missing=1,
                path_tested=60,
                path_derived=50,
                path_ancestral=4,
                path_missing=6,
            ),
        )

        assert self._row(call) == {
            "sample": "S1",
            "haplogroup": "R-L21",
            "call_status": "ok",
            "confidence": "0.9000",
            "confidence_type": "support_score",
            "qc1": "0.9800",
            "qc2": "0.9500",
            "qc3": "0.9200",
            "derived": "2",
            "ancestral": "0",
            "missing": "1",
            "path_derived": "50",
            "path_ancestral": "4",
            "path_missing": "6",
        }

    def test_bayesian_row_marks_qc_ratios_as_not_applicable(self, results) -> None:
        row = self._row(results[True][0])

        assert row["confidence_type"] == "posterior"
        assert (row["qc1"], row["qc2"], row["qc3"]) == ("NA", "NA", "NA")
        assert row["posterior"] == row["confidence"]

    def test_batch_writes_the_same_call_columns_as_classify(self, results) -> None:
        classify_columns = list(self._row(results[False][0]))

        assert ["input", "status", *classify_columns, "error"] == BATCH_COLUMNS


def test_json_has_no_qc4_posterior(results) -> None:
    for call, _ in results.values():
        out = io.StringIO()
        _write_result(call, out, "json")
        assert "qc4" not in out.getvalue()
        assert json.loads(out.getvalue())["haplogroup"] == TARGET


def test_no_call_has_no_qc_ratios(tree, snp_db, tmp_path: Path) -> None:
    clf = _classifier(tree, snp_db)
    vcf = write_vcf(tmp_path / "empty.vcf.gz", site_alleles(clf), {"S1": {}})

    call = clf.classify(vcf)

    assert call.haplogroup == "NA"
    assert call.to_dict()["quality_scores"]["qc1_backbone"] is None


class TestNoEvidenceIsNoCall:
    """A sample with no call at any tree site is NA in both engines, never ROOT at 1.0."""

    @pytest.mark.parametrize("bayesian", [False, True])
    @pytest.mark.parametrize("ancient", [False, True])
    def test_empty_sample(
        self, tree, snp_db, tmp_path: Path, bayesian: bool, ancient: bool
    ) -> None:
        clf = _classifier(tree, snp_db, bayesian=bayesian, ancient_mode=ancient)
        vcf = write_vcf(tmp_path / "empty.vcf.gz", site_alleles(clf), {"S1": {}})

        call = clf.classify(vcf)

        assert (call.haplogroup, call.confidence) == ("NA", 0.0)
        assert call.posterior is None
        assert call.path == []

    def test_sample_with_only_no_calls(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db, bayesian=True)
        no_calls = dict.fromkeys(true_calls(clf, TARGET), None)
        vcf = write_vcf(tmp_path / "nocalls.vcf.gz", site_alleles(clf), {"S1": no_calls})

        assert clf.classify(vcf).haplogroup == "NA"

    def test_sample_with_calls_only_off_the_tree(self, tree, snp_db, tmp_path: Path) -> None:
        clf = _classifier(tree, snp_db, bayesian=True)
        alleles = site_alleles(clf)
        off_tree = next(pos for pos in range(3_000_000, 3_001_000) if pos not in alleles)
        vcf = write_vcf(tmp_path / "off.vcf.gz", {off_tree: ("A", "C")}, {"S1": {off_tree: 1}})

        assert clf.classify(vcf).haplogroup == "NA"

    def test_only_ancestral_calls_is_no_call(self, tree, snp_db, tmp_path: Path) -> None:
        """Ancestral calls alone put all the posterior on the root, which says nothing
        about the man; the heuristic returns NA for the same sample."""
        calls = dict.fromkeys(true_calls(_classifier(tree, snp_db), TARGET), 0)
        for bayesian in (False, True):
            clf = _classifier(tree, snp_db, bayesian=bayesian)
            vcf = write_vcf(tmp_path / f"anc{bayesian}.vcf.gz", site_alleles(clf), {"S1": calls})

            assert clf.classify(vcf).haplogroup == "NA"

    def test_tree_without_snps_still_gets_a_bayesian_call(self) -> None:
        """A tree with no SNP names takes its sites from the database's haplogroup
        column; the evidence check must not turn every such call into NA."""
        from yallhap.snps import SNP, SNPDatabase
        from yallhap.tree import Tree
        from yallhap.vcf import Variant

        flat = Tree.from_dict(
            {'ROOT (Y-Chromosome "Adam")': ["A", "B"], "A": ["A-a", "A-b"], "B": ["B-a", "B-b"]}
        )
        db = SNPDatabase()
        db._add_snp(
            SNP(name="A1", position_grch38=1000, ancestral="C", derived="T", haplogroup="A")
        )
        db._add_snp(
            SNP(name="A-a1", position_grch38=2000, ancestral="G", derived="A", haplogroup="A-a")
        )
        variants = {
            pos: Variant(
                chrom="Y",
                position=pos,
                ref=ref,
                alt=(alt,),
                genotype=1,
                quality=99,
                allele_depth=(0, 30),
                depth=30,
            )
            for pos, ref, alt in ((1000, "C", "T"), (2000, "G", "A"))
        }

        call = HaplogroupClassifier(flat, db, bayesian=True).classify_variants(variants, "s")

        assert call.haplogroup == "A-a"

    def test_bayesian_no_call_keeps_the_bayesian_columns(
        self, tree, snp_db, tmp_path: Path
    ) -> None:
        """Rows of one run are merged by position, so a no-call can't have fewer columns."""
        clf = _classifier(tree, snp_db, bayesian=True)
        alleles = site_alleles(clf)
        called = clf.classify(
            write_vcf(tmp_path / "c.vcf.gz", alleles, {"S1": true_calls(clf, TARGET)})
        )
        no_call = clf.classify(write_vcf(tmp_path / "n.vcf.gz", alleles, {"S2": {}}))

        lines = []
        for result in (called, no_call):
            buffer = io.StringIO()
            _write_result(result, buffer, "tsv")
            lines.append([line.split("\t") for line in buffer.getvalue().splitlines()])
        (called_header, _), (na_header, na_row) = lines

        assert na_header == called_header
        assert dict(zip(na_header, na_row, strict=True))["posterior"] == "NA"
        assert dict(zip(na_header, na_row, strict=True))["credible_set_95"] == "NA"
        assert no_call.to_dict()["posterior"] is None
        assert no_call.to_dict()["credible_set_95"] == []
        assert (
            "posterior"
            not in _classifier(tree, snp_db)
            .classify(write_vcf(tmp_path / "h.vcf.gz", alleles, {"S3": {}}))
            .to_dict()
        )
