"""
Tests for Y-chromosome contamination estimation (task B2).

The estimate uses only sites on the called lineage's own path, where the
sample should be derived: reads for the ancestral allele there come from a
man of another lineage (or from sequencing error, which is subtracted).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from minitree import load_snp_db, load_tree, site_alleles, true_calls, write_bam, write_vcf

from yallhap.classifier import HaplogroupClassifier
from yallhap.contamination import allele_reads, deepest_branch_sites, estimate_contamination
from yallhap.snps import SNP
from yallhap.vcf import Variant


def _site(pos: int, anc: str = "C", der: str = "T") -> tuple[int, SNP]:
    return pos, SNP(name=f"S{pos}", position_grch38=pos, ancestral=anc, derived=der)


def _variant(pos: int, ref: str, alt: tuple[str, ...], ad: tuple[int, ...]) -> Variant:
    return Variant(chrom="Y", position=pos, ref=ref, alt=alt, genotype=1, allele_depth=ad)


class TestAlleleReads:
    def test_reads_are_found_by_allele_not_by_column(self) -> None:
        variant = _variant(1, "A", ("G", "T"), (1, 2, 30))

        assert allele_reads(variant, "T") == 30
        assert allele_reads(variant, "C") == 0

    def test_no_allele_depth_is_unknown(self) -> None:
        assert allele_reads(Variant(chrom="Y", position=1, ref="A", alt=("G",)), "A") is None


class TestEstimate:
    def test_rate_and_interval_from_ancestral_reads_on_the_path(self) -> None:
        sites = [_site(p) for p in range(1, 11)]
        variants = {p: _variant(p, "C", ("T",), (10, 90)) for p in range(1, 11)}

        result = estimate_contamination(variants, sites, error_rate=0.0)

        assert result.rate == pytest.approx(0.10)
        assert result.ci_low < 0.10 < result.ci_high
        assert (result.n_sites, result.n_reads) == (10, 1000)

    def test_reference_allele_being_derived_doesnt_flip_the_estimate(self) -> None:
        # VCF ref is the derived T; the ancestral C is the ALT
        variants = {1: _variant(1, "T", ("C",), (95, 5))}

        result = estimate_contamination(variants, [_site(1)], error_rate=0.0)

        assert result.rate == pytest.approx(0.05)

    def test_sequencing_error_is_subtracted(self) -> None:
        variants = {p: _variant(p, "C", ("T",), (1, 99)) for p in range(1, 11)}

        result = estimate_contamination(variants, [_site(p) for p in range(1, 11)], 0.01)

        assert result.rate == pytest.approx(0.0, abs=1e-9)

    def test_filters_depth_and_transitions(self) -> None:
        sites = [_site(1), _site(2, "C", "A")]  # 1 is a transition, 2 a transversion
        variants = {
            1: _variant(1, "C", ("T",), (5, 5)),
            2: _variant(2, "C", ("A",), (0, 3)),
        }

        assert estimate_contamination(variants, sites, min_depth=4).n_sites == 1
        assert estimate_contamination(variants, sites, transversions_only=True).n_sites == 1

    def test_no_usable_site_gives_no_estimate(self) -> None:
        result = estimate_contamination({}, [_site(1)])

        assert result.rate is None
        assert result.n_sites == 0


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38", min_depth=1)


class TestOnRealSlice:
    def test_lineage_sites_are_the_called_path_only(self, clf: HaplogroupClassifier) -> None:
        path = set(clf.tree.path_to_root("R-L21"))
        expected = {pos for node in path for pos, _ in clf._node_to_snp_info.get(node, [])}

        assert {pos for pos, _ in clf.lineage_sites("R-L21")} == expected

    @pytest.mark.parametrize("fmt", ["vcf", "bam"])
    def test_recovers_simulated_contamination(
        self, clf: HaplogroupClassifier, tmp_path: Path, fmt: str
    ) -> None:
        alleles = site_alleles(clf)
        calls = true_calls(clf, "R-L21")
        if fmt == "vcf":
            path = write_vcf(tmp_path / "s.vcf.gz", alleles, {"S1": calls}, contamination=0.2)
            variants = clf._read_vcf_variants(path)[0]
        else:
            path = write_bam(tmp_path / "s.bam", alleles, calls, depth=10, contamination=0.2)
            variants, _ = clf.read_bam_variants(path)

        result = estimate_contamination(variants, clf.lineage_sites("R-L21"), error_rate=0.0)

        assert result.rate == pytest.approx(0.2, abs=0.01)
        assert result.n_sites > 20


class TestDeepestBranches:
    def test_are_the_sites_of_the_last_k_nodes_on_the_path(self, clf: HaplogroupClassifier) -> None:
        path = clf.tree.path_to_root("R-L21")
        assert len(path) > 3
        expected = {pos for node in path[:3] for pos, _ in clf._node_to_snp_info.get(node, [])}

        got = deepest_branch_sites(clf, "R-L21", branches=3)

        assert {pos for pos, _ in got} == expected

    def test_a_path_shorter_than_k_gives_every_site(self, clf: HaplogroupClassifier) -> None:
        assert deepest_branch_sites(clf, "R-L21", branches=1000) == clf.lineage_sites("R-L21")
