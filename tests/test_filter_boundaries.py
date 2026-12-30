"""
Boundary tests for each call filter, one filter at a time (task K7).

Every test turns the other filters off (GQ absent or --min-quality 0, depth 1)
and puts a sample exactly at, one below and one above a threshold, so a `<`
written as `<=` (or the reverse) changes the call. The sample is R-L21's whole
lineage, derived: with all of it the call is R-L21, with none of it NA.

One exception: TestMaxTolerance runs in ancient mode, so damage handling is on. It is
isolated all the same, because its flipped calls are transversions, which damage cannot
produce, and the ancient filter leaves them alone.
"""

from __future__ import annotations

import pysam
import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, write_bam, write_vcf

from yallhap import cli
from yallhap.ancient import is_transversion
from yallhap.classifier import CALL_LOW_EVIDENCE, HaplogroupClassifier
from yallhap.config import DEFAULTS
from yallhap.snps import SNP
from yallhap.tolerance import BRANCH_ERROR_RATE, binomial_tail
from yallhap.vcf import Variant


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def snp_db():
    return load_snp_db("grch38")


def _classifier(tree, snp_db, **kwargs) -> HaplogroupClassifier:
    kwargs.setdefault("min_depth", 1)
    kwargs.setdefault("min_quality", 0)
    return HaplogroupClassifier(tree, snp_db, reference="grch38", **kwargs)


def _lineage(clf: HaplogroupClassifier, target: str = "R-L21") -> dict[int, int]:
    return {pos: 1 for pos, _ in clf.lineage_sites(target)}


@pytest.fixture(scope="module")
def snps(tree, snp_db) -> dict[str, SNP]:
    """One SNP per ancestral+derived pair (e.g. "CT"), from the minitree database."""
    found: dict[str, SNP] = {}
    for snp in _classifier(tree, snp_db)._snp_name_to_snp.values():
        found.setdefault(snp.ancestral + snp.derived, snp)
    return found


class TestGenotypeQuality:
    """--min-quality alone: depth 30, so the depth filter cannot act."""

    @pytest.mark.parametrize(
        ("gq", "expected"), [(19, "NA"), (20, "R-L21"), (21, "R-L21")], ids=["below", "at", "above"]
    )
    def test_gq_at_the_threshold_is_kept(self, tree, snp_db, tmp_path, gq, expected) -> None:
        # `quality < min_quality` written `<=` drops the GQ == 20 sample
        clf = _classifier(tree, snp_db, min_quality=20)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)}, quality=gq)

        assert clf.classify(vcf).haplogroup == expected

    def test_absent_gq_is_not_filtered(self, tree, snp_db, tmp_path) -> None:
        # a missing GQ read as 0 (`quality is not None` dropped) would reject it
        clf = _classifier(tree, snp_db, min_quality=20)
        vcf = write_vcf(
            tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)}, quality=None
        )

        assert clf.classify(vcf).haplogroup == "R-L21"

    def test_gq_zero_passes_min_quality_zero(self, tree, snp_db, tmp_path) -> None:
        # the ancient default; `<` written `<=` rejects GQ 0 at --min-quality 0
        clf = _classifier(tree, snp_db, min_quality=0)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)}, quality=0)

        assert clf.classify(vcf).haplogroup == "R-L21"


class TestReadDepth:
    """--min-depth alone: GQ absent, so the quality filter cannot act."""

    @pytest.mark.parametrize(
        ("dp", "expected"), [(9, "NA"), (10, "R-L21"), (11, "R-L21")], ids=["below", "at", "above"]
    )
    def test_dp_at_the_threshold_is_kept(self, tree, snp_db, tmp_path, dp, expected) -> None:
        # `depth < min_depth` written `<=` drops the DP == 10 sample
        clf = _classifier(tree, snp_db, min_depth=10)
        vcf = write_vcf(
            tmp_path / "s.vcf.gz",
            site_alleles(clf),
            {"S1": _lineage(clf)},
            depth=dp,
            quality=None,
        )

        assert clf.classify(vcf).haplogroup == expected


class TestBamDepth:
    """The BAM path applies --min-depth itself, after the pileup."""

    MIN_DEPTH = 3

    @pytest.mark.parametrize(
        ("depth", "expected"), [(2, "NA"), (3, "R-L21"), (4, "R-L21")], ids=["below", "at", "above"]
    )
    def test_pileup_depth_at_the_threshold_is_kept(
        self, tree, snp_db, tmp_path, depth, expected
    ) -> None:
        # `variant.depth < self.min_depth` written `<=` drops depth == 3
        clf = _classifier(tree, snp_db, min_depth=self.MIN_DEPTH)
        bam = write_bam(tmp_path / "s.bam", site_alleles(clf), _lineage(clf), depth=depth)

        assert clf.classify_from_bam(bam).haplogroup == expected

    @pytest.mark.parametrize(
        ("terminal_depth", "expected"), [(3, "R-L21"), (2, "R-S461")], ids=["at", "below"]
    )
    def test_terminal_sites_alone_below_the_threshold(
        self, tree, snp_db, tmp_path, terminal_depth, expected
    ) -> None:
        # R-L21's own two sites at depth 3 or 2, the rest of its lineage at 3: below
        # the threshold they are missing and the call falls back to the parent branch
        clf = _classifier(tree, snp_db, min_depth=self.MIN_DEPTH)
        alleles = site_alleles(clf)
        terminal = {pos: 1 for pos, _ in clf._node_to_snp_info["R-L21"]}
        rest = {pos: 1 for pos in _lineage(clf) if pos not in terminal}
        parts = [
            write_bam(tmp_path / "rest.bam", alleles, rest, depth=self.MIN_DEPTH),
            write_bam(tmp_path / "terminal.bam", alleles, terminal, depth=terminal_depth),
        ]
        merged = tmp_path / "merged.bam"
        pysam.merge("-f", str(merged), *[str(p) for p in parts])
        pysam.index(str(merged))

        assert clf.classify_from_bam(merged).haplogroup == expected


class TestBranchPValue:
    """--branch-p-value in ancient mode: a branch is contradicted below this chance."""

    # R-L21's lineage with two transversion sites of R-P297 called ancestral (a
    # transversion cannot be mistaken for damage, so the ancient filter ignores them)
    @staticmethod
    def _calls(clf: HaplogroupClassifier, flipped: list[int]) -> dict[int, int]:
        calls = _lineage(clf)
        calls.update(dict.fromkeys(flipped, 0))
        return calls

    @staticmethod
    def _transversions(clf: HaplogroupClassifier, node: str) -> list[int]:
        alleles = site_alleles(clf)
        return [pos for pos, _ in clf._node_to_snp_info[node] if is_transversion(*alleles[pos])]

    @pytest.mark.parametrize(
        ("scale", "expected"),
        [(1.01, "R-L389"), (1.0, "R-L21"), (0.99, "R-L21")],
        ids=["below", "at", "above"],
    )
    def test_threshold_equal_to_the_chance_keeps_the_call(
        self, tree, snp_db, tmp_path, scale, expected
    ) -> None:
        # `tail < branch_p_value` written `<=` drops R-L21 at exactly the chance of two
        # ancestral calls on R-P297, and the call moves to R-L389, the branch above it
        probe = _classifier(tree, snp_db, ancient_mode=True)
        calls = self._calls(probe, self._transversions(probe, "R-P297")[:2])
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(probe), {"S1": calls})
        scores = probe._score_haplogroups(probe._read_vcf_variants(vcf)[0])
        branch = scores["R-P297"]
        assert branch["ancestral"] == 2
        chance = binomial_tail(2, branch["derived"] + 2, BRANCH_ERROR_RATE)

        clf = _classifier(tree, snp_db, ancient_mode=True, branch_p_value=chance * scale)

        assert clf.classify(vcf).haplogroup == expected


class TestMinPathDerived:
    """--min-path-derived: the derived calls needed on the path of a call."""

    @pytest.mark.parametrize("bayesian", [False, True], ids=["heuristic", "bayesian"])
    def test_floor_at_and_above_the_path_count(self, tree, snp_db, tmp_path, bayesian) -> None:
        # `path_derived < min_path_derived` written `<=` (or the filter's `>=` as `>`)
        # drops a call whose path has exactly the floor's derived calls
        clf = _classifier(tree, snp_db, bayesian=bayesian)
        lineage = _lineage(clf)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": lineage})
        on_path = len(clf.lineage_sites("R-L21"))  # one position is shared by two nodes

        at = _classifier(tree, snp_db, bayesian=bayesian, min_path_derived=on_path).classify(vcf)
        above = _classifier(tree, snp_db, bayesian=bayesian, min_path_derived=on_path + 1).classify(
            vcf
        )

        assert (at.haplogroup, at.snp_stats.path_derived) == ("R-L21", on_path)
        assert (above.haplogroup, above.call_status) == ("NA", CALL_LOW_EVIDENCE)


class TestCredibleSet:
    """The smallest set whose mass reaches 0.95 stops at a mass of exactly 0.95."""

    def test_mass_exactly_at_the_threshold_stops_the_set(self, tree, snp_db) -> None:
        # 0.95 is the double 0.95, so the first haplogroup alone reaches the threshold;
        # `cumulative >= threshold` written `>` adds the second
        bayes = _classifier(tree, snp_db, bayesian=True)._bayesian_classifier

        assert bayes.get_credible_set([("A", 0.95), ("B", 0.05)], threshold=0.95) == ["A"]
        assert bayes.get_credible_set([("A", 0.5), ("B", 0.45), ("C", 0.05)]) == ["A", "B"]

    def test_mass_just_under_the_threshold_adds_the_next(self, tree, snp_db) -> None:
        bayes = _classifier(tree, snp_db, bayesian=True)._bayesian_classifier

        assert bayes.get_credible_set([("A", 0.94), ("B", 0.06)]) == ["A", "B"]


class TestDamageRescale:
    """--damage-rescale: a call is rescaled to quality x (1 - penalty) and compared to --min-quality."""

    @staticmethod
    def _usable(snp: SNP, genotype: int, quality: int, mode: str, tree, snp_db) -> bool:
        clf = _classifier(tree, snp_db, min_quality=20, damage_rescale=mode)
        variant = Variant("Y", 1, snp.ancestral, (snp.derived,), genotype=genotype, quality=quality)
        return clf._site_usable(snp, variant)

    @pytest.mark.parametrize(
        ("mode", "gq", "expected"),
        [
            ("moderate", 39, False),  # 39 x 0.5 = 19.5
            ("moderate", 40, True),  # 40 x 0.5 = 20.0, not below 20
            ("moderate", 41, True),
            ("aggressive", 79, False),  # 79 x 0.25 = 19.75
            ("aggressive", 80, True),  # 80 x 0.25 = 20.0
        ],
    )
    def test_derived_t_at_a_c_to_t_site(self, snps, tree, snp_db, mode, gq, expected) -> None:
        # `rescaled < min_quality` written `<=` drops the exact 20.0
        assert self._usable(snps["CT"], 1, gq, mode, tree, snp_db) is expected

    @pytest.mark.parametrize(("gq", "expected"), [(39, False), (40, True)])
    def test_ancestral_t_at_a_t_to_c_site(self, snps, tree, snp_db, gq, expected) -> None:
        # A8b: the penalty is for the change from the site's other allele to the call,
        # so an ancestral T at a T>C site (a derived C deaminated) is rescaled too;
        # taking the other allele as always the ancestral one leaves it unpenalised
        assert self._usable(snps["TC"], 0, gq, "moderate", tree, snp_db) is expected

    def test_transversion_is_not_rescaled(self, snps, tree, snp_db) -> None:
        assert self._usable(snps["CA"], 1, 20, "aggressive", tree, snp_db) is True


class TestAncientQualityDefault:
    """Task K7: `classify --ancient` alone sets --min-quality 0 (cli.py `_filter_options`)."""

    def test_gq_below_the_modern_default_is_kept(self, tree, snp_db, tmp_path) -> None:
        clf = _classifier(tree, snp_db)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)}, quality=5)

        def haplogroup(*extra: str) -> str:
            res = CliRunner().invoke(
                cli.main,
                [
                    "classify",
                    str(vcf),
                    "-t",
                    str(MINITREE_DIR / "tree.json"),
                    "-s",
                    str(MINITREE_DIR / "snps_grch38.csv"),
                    "-r",
                    "grch38",
                    "--format",
                    "tsv",
                    "--ancient",
                    *extra,
                ],
            )
            lines = [line for line in res.output.splitlines() if "\t" in line]
            return dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))["haplogroup"]

        assert haplogroup() == "R-L21"
        assert haplogroup("--min-quality", "20") == "NA"

    def test_the_relaxed_minimums_are_noted_on_stderr(self, tree, snp_db, tmp_path) -> None:
        """`classify --ancient` says on stderr which minimum it relaxed, to what and the
        option that overrides it, and says nothing about a minimum the user gave."""
        clf = _classifier(tree, snp_db)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)})

        def notes(*extra: str) -> list[str]:
            res = CliRunner().invoke(
                cli.main,
                [
                    "classify",
                    str(vcf),
                    "-t",
                    str(MINITREE_DIR / "tree.json"),
                    "-s",
                    str(MINITREE_DIR / "snps_grch38.csv"),
                    "-r",
                    "grch38",
                    "--ancient",
                    *extra,
                ],
            )
            assert res.exit_code == 0, res.output
            assert "ancient mode" not in res.stdout
            return [line for line in res.stderr.splitlines() if "ancient mode" in line]

        # From the defaults, so the note cannot go on naming a minimum that has changed
        depth = (
            f"min-depth={DEFAULTS.ancient_min_depth} for ancient mode (override with --min-depth)"
        )
        quality = (
            f"min-quality={DEFAULTS.ancient_min_quality} for ancient mode "
            "(override with --min-quality)"
        )
        both, depth_given, quality_given, neither = (
            notes(),
            notes("--min-depth", "1"),
            notes("--min-quality", "0"),
            notes("--min-depth", "1", "--min-quality", "0"),
        )
        assert [depth in both[0], quality in both[1], len(both)] == [True, True, 2]
        assert [quality in depth_given[0], len(depth_given)] == [True, 1]
        assert [depth in quality_given[0], len(quality_given)] == [True, 1]
        assert neither == []

    def test_the_note_names_the_minimums_in_force(
        self, tree, snp_db, tmp_path, monkeypatch
    ) -> None:
        """The note's numbers are the configured ancient minimums, whatever they are."""
        from dataclasses import replace

        from yallhap import cli_common

        monkeypatch.setattr(
            cli_common,
            "DEFAULTS",
            replace(DEFAULTS, ancient_min_depth=2, ancient_min_quality=5),
        )
        clf = _classifier(tree, snp_db)
        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": _lineage(clf)})
        res = CliRunner().invoke(
            cli.main,
            [
                "classify",
                str(vcf),
                "-t",
                str(MINITREE_DIR / "tree.json"),
                "-s",
                str(MINITREE_DIR / "snps_grch38.csv"),
                "-r",
                "grch38",
                "--ancient",
            ],
        )
        notes = [line for line in res.stderr.splitlines() if "ancient mode" in line]
        assert ["min-depth=2 " in notes[0], "min-quality=5 " in notes[1]] == [True, True]
