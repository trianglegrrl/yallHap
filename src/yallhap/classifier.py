"""
Y-chromosome haplogroup classification.

Two engines share one reader and one site filter: a heuristic that scores
branches by counts of derived and ancestral calls (after Yleaf and
pathPhynder), and a Bayesian engine (yallhap.bayesian) that computes
posteriors over the tree.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from itertools import groupby
from pathlib import Path
from typing import get_args

from yallhap._deprecation import warn_deprecated
from yallhap.ancient import DamageRescaleMode
from yallhap.bundle import bundle_of

# The result types and the heuristic engine live in yallhap.call and
# yallhap.heuristic; their names are still importable from here
from yallhap.call import CALL_LOW_EVIDENCE as CALL_LOW_EVIDENCE
from yallhap.call import CALL_NO_CALL as CALL_NO_CALL
from yallhap.call import CALL_OK as CALL_OK
from yallhap.call import POSTERIOR as POSTERIOR
from yallhap.call import SUPPORT_SCORE as SUPPORT_SCORE
from yallhap.call import HaplogroupCall as HaplogroupCall
from yallhap.call import QCScores as QCScores
from yallhap.call import SNPStats as SNPStats
from yallhap.config import DEFAULTS, check_min_posterior
from yallhap.errors import InputError
from yallhap.heuristic import A_MAJOR_CLADES as A_MAJOR_CLADES
from yallhap.heuristic import BRANCH_MIN_DERIVED as BRANCH_MIN_DERIVED
from yallhap.heuristic import BRANCH_MIN_DERIVED_RATIO as BRANCH_MIN_DERIVED_RATIO
from yallhap.heuristic import BRANCH_SUPPORT_K as BRANCH_SUPPORT_K
from yallhap.heuristic import _HeuristicEngine
from yallhap.heuristic import is_major_clade as is_major_clade
from yallhap.snp_table import load_for_tree
from yallhap.snps import (
    SNP,
    ReferenceGenome,
    SNPDatabase,
    check_chry_length,
    consistent_sites,
    snps_by_name,
)
from yallhap.tolerance import BRANCH_ERROR_RATE
from yallhap.tree import Node, Tree
from yallhap.vcf import Variant, VCFReader, merge_split_records

# Fewest derived calls on the path from the root to a called haplogroup, by engine.
# From the full-tree simulation (200 men, 0.1% of sites called, 1% error): a floor
# of 3 turns 108 of the heuristic's 173 off-lineage calls into NA at the cost of 15
# on-lineage ones, but costs the Bayesian engine 113 on-lineage calls to avoid 10
# off-lineage ones (its calls are ~88% on lineage at any floor). The Bayesian engine
# keeps its own guard: a call on the root is NA. Above 0.5% of sites called the
# floor changes almost nothing.
DEFAULT_MIN_PATH_DERIVED = 3
# Heuristic --ancient: a branch is contradicted below this chance (see yallhap.tolerance)
DEFAULT_BRANCH_P_VALUE = DEFAULTS.branch_p_value
DEFAULT_MIN_PATH_DERIVED_BAYESIAN = 1


def default_min_path_derived(bayesian: bool) -> int:
    """The evidence floor an engine uses when none is given."""
    return DEFAULT_MIN_PATH_DERIVED_BAYESIAN if bayesian else DEFAULT_MIN_PATH_DERIVED


# "coalescent" is the old name of the edge-length prior
PRIOR_TYPES = ("uniform", "edge-length", "coalescent")


class HaplogroupClassifier(_HeuristicEngine):
    """
    Classifier for Y-chromosome haplogroups.

    The default engine counts derived and ancestral calls on each branch and
    picks the deepest well-supported haplogroup (`_find_best_haplogroup`). With
    `bayesian=True` it computes posteriors over the tree instead, using allelic
    depths when the input has them.

    The heuristic engine's methods come from a private base, `yallhap.heuristic._HeuristicEngine`.
    """

    def __init__(
        self,
        tree: Tree,
        snp_db: SNPDatabase,
        reference: ReferenceGenome = DEFAULTS.reference,
        min_depth: int | None = None,
        min_quality: int | None = None,
        ancient_mode: bool = False,
        transversions_only: bool = False,
        damage_rescale: DamageRescaleMode = DEFAULTS.damage_rescale,
        bayesian: bool = False,
        error_rate: float = DEFAULTS.error_rate,
        damage_rate: float = DEFAULTS.damage_rate,
        prior_type: str = DEFAULTS.prior_type,
        branch_p_value: float = DEFAULT_BRANCH_P_VALUE,
        branch_error_rate: float = BRANCH_ERROR_RATE,
        min_path_derived: int | None = None,
        min_posterior: float = DEFAULTS.min_posterior,
    ):
        """
        Initialize classifier.

        Args:
            tree: YFull phylogenetic tree
            snp_db: SNP database with position mappings
            reference: Reference genome for position lookup
            min_depth: Minimum read depth to use a variant. Default (None): 10, or 1 for a
                VCF call that also has a genotype quality; 1 with ancient_mode. A value
                applies to every variant
            min_quality: Minimum genotype quality to use a variant. Default (None): 20, or 0
                for a VCF call that also has a depth; 0 with ancient_mode. A value applies
                to every variant
            ancient_mode: Enable ancient DNA damage filtering (C>T, G>A)
            transversions_only: Only use transversions (strictest ancient mode)
            damage_rescale: Quality score rescaling for potentially damaged variants
            bayesian: Use Bayesian posterior calculation with AD support
            error_rate: Sequencing error rate for Bayesian mode
            damage_rate: Ancient DNA damage rate for Bayesian mode
            prior_type: Prior type for Bayesian mode ("uniform" or "edge-length")
            branch_p_value: In heuristic ancient mode, a branch of the path from
                the root to a haplogroup is contradicted when the chance of its
                ancestral calls at branch_error_rate is below this; every
                haplogroup below a contradicted branch is dropped
            branch_error_rate: The error rate that test assumes (default 0.05)
            min_path_derived: Fewest derived calls on the path from the root to
                a called haplogroup; with fewer the result is NA, low_evidence.
                None: 3 for the heuristic, 1 for the Bayesian engine
            min_posterior: Least posterior a Bayesian call may have; a call with less
                steps up to the nearest ancestor that has it. 0 turns it off
        """
        if min_path_derived is None:
            min_path_derived = default_min_path_derived(bayesian)
        if min_path_derived < 1:
            raise InputError(f"min_path_derived must be at least 1, not {min_path_derived}")
        check_min_posterior(min_posterior)
        self.tree = tree
        self.snp_db = snp_db
        # Refuses a tree and SNP database from different bundles (see yallhap.bundle)
        self.bundle = bundle_of(
            [(tree.source_path, tree.sha256), (snp_db.source_path, snp_db.source_sha256)]
        )
        self.reference = reference
        default_depth, default_quality = DEFAULTS.filters(ancient_mode)
        self.min_depth = default_depth if min_depth is None else min_depth
        self.min_quality = default_quality if min_quality is None else min_quality
        # Damage rescaling works by pushing calls under the quality minimum, so with it
        # every call keeps the stricter defaults
        loose = damage_rescale == "none"
        self._paired_min_depth = (
            DEFAULTS.paired_min_depth if loose and min_depth is None else self.min_depth
        )
        self._paired_min_quality = (
            DEFAULTS.paired_min_quality if loose and min_quality is None else self.min_quality
        )
        self.ancient_mode = ancient_mode
        self.transversions_only = transversions_only
        self.damage_rescale = damage_rescale
        self.bayesian = bayesian
        self.error_rate = error_rate
        self.damage_rate = damage_rate
        self.prior_type = prior_type
        self.branch_p_value = branch_p_value
        self.branch_error_rate = branch_error_rate
        self.min_path_derived = min_path_derived
        self.min_posterior = min_posterior

        # Build position -> haplogroup mapping
        self._build_position_index()

        # Initialize Bayesian classifier if enabled
        self._bayesian_classifier = None
        if self.bayesian:
            from yallhap.bayesian import BayesianClassifier

            self._bayesian_classifier = BayesianClassifier(
                tree=tree,
                snp_db=snp_db,
                error_rate=error_rate,
                damage_rate=damage_rate,
                reference=reference,
                prior_type=prior_type,  # type: ignore
                site_filter=self._site_usable,
                snp_names=self._snp_name_to_snp,
                min_posterior=min_posterior,
            )

    def _build_position_index(self) -> None:
        """
        Build indices for SNP lookups.

        Creates:
        - _snp_name_to_snp: each name the tree lists -> its SNP (snps_by_name),
          which the Bayesian engine shares
        - _node_to_snp_info: Maps tree node → list of (position, snp_name) tuples
        """
        self._snp_name_to_snp = snps_by_name(self.snp_db, self.tree.snp_names(), self.reference)
        self._node_to_snp_info: dict[str, list[tuple[int, str]]] = {}

        # Build node → (position, snp_name) index from tree, one entry per site:
        # synonymous names (e.g. L21/M529/S145) are one observation, not three,
        # and a site whose synonyms disagree on polarity is not used at all
        self.polarity_conflicts: dict[str, list[int]] = {}
        for node in self.tree.iter_depth_first():
            named = [
                (snp_name, self._snp_name_to_snp[snp_name])
                for snp_group in node.snps
                # SNPs in tree can be comma-separated
                for snp_name in (part.strip() for part in snp_group.split(","))
                if snp_name in self._snp_name_to_snp
            ]
            sites, conflicts = consistent_sites(named, self.reference)
            if conflicts:
                self.polarity_conflicts[node.name] = conflicts
            if sites:
                self._node_to_snp_info[node.name] = [(pos, name) for pos, name, _ in sites]

        # Position -> (node, SNP) for every tree site, so scoring a sample
        # visits only the positions it has calls at, not the whole tree
        self._sites_at_pos: dict[int, list[tuple[str, SNP]]] = {}
        for node_name, snp_info in self._node_to_snp_info.items():
            for pos, snp_name in snp_info:
                self._sites_at_pos.setdefault(pos, []).append(
                    (node_name, self._snp_name_to_snp[snp_name])
                )

        if not self._node_to_snp_info and any(node.snps for node in self.tree.nodes.values()):
            raise InputError(
                f"No tree SNP has a {self.reference} position in the SNP database, so "
                f"nothing can be called. Check that -r matches the database (YBrowse "
                f"hg38 CSVs are grch38, hg19 CSVs grch37; t2t lifts from grch38)."
            )

    def classify_batch(
        self,
        vcf_path: Path | str,
        samples: list[str],
        threads: int | None = None,
        progress_callback: Callable[[], None] | None = None,
    ) -> list[HaplogroupCall]:
        """
        Classify multiple samples from a single VCF file.

        Opens the VCF once and reads all samples in a single pass, then
        classifies each sample exactly as classify() would: same filters,
        same allelic depths, same heuristic or Bayesian engine.

        Args:
            vcf_path: Path to VCF file
            samples: List of sample names to classify
            threads: Deprecated in 2.2, removed in 3.0 (Decision 13). Any value passed
                warns; samples are classified one after another whatever it is.
            progress_callback: Optional callback invoked after each sample is classified

        Returns:
            List of HaplogroupCall results, one per sample (in input order)
        """
        if threads is not None:
            # Classifying holds the GIL: 4 threads took 46.95 s against 39.9 s for 1 (F5)
            warn_deprecated(
                "HaplogroupClassifier.classify_batch(threads=)",
                "it runs one sample after another whatever its value",
            )
        sample_variants = self.read_batch(vcf_path, samples)
        results = []
        for s in samples:
            results.append(self._classify_variants(sample_variants[s], s))
            if progress_callback:
                progress_callback()
        return results

    def read_batch(self, vcf_path: Path | str, samples: list[str]) -> dict[str, dict[int, Variant]]:
        """
        Read several samples' filtered variants in one pass, by sample then position.

        Classifiers that share depth and quality filters can classify the same
        batch with classify_variants, so a VCF is read once for many engines.
        Samples with the same call at a site share one Variant (treat them as
        read-only), and each distinct call is converted and filtered once.
        """
        return read_batches([self], vcf_path, samples)[0]

    def classify_variants(self, variants: dict[int, Variant], sample_name: str) -> HaplogroupCall:
        """Classify one sample's variants as read by read_batch."""
        return self._classify_variants(variants, sample_name)

    @property
    def reference_data(self) -> dict[str, object]:
        """Which reference files this classifier uses, for the record in each result."""
        return {
            "bundle": self.bundle,
            "yfull_release": self.tree.release,
            "tree_sha256": self.tree.sha256,
            "snp_db": self.snp_db.source_name,
            "snp_db_sha256": self.snp_db.source_sha256,
            "snp_db_lifted_from": self.snp_db.lifted_from,
            "t2t_chains": dict(self.snp_db.lift_chains),
        }

    def classify(
        self,
        vcf_path: Path | str,
        sample: str | None = None,
    ) -> HaplogroupCall:
        """
        Classify a sample's Y-chromosome haplogroup.

        Args:
            vcf_path: Path to VCF file
            sample: Sample name (optional, uses first if not specified)

        Returns:
            HaplogroupCall with classification result
        """
        return self._classify_variants(*self._read_vcf_variants(vcf_path, sample))

    def classify_from_bam(
        self,
        bam_path: Path | str,
        min_base_quality: int = DEFAULTS.min_base_quality,
        min_mapping_quality: int = DEFAULTS.min_mapping_quality,
    ) -> HaplogroupCall:
        """
        Classify a sample's Y-chromosome haplogroup directly from BAM file.

        This method reads allele depths directly from BAM pileup at known
        SNP positions, without requiring pre-called VCF. This is particularly
        useful for ancient DNA where variant calling may miss low-coverage
        positions.

        Args:
            bam_path: Path to BAM file (must be indexed with .bai)
            min_base_quality: Minimum base quality to count (default 20)
            min_mapping_quality: Minimum mapping quality to count (default 20)

        Returns:
            HaplogroupCall with classification result
        """
        return self._classify_bam_variants(
            *self.read_bam_variants(bam_path, min_base_quality, min_mapping_quality)
        )

    def _classify_bam_variants(
        self, variants: dict[int, Variant], sample_name: str
    ) -> HaplogroupCall:
        """Classify a pileup from read_bam_variants, keeping the sites with min_depth reads."""
        kept = {p: v for p, v in variants.items() if v.depth is None or v.depth >= self.min_depth}
        return self._classify_variants(kept, sample_name)

    def read_bam_variants(
        self,
        bam_path: Path | str,
        min_base_quality: int = 20,
        min_mapping_quality: int = 20,
    ) -> tuple[dict[int, Variant], str]:
        """
        Pile up a BAM at the tree's sites, before the depth filter.

        Each site is read for every allele the tree's SNPs there use, so a
        position shared by SNPs with different derived alleles (C>A and C>T)
        gives one Variant whose alts are all of them; each SNP is then scored
        against its own alleles, as with a multi-allelic VCF record.

        Returns:
            (position -> Variant, sample name from the BAM read groups)
        """
        from yallhap.bam import BAMReader

        with BAMReader(
            bam_path,
            min_base_quality=min_base_quality,
            min_mapping_quality=min_mapping_quality,
        ) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"BAM {bam_path}")
            return reader.get_variants_at_snp_positions(self._bam_alleles()), reader.sample

    def _bam_alleles(self) -> dict[int, list[str]]:
        """Position -> every allele the tree's SNPs there use, upper case, first SNP's ancestral first."""
        positions: dict[int, list[str]] = {}
        for snp_info in self._node_to_snp_info.values():
            for pos, snp_name in snp_info:
                snp = self._snp_name_to_snp[snp_name]
                alleles = positions.setdefault(pos, [])
                for allele in (snp.ancestral.upper(), snp.derived.upper()):
                    if allele not in alleles:
                        alleles.append(allele)
        return positions

    def lineage_sites(self, haplogroup: str) -> list[tuple[int, SNP]]:
        """
        Evidence sites on the path from the root to a haplogroup.

        A sample of that haplogroup should be derived at every one of them.
        """
        return [
            (pos, self._snp_name_to_snp[name])
            for node in self.tree.path_to_root(haplogroup)
            for pos, name in self._node_to_snp_info.get(node, [])
        ]

    def _classify_variants(
        self,
        variants: dict[int, Variant],
        sample_name: str,
    ) -> HaplogroupCall:
        """Classify one sample's filtered variants with the configured engine."""
        if self.bayesian and self._bayesian_classifier is not None:
            return self._classify_bayesian(variants, sample_name)

        haplogroup_scores = self._score_haplogroups(variants)
        best_hg, confidence, qc_scores = self._find_best_haplogroup(haplogroup_scores)
        if best_hg == "NA":
            return self._no_call(
                sample_name,
                SUPPORT_SCORE,
                self._na_status(haplogroup_scores),
                alternatives=self._get_alternatives(haplogroup_scores, "NA"),
            )
        # Fewer derived calls on the chosen path than the floor: one or two stray
        # calls (an error, a contaminant read) don't place a sample. The choice
        # itself is not changed: dropping shallow candidates instead hands the call
        # to a deeper one whose path is the same backbone plus one stray call.
        # The rejected call's counts and the candidates stay in the result.
        if self._below_floor(best_hg, haplogroup_scores):
            return self._no_call(
                sample_name,
                SUPPORT_SCORE,
                CALL_LOW_EVIDENCE,
                alternatives=self._get_alternatives(haplogroup_scores, "NA"),
                snp_stats=self._snp_stats(best_hg, haplogroup_scores),
            )

        path = self.tree.path_from_root(best_hg) if best_hg in self.tree else []
        defining_snps: list[str] = []
        if best_hg in self.tree:
            defining_snps = list(self.tree.get(best_hg).snps)

        return HaplogroupCall(
            sample=sample_name,
            haplogroup=best_hg,
            confidence=confidence,
            qc_scores=qc_scores,
            path=path,
            defining_snps=defining_snps,
            alternatives=self._get_alternatives(haplogroup_scores, best_hg),
            snp_stats=self._snp_stats(best_hg, haplogroup_scores),
            reference=self.reference,
            tree_version=self.tree.version_string,
            reference_data=self.reference_data,
            stopped_above=self._stopped_above(best_hg, haplogroup_scores),
        )

    def _stopped_above(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> str | None:
        """
        The deepest single-site branch below a call whose one site is derived.

        The heuristic does not call a branch with one site (BRANCH_MIN_DERIVED; only
        its fallback can, when no candidate has 2 derived calls with backbone 0.7 or
        more), so a sample derived there is called at the branch above. The search goes down from
        the call through branches with no ancestral call, so a branch the sample
        contradicts on the way (a stray call on another lineage) is never named; the
        result is a descendant of the call that no ancestral call separates from it.
        Of several such branches the deepest wins, ties in depth go to the first by
        name. The cost is the size of the reachable subtree, not of the whole tree.
        """
        best: Node | None = None
        stack = [self.tree.get(haplogroup)]
        while stack:
            node = stack.pop()
            for child_name in node.children_names:
                child = self.tree.get(child_name)
                counts = scores.get(child.name)  # no entry: a branch with no sites
                if counts is None:
                    stack.append(child)
                    continue
                if counts["ancestral"]:
                    continue
                single_derived = (
                    len(self._node_to_snp_info.get(child.name, ())) == 1 and counts["derived"] == 1
                )
                if single_derived and (
                    best is None or (-child.depth, child.name) < (-best.depth, best.name)
                ):
                    best = child
                stack.append(child)
        return None if best is None else best.name

    def _classify_bayesian(
        self,
        variants: dict[int, Variant],
        sample_name: str,
    ) -> HaplogroupCall:
        """
        Classify using Bayesian posterior calculation.

        Uses the BayesianClassifier to compute true posteriors with
        allelic depth support.

        Args:
            variants: Dict of position -> Variant
            sample_name: Sample identifier

        Returns:
            HaplogroupCall with Bayesian posteriors
        """
        if self._bayesian_classifier is None:
            raise RuntimeError("Bayesian classifier not initialized")

        # Without a derived call at any tree site nothing places the sample: the
        # posterior is the prior, or sits on the root at ~1.0 once some site is
        # ancestral. Neither is a call. (A tree with no SNP names has no sites
        # here; the Bayesian engine then takes them from the database.)
        scores = self._score_haplogroups(variants, damage_filter=False)
        if self._sites_at_pos and not any(counts["derived"] for counts in scores.values()):
            return self._no_call(sample_name, POSTERIOR)

        posteriors = self._bayesian_classifier.compute_posteriors(
            variants, is_ancient=self.ancient_mode
        )
        if not posteriors:
            return self._no_call(sample_name, POSTERIOR, self._na_status(scores))

        # The call backs off from the most probable node until the posterior puts
        # MIN_LINEAGE_POSTERIOR on its lineage, then until its clade holds min_posterior
        # and its own branch isn't contested;
        # its confidence is its clade's mass.
        # The root holds the prior mass of every branch the data doesn't reach,
        # so a root call says only that the sample is a man; a call with fewer
        # derived calls on its path than the floor places him no better. (A tree
        # with no SNP names has no sites to count, so only the root rule applies.)
        contested = self._bayesian_classifier.contested_branches(
            posteriors, variants, is_ancient=self.ancient_mode
        )
        best_hg, best_prob = self._bayesian_classifier.lineage_call(posteriors, contested=contested)
        if best_hg == self.tree.root.name or self._below_floor(best_hg, scores):
            return self._no_call(
                sample_name,
                POSTERIOR,
                CALL_LOW_EVIDENCE,
                alternatives=posteriors[:5],
                snp_stats=self._snp_stats(best_hg, scores),
            )

        credible_set = self._bayesian_classifier.get_credible_set(posteriors, threshold=0.95)

        # Build path
        path = self.tree.path_from_root(best_hg) if best_hg in self.tree else []

        # Get defining SNPs
        defining_snps: list[str] = []
        if best_hg in self.tree:
            defining_snps = list(self.tree.get(best_hg).snps)

        # The five most probable other regions
        alternatives = [(hg, p) for hg, p in posteriors if hg != best_hg][:5]

        # The same branch and path counts as the heuristic reports, without its
        # ancient damage filter: this engine models damage in the likelihood
        stats = self._snp_stats(best_hg, scores)

        return HaplogroupCall(
            sample=sample_name,
            haplogroup=best_hg,
            confidence=best_prob,
            confidence_type=POSTERIOR,
            path=path,
            defining_snps=defining_snps,
            alternatives=alternatives,
            snp_stats=stats,
            reference=self.reference,
            tree_version=self.tree.version_string,
            reference_data=self.reference_data,
            posterior=best_prob,
            credible_set_95=credible_set,
        )

    def _below_floor(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> bool:
        """Fewer than min_path_derived derived calls on the path to a haplogroup.

        A tree with no SNP names has no sites to count, so the floor doesn't apply.
        """
        return (
            bool(self._sites_at_pos)
            and self._snp_stats(haplogroup, scores).path_derived < self.min_path_derived
        )

    @staticmethod
    def _na_status(scores: dict[str, dict[str, int]]) -> str:
        """Why a result is NA: no derived call at all, or too little to place the sample.

        Calls heuristic ancient mode set aside as possible damage count as derived
        here: the sample had them, they just weren't trusted.
        """
        has_derived = any(
            counts.get("derived", 0) + counts.get("damage", 0) for counts in scores.values()
        )
        return CALL_LOW_EVIDENCE if has_derived else CALL_NO_CALL

    def _no_call(
        self,
        sample_name: str,
        confidence_type: str,
        status: str = CALL_NO_CALL,
        alternatives: list[tuple[str, float]] | None = None,
        snp_stats: SNPStats | None = None,
    ) -> HaplogroupCall:
        """
        The result for a sample the engine cannot place (see HaplogroupCall.call_status).

        A low_evidence result keeps the evidence: the rejected call's counts in
        snp_stats and the candidates in alternative_calls.
        """
        return HaplogroupCall(
            sample=sample_name,
            haplogroup="NA",
            confidence=0.0,
            confidence_type=confidence_type,
            call_status=status,
            alternatives=alternatives or [],
            snp_stats=snp_stats or SNPStats(),
            reference=self.reference,
            tree_version=self.tree.version_string,
            reference_data=self.reference_data,
        )

    def _passes_filters(self, variant: Variant) -> bool:
        """Apply the depth, quality and SNP-only filters shared by every entry point."""
        min_depth, min_quality = self._filters_for(variant)
        if variant.depth is not None and variant.depth < min_depth:
            return False
        if variant.quality is not None and variant.quality < min_quality:
            return False
        return variant.is_snp

    def _read_vcf_variants(
        self, vcf_path: Path | str, sample: str | None = None
    ) -> tuple[dict[int, Variant], str]:
        """
        One sample's chrY calls at the tree's sites that pass the filters, by position.

        classify_variants on them gives classify()'s call. Returns (variants, the
        sample's name: `sample`, or the VCF's first).
        """
        with VCFReader(vcf_path, sample) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            variants: dict[int, Variant] = {}
            by_position = groupby(reader.iter_variants(self._sites_at_pos), lambda v: v.position)
            for position, records in by_position:
                variant = merge_split_records(records)
                if variant is not None and self._passes_filters(variant):
                    variants[position] = variant
            return variants, reader.sample


def _join_records(
    records: list[list[tuple[Variant, list[str]]]],
) -> list[tuple[Variant, list[str]]]:
    """The calls of one position's records as one record's (see merge_split_records)."""
    if len(records) == 1:
        return records[0]
    calls: dict[str, list[Variant]] = {}
    for groups in records:
        for variant, names in groups:
            for name in names:
                calls.setdefault(name, []).append(variant)
    # Samples with the same records share one joined Variant, as they do for one record
    same: dict[tuple[int, ...], tuple[list[Variant], list[str]]] = {}
    for name, variants in calls.items():
        same.setdefault(tuple(map(id, variants)), (variants, []))[1].append(name)
    joined = ((merge_split_records(variants), names) for variants, names in same.values())
    return [(variant, names) for variant, names in joined if variant is not None]


def read_batches(
    classifiers: Sequence[HaplogroupClassifier], vcf_path: Path | str, samples: list[str]
) -> list[dict[str, dict[int, Variant]]]:
    """
    One read of a VCF for several classifiers: each gets what its read_batch would give.

    The classifiers must share a tree, SNP database and reference (so the same sites);
    their depth and quality filters may differ. Each record is converted once and each
    distinct call filtered once per classifier, so the cost of a second filter setting
    is a dictionary entry per kept call, not a second pass over the VCF.
    """
    if not classifiers:
        return []
    first = classifiers[0]
    for other in classifiers[1:]:
        same = (other.tree is first.tree, other.snp_db is first.snp_db)
        if not all(same) or other.reference != first.reference:
            raise ValueError(
                "read_batches needs classifiers on one tree, SNP database and reference"
            )
    out: list[dict[str, dict[int, Variant]]] = [{s: {} for s in samples} for _ in classifiers]
    with VCFReader(vcf_path) as reader:
        check_chry_length(reader.y_contig_length, first.reference, f"VCF {vcf_path}")
        records = reader.iter_sample_calls(samples, first._sites_at_pos)
        for _, at_position in groupby(records, lambda groups: groups[0][0].position):
            for variant, names in _join_records(list(at_position)):
                for clf, sample_variants in zip(classifiers, out, strict=True):
                    if clf._passes_filters(variant):
                        for name in names:
                            sample_variants[name][variant.position] = variant
    return out


def classify(
    input_path: Path | str,
    tree: Tree | Path | str,
    snp_db: SNPDatabase | Path | str,
    *,
    reference: ReferenceGenome = DEFAULTS.reference,
    sample: str | None = None,
    ancient: bool = False,
    transversions_only: bool = False,
    damage_rescale: DamageRescaleMode = DEFAULTS.damage_rescale,
    min_depth: int | None = None,
    min_quality: int | None = None,
    bayesian: bool = False,
    prior: str = DEFAULTS.prior_type,
    error_rate: float = DEFAULTS.error_rate,
    damage_rate: float = DEFAULTS.damage_rate,
    branch_p_value: float = DEFAULT_BRANCH_P_VALUE,
    branch_error_rate: float = BRANCH_ERROR_RATE,
    min_path_derived: int | None = None,
    min_posterior: float = DEFAULTS.min_posterior,
) -> HaplogroupCall:
    """
    Classify one sample from a VCF or BAM, with the defaults of `yallhap classify`.

    To classify many samples, build one HaplogroupClassifier and reuse it:
    loading the tree and SNP database takes far longer than a classification.

    Args:
        input_path: Indexed VCF, or indexed BAM (by its .bam extension)
        tree: YFull tree, or the path of its JSON file
        snp_db: SNP database, or the path of its CSV file (see SNPDatabase.load;
            only the SNPs the tree names are loaded, see yallhap.snp_table). For
            reference="t2t" it must hold T2T positions, as ybrowse_snps_t2t.csv
            from 'yallhap download --t2t' does.
        reference: Reference genome of the input: grch37, grch38 or t2t
        sample: Sample name in a multi-sample VCF (default: the first)
        ancient: Ancient DNA mode
        transversions_only: Use transversions only
        damage_rescale: Quality rescaling for damage-like calls
        min_depth: Minimum read depth (default 10, or 1 for a VCF call with a GQ; 1 with ancient)
        min_quality: Minimum GQ (default 20, or 0 for a VCF call with a depth; 0 with ancient)
        bayesian: Use the Bayesian engine
        prior: Bayesian prior, "uniform" or "edge-length"
        error_rate: Sequencing error rate for the Bayesian engine
        damage_rate: Damage rate for the Bayesian engine
        branch_p_value: In heuristic ancient mode, a branch of the called path
            is contradicted when the chance of its ancestral calls at
            branch_error_rate is below this (default 0.001)
        branch_error_rate: The error rate that test assumes (default 0.05)
        min_path_derived: Fewest derived calls on the path to a called
            haplogroup; with fewer the result is NA, low_evidence. None: 3 for
            the heuristic, 1 for the Bayesian engine
        min_posterior: Least posterior a Bayesian call may have; a call with less
            steps up to the nearest ancestor that has it. 0 turns it off

    Returns:
        HaplogroupCall with classification result
    """
    for name, value, allowed in (
        ("reference", reference, get_args(ReferenceGenome)),
        ("damage_rescale", damage_rescale, get_args(DamageRescaleMode)),
        ("prior", prior, PRIOR_TYPES),
    ):
        if value not in allowed:
            raise InputError(f"{name} must be one of {', '.join(allowed)}; got {value!r}")

    tree_obj = tree if isinstance(tree, Tree) else Tree.from_json(tree)
    classifier = HaplogroupClassifier(
        tree=tree_obj,
        snp_db=snp_db if isinstance(snp_db, SNPDatabase) else load_for_tree(snp_db, tree_obj),
        reference=reference,
        min_depth=min_depth,
        min_quality=min_quality,
        ancient_mode=ancient,
        transversions_only=transversions_only,
        damage_rescale=damage_rescale,
        bayesian=bayesian,
        prior_type=prior,
        error_rate=error_rate,
        damage_rate=damage_rate,
        branch_p_value=branch_p_value,
        branch_error_rate=branch_error_rate,
        min_path_derived=min_path_derived,
        min_posterior=min_posterior,
    )

    if Path(input_path).suffix.lower() == ".bam":
        return classifier.classify_from_bam(input_path)
    return classifier.classify(input_path, sample)
