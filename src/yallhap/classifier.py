"""
Y-chromosome haplogroup classification.

Two engines share one reader and one site filter: a heuristic that scores
branches by counts of derived and ancestral calls (after Yleaf and
pathPhynder), and a Bayesian engine (yallhap.bayesian) that computes
posteriors over the tree.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import replace
from functools import cached_property
from pathlib import Path
from typing import get_args

import numpy as np

from yallhap._deprecation import warn_deprecated
from yallhap.ancient import DamageRescaleMode
from yallhap.batch_read import read_batches as read_batches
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
from yallhap.calls import NO_CALL, CallTable, SampleCalls, TableFilter
from yallhap.config import DEFAULTS, check_min_posterior
from yallhap.damage_evidence import damage_rate_is_low
from yallhap.engine import ArrayEngine, BranchScores, SiteHits, SiteOutcome
from yallhap.errors import InputError
from yallhap.fast_vcf import read_calls
from yallhap.filters import CallFilter
from yallhap.heuristic import A_MAJOR_CLADES as A_MAJOR_CLADES
from yallhap.heuristic import BRANCH_MIN_DERIVED as BRANCH_MIN_DERIVED
from yallhap.heuristic import BRANCH_MIN_DERIVED_RATIO as BRANCH_MIN_DERIVED_RATIO
from yallhap.heuristic import BRANCH_SUPPORT_K as BRANCH_SUPPORT_K
from yallhap.heuristic import _HeuristicEngine
from yallhap.heuristic import is_major_clade as is_major_clade
from yallhap.sharing import OneAtATime
from yallhap.site_index import Array, flatten, tree_sites
from yallhap.snp_table import TableDatabase, load_for_tree
from yallhap.snps import (
    SNP,
    ReferenceGenome,
    SNPDatabase,
    check_chry_length,
)
from yallhap.stored_index import StoredIndex
from yallhap.stored_index import compute as compute_index
from yallhap.tolerance import BRANCH_ERROR_RATE
from yallhap.tree import Node, Tree
from yallhap.vcf import Variant, VCFReader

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
# Samples classify_batch reads in one pass, and the distinct calls kept between reads:
# both only bound memory
SAMPLES_AT_ONCE = 500
MAX_DISTINCT_CALLS = 1_000_000


def default_min_path_derived(bayesian: bool) -> int:
    """The evidence floor an engine uses when none is given."""
    return DEFAULT_MIN_PATH_DERIVED_BAYESIAN if bayesian else DEFAULT_MIN_PATH_DERIVED


# "coalescent" is the old name of the edge-length prior
PRIOR_TYPES = ("uniform", "edge-length", "coalescent")


class HaplogroupClassifier(OneAtATime, _HeuristicEngine):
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
            min_depth: Minimum read depth (default 10; 1 in ancient mode; 3, well-covered BAM)
            min_quality: Minimum genotype quality to use a variant (default 20; 0 with
                ancient_mode). With neither given, no ancient_mode and no damage_rescale, a
                VCF call with both a depth and a genotype quality needs one read and any
                quality, in a sample where at least half of such calls meet 10 and 20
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
        # Damage rescaling works by pushing calls under the minimums, so they stay with it
        loose = min_depth is None and min_quality is None and not ancient_mode
        paired = loose and damage_rescale == "none"
        bam_loose = min_depth is None and not ancient_mode
        self._filter = CallFilter(self.min_depth, self.min_quality, paired, bam_loose)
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
                snp_names=self._snp_names,
                min_posterior=min_posterior,
            )
        self._build_position_index()
        self._start_sharing()

    def _snp_names(self) -> dict[str, SNP]:
        """The tree's SNPs by name, for the Bayesian engine."""
        return self._snp_name_to_snp

    def _build_position_index(self) -> None:
        """
        Index the tree's evidence sites (yallhap.site_index), one per branch and position.

        Synonymous names (e.g. L21/M529/S145) are one observation, not three, and a site
        whose synonyms disagree on polarity is not used at all (polarity_conflicts).
        """
        self._tree_names_snps = any(node.snps for node in self.tree.nodes.values())
        stored = None
        if isinstance(self.snp_db, TableDatabase):
            stored = self.snp_db.stored_index(self.tree, self.reference)
        if stored is None:
            stored = self._work_out_index()
        self.polarity_conflicts = stored.conflicts
        self._index = stored.index
        # Every read looks positions up: made here, not in the first one
        _ = self._index.at
        self._tree_arrays = stored.tree
        self._tree_version = self.tree.version_string
        if not len(self._index.site_node) and self._tree_names_snps:
            raise InputError(
                f"No tree SNP has a {self.reference} position in the SNP database, so "
                f"nothing can be called. Check that -r matches the database (YBrowse "
                f"hg38 CSVs are grch38, hg19 CSVs grch37; t2t lifts from grch38)."
            )

    def _work_out_index(self) -> StoredIndex:
        """The index from the tree and the SNP database, when no table holds it."""
        markers = self.snp_db.markers(self.tree, self.reference)
        sites = flatten(self.tree, *tree_sites(self.tree, markers))
        # A tree that names no SNPs (a test fixture) has no sites to count. The Bayesian
        # engine then takes its branches' SNPs from the database, for its likelihood only
        if self._bayesian_classifier is not None and not self._tree_names_snps:
            from_database = self._bayesian_classifier.database_sites()
            sites = flatten(self.tree, from_database, sites.conflicts)
        return compute_index(self.tree, sites)

    def _new_call_table(self) -> None:
        """Start an empty table of distinct calls, and the engine and filter that read it."""
        self._table = CallTable()
        self._engine = ArrayEngine(self._index, self._tree_arrays, self._table, self._judge)
        self._table_filter = TableFilter(self._table, self._filter)

    def _judge(self, variant: Variant, pair: tuple[str, str]) -> SiteOutcome:
        """What a call says at a site with these alleles, to the engine in use."""
        snp = SNP("", ancestral=pair[0], derived=pair[1])
        setattr(snp, f"position_{self.reference}", variant.position)
        if self._bayesian_classifier is None:
            return self._site_outcome(snp, variant, self.ancient_mode)
        # The counts reported beside a Bayesian call have no damage filter: that engine
        # models damage in its likelihood
        evidence = self._bayesian_classifier.site_evidence(snp, variant, self.ancient_mode)
        return replace(
            self._site_outcome(snp, variant, damage_filter=False),
            log_likelihood=evidence.log_likelihood,
            derived=evidence.derived_count,
            ancestral=evidence.ancestral_count,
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
        results = []
        with self._lock, VCFReader(vcf_path) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            distinct = list(dict.fromkeys(samples))
            for start in range(0, len(distinct), SAMPLES_AT_ONCE):
                for calls, sample in self._read_calls(
                    reader, distinct[start : start + SAMPLES_AT_ONCE]
                ):
                    results.append(self._classify_calls(calls, sample))
                    if progress_callback:
                        progress_callback()
        by_sample = dict(zip(distinct, results, strict=True))
        return [by_sample[s] for s in samples]

    def _read_calls(
        self, reader: VCFReader, samples: list[str]
    ) -> Iterator[tuple[SampleCalls, str]]:
        """Several samples' filtered calls from one pass over an open VCF."""
        if len(self._table) > MAX_DISTINCT_CALLS:
            self._new_call_table()
        grid = read_calls(reader, samples, self._index, self._table)
        # Only the positions the file has, a sample to a row, so each sample's calls lie together
        rows = np.flatnonzero((grid >= 0).any(axis=1))
        by_sample = np.ascontiguousarray(grid[rows].T)
        del grid
        for numbers, sample in zip(by_sample, samples, strict=True):
            called = numbers >= 0
            calls = SampleCalls(
                rows[called], numbers[called].astype(np.int64), self._table, self._index
            )
            yield self._table_filter.keep(calls), sample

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
        with self._lock:
            return self._classify_calls(self._as_calls(variants), sample_name)

    def _as_calls(self, variants: dict[int, Variant]) -> SampleCalls:
        """One sample's variants as numbers in the table of distinct calls."""
        if len(self._table) > MAX_DISTINCT_CALLS:
            self._new_call_table()
        numbers = np.full(len(self._index.positions), NO_CALL, dtype=np.int32)
        for pos, variant in variants.items():
            row = self._index.at.get(pos)
            if row is not None:
                numbers[row] = self._table.add(variant)
        return SampleCalls.of(numbers, self._table, self._index)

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
        with self._lock:
            return self._classify_calls(*self._read_vcf_calls(vcf_path, sample))

    def classify_from_bam(
        self,
        bam_path: Path | str,
        min_base_quality: int = DEFAULTS.min_base_quality,
        min_mapping_quality: int = DEFAULTS.min_mapping_quality,
        threads: int = 1,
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
            threads: Those past the first decompress the BAM (up to 4 of them), which
                about halves the time a large BAM takes. The call is the same.

        Returns:
            HaplogroupCall with classification result
        """
        with self._lock:
            return self._classify_bam_calls(
                *self._read_bam_calls(bam_path, min_base_quality, min_mapping_quality, threads)
            )

    def _classify_bam_calls(self, calls: SampleCalls, sample_name: str) -> HaplogroupCall:
        """Classify a pileup from _read_bam_calls, keeping the sites with enough reads."""
        table = calls.table.variants
        deep = self._filter.bam_deep(table, calls.numbers.tolist())
        kept = calls.where(np.fromiter(deep, dtype=bool, count=len(table)))
        return self._classify_calls(kept, sample_name)

    def read_bam_variants(
        self,
        bam_path: Path | str,
        min_base_quality: int = 20,
        min_mapping_quality: int = 20,
        threads: int = 1,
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
        with self._lock:
            calls, sample = self._read_bam_calls(
                bam_path, min_base_quality, min_mapping_quality, threads
            )
            return calls.variants(), sample

    def _read_bam_calls(
        self,
        bam_path: Path | str,
        min_base_quality: int,
        min_mapping_quality: int,
        threads: int = 1,
    ) -> tuple[SampleCalls, str]:
        """read_bam_variants' calls, as numbers."""
        from yallhap.bam import BAMReader
        from yallhap.fast_bam import read_bam_calls

        if len(self._table) > MAX_DISTINCT_CALLS:
            self._new_call_table()
        with BAMReader(
            bam_path,
            min_base_quality=min_base_quality,
            min_mapping_quality=min_mapping_quality,
        ) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"BAM {bam_path}")
            numbers = read_bam_calls(reader, self._index, self._site_alleles, self._table, threads)
            return SampleCalls.of(numbers, self._table, self._index), reader.sample

    def _classify_calls(self, calls: SampleCalls, sample_name: str) -> HaplogroupCall:
        """Classify one sample's filtered calls with the configured engine."""
        hits = self._engine.hits(calls)
        if self._bayesian_classifier is not None:
            return self._classify_bayesian(hits, sample_name)

        haplogroup_scores = self._engine.scores(
            hits, damage_rate_is_low if self.ancient_mode else None
        )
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
            tree_version=self._tree_version,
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
                single_derived = self._n_sites(child.name) == 1 and counts["derived"] == 1
                if single_derived and (
                    best is None or (-child.depth, child.name) < (-best.depth, best.name)
                ):
                    best = child
                stack.append(child)
        return None if best is None else best.name

    def _classify_bayesian(
        self,
        hits: SiteHits,
        sample_name: str,
    ) -> HaplogroupCall:
        """
        Classify using Bayesian posterior calculation.

        Uses the BayesianClassifier to compute true posteriors with
        allelic depth support.

        Args:
            hits: The sites the sample has calls at
            sample_name: Sample identifier

        Returns:
            HaplogroupCall with Bayesian posteriors
        """
        if self._bayesian_classifier is None:
            raise RuntimeError("Bayesian classifier not initialized")

        # Without a derived call at any tree site nothing places the sample: the
        # posterior is the prior, or sits on the root at ~1.0 once some site is
        # ancestral. Neither is a call.
        # A tree with no SNP names has no counts, only a likelihood.
        scores = self._engine.scores(hits, None) if self._tree_names_snps else BranchScores.none()
        if self._tree_names_snps and not any(counts["derived"] for counts in scores.values()):
            return self._no_call(sample_name, POSTERIOR)

        evidence = self._engine.evidence(hits)
        posteriors = self._engine.posteriors(evidence, self._log_prior)

        # The call backs off from the most probable node until the posterior puts
        # MIN_LINEAGE_POSTERIOR on its lineage, then until its clade holds min_posterior
        # and its own branch isn't contested;
        # its confidence is its clade's mass.
        # The root holds the prior mass of every branch the data doesn't reach,
        # so a root call says only that the sample is a man; a call with fewer
        # derived calls on its path than the floor places him no better. (A tree
        # with no SNP names has no sites to count, so only the root rule applies.)
        contested = self._engine.contested(evidence, self.tree.path_to_root(posteriors[0][0]))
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
            tree_version=self._tree_version,
            reference_data=self.reference_data,
            posterior=best_prob,
            credible_set_95=credible_set,
        )

    @cached_property
    def _log_prior(self) -> Array:
        if self._bayesian_classifier is None:
            raise RuntimeError("Bayesian classifier not initialized")
        return np.array(self._bayesian_classifier.log_prior(), dtype=np.float64)

    def _below_floor(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> bool:
        """Fewer than min_path_derived derived calls on the path to a haplogroup.

        A tree with no SNP names has no sites to count, so the floor doesn't apply.
        """
        return (
            self._tree_names_snps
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
            tree_version=self._tree_version,
            reference_data=self.reference_data,
        )

    def _read_vcf_variants(
        self, vcf_path: Path | str, sample: str | None = None
    ) -> tuple[dict[int, Variant], str]:
        """
        One sample's chrY calls at the tree's sites that pass the filters, by position.

        classify_variants on them gives classify()'s call. Returns (variants, the
        sample's name: `sample`, or the VCF's first).
        """
        calls, name = self._read_vcf_calls(vcf_path, sample)
        return calls.variants(), name

    def _read_vcf_calls(
        self, vcf_path: Path | str, sample: str | None = None
    ) -> tuple[SampleCalls, str]:
        """_read_vcf_variants' calls, as numbers."""
        with VCFReader(vcf_path, sample) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            return next(self._read_calls(reader, [reader.sample]))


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
        min_depth: Minimum read depth (default 10; 1 with ancient; 3, well-covered BAM)
        min_quality: Minimum genotype quality (default 20; 0 with ancient). With neither
            given, see HaplogroupClassifier for VCF calls that have both fields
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
