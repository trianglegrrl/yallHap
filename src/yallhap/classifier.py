"""
Y-chromosome haplogroup classification.

Two engines share one reader and one site filter: a heuristic that scores
branches by counts of derived and ancestral calls (after Yleaf and
pathPhynder), and a Bayesian engine (yallhap.bayesian) that computes
posteriors over the tree.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import InitVar, dataclass, field
from pathlib import Path
from typing import get_args

from yallhap import __version__
from yallhap._deprecation import NO_REPLACEMENT, warn_deprecated
from yallhap.ancient import DamageRescaleMode, apply_damage_rescale
from yallhap.bundle import bundle_of
from yallhap.damage_evidence import (
    COUNT,
    SAMPLE_DECIDES,
    SET_ASIDE,
    Verdict,
    damage_rate_is_low,
    read_support,
    reads_vouch,
)
from yallhap.snps import (
    SNP,
    ReferenceGenome,
    SNPDatabase,
    check_chry_length,
    consistent_sites,
)
from yallhap.tolerance import BRANCH_ERROR_RATE, binomial_tail
from yallhap.tree import Node, Tree
from yallhap.vcf import Variant, VCFReader

# Derived calls a branch needs before it can be called on its own evidence; a
# branch with fewer SNPs needs all of them. Placeholder until the C1 re-run sets it.
BRANCH_SUPPORT_K = 3
# A branch is never called on fewer derived calls than this: one stray call
# (sequencing error, damage) would otherwise move a sample onto any 1-SNP branch
BRANCH_MIN_DERIVED = 2
# Share of called SNPs on the branch that must be derived (so any ancestral call
# rejects a branch with fewer than 10 called SNPs)
BRANCH_MIN_DERIVED_RATIO = 0.9


# What HaplogroupCall.confidence is: the heuristic's support score (a geometric
# mean of consistency ratios, not a probability) or the Bayesian posterior
SUPPORT_SCORE = "support_score"
POSTERIOR = "posterior"

# A call's status: a call, NA with derived calls too few or too inconsistent
# to place the sample, or NA with no derived call at any tree site
CALL_OK = "ok"
CALL_LOW_EVIDENCE = "low_evidence"
CALL_NO_CALL = "no_call"

# Fewest derived calls on the path from the root to a called haplogroup, by engine.
# From the full-tree simulation (200 men, 0.1% of sites called, 1% error): a floor
# of 3 turns 108 of the heuristic's 173 off-lineage calls into NA at the cost of 15
# on-lineage ones, but costs the Bayesian engine 113 on-lineage calls to avoid 10
# off-lineage ones (its calls are ~88% on lineage at any floor). The Bayesian engine
# keeps its own guard: a call on the root is NA. Above 0.5% of sites called the
# floor changes almost nothing.
DEFAULT_MIN_PATH_DERIVED = 3
# Heuristic --ancient: a branch is contradicted below this chance (see yallhap.tolerance)
DEFAULT_BRANCH_P_VALUE = 0.001
DEFAULT_MIN_PATH_DERIVED_BAYESIAN = 1


def default_min_path_derived(bayesian: bool) -> int:
    """The evidence floor an engine uses when none is given."""
    return DEFAULT_MIN_PATH_DERIVED_BAYESIAN if bayesian else DEFAULT_MIN_PATH_DERIVED


# "coalescent" is the old name of the edge-length prior
PRIOR_TYPES = ("uniform", "edge-length", "coalescent")


@dataclass
class SNPStats:
    """
    Counts of the tree's sites behind a call, the same in both engines.

    informative_tested, derived, ancestral, missing: sites of the called
        haplogroup's own branch
    path_tested, path_derived, path_ancestral, path_missing: sites of every
        branch from the root down to the called haplogroup, its own included
    filtered_damage: calls on that path the ancient-mode damage filter set
        aside (heuristic engine only; they are counted as missing)
    """

    informative_tested: int = 0
    derived: int = 0
    ancestral: int = 0
    missing: int = 0
    filtered_damage: int = 0
    path_tested: int = 0
    path_derived: int = 0
    path_ancestral: int = 0
    path_missing: int = 0

    @property
    def total_called(self) -> int:
        return self.derived + self.ancestral


@dataclass
class QCScores:
    """
    The heuristic engine's consistency ratios; None when they don't apply
    (Bayesian calls and no-calls).

    qc1_backbone: share of called branches on the path whose derived calls are
        at least their ancestral ones; 0.5 when no branch on the path is called
    qc2_terminal: share of the called branch's called sites that are derived
    qc3_path: share of called ancestors inside the call's major clade (found on
        the tree) whose derived calls are at least their ancestral ones; 1.0 when
        there is no such ancestor, as for a call at a major clade or at a backbone
        node above every major clade
    """

    qc1_backbone: float | None = None
    qc2_terminal: float | None = None
    qc3_path: float | None = None


@dataclass
class HaplogroupCall:
    """
    Result of haplogroup classification.

    Attributes:
        sample: Sample identifier
        haplogroup: Called haplogroup name
        confidence: Confidence in the call [0-1]: see confidence_type
        confidence_type: "support_score" (heuristic: the geometric mean of the
            three QC ratios, not a probability) or "posterior" (Bayesian)
        qc_scores: The heuristic's consistency ratios
        path: Path from root to called haplogroup
        defining_snps: SNPs that define the called haplogroup
        alternatives: Other candidates, with their posterior (Bayesian) or the
            share of their called sites that are derived (heuristic)
        snp_stats: Site counts for the called branch and the called path
        reference: Reference genome used
        tree_version: Version of phylogenetic tree used
        posterior: True Bayesian posterior probability (when using --bayesian)
        credible_set_95: 95% credible set of haplogroups (when using --bayesian)
        log_likelihood: Deprecated in 2.2, removed in 3.0 (Decision 22); never set,
            so always None unless a caller passes it
        reference_data: Which reference files produced the call (release, sha256s)
        call_status: "ok"; "low_evidence" (NA: derived calls too few, fewer than
            min_path_derived on the chosen call's path, or too inconsistent to
            place the sample); or "no_call" (NA: no derived call at any tree site)
        stopped_above: Heuristic engine only: the deepest single-site branch below
            the call whose one site is derived and that no ancestral call separates
            from the call, which the single-site floor (BRANCH_MIN_DERIVED) kept
            the call from reaching; None when there is
            none, and always None for Bayesian calls and no-calls
    """

    sample: str
    haplogroup: str
    confidence: float
    confidence_type: str = SUPPORT_SCORE
    qc_scores: QCScores = field(default_factory=QCScores)
    path: list[str] = field(default_factory=list)
    defining_snps: list[str] = field(default_factory=list)
    alternatives: list[tuple[str, float]] = field(default_factory=list)
    snp_stats: SNPStats = field(default_factory=SNPStats)
    reference: str = ""
    tree_version: str = ""
    posterior: float | None = None
    credible_set_95: list[str] = field(default_factory=list)
    log_likelihood: InitVar[float | None] = None
    reference_data: dict[str, object] = field(default_factory=dict)
    call_status: str = CALL_OK
    stopped_above: str | None = None
    _log_likelihood: float | None = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self, log_likelihood: float | None) -> None:
        if log_likelihood is not None:
            warn_deprecated("HaplogroupCall.log_likelihood", NO_REPLACEMENT, stacklevel=4)
        self._log_likelihood = log_likelihood

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON output."""
        alternative_score = "posterior" if self.confidence_type == POSTERIOR else "derived_ratio"
        result = {
            "yallhap_version": __version__,
            "sample": self.sample,
            "haplogroup": self.haplogroup,
            "call_status": self.call_status,
            "stopped_above": self.stopped_above,
            "confidence": self.confidence,
            "confidence_type": self.confidence_type,
            "reference": self.reference,
            "tree_version": self.tree_version,
            "reference_data": self.reference_data,
            "snp_stats": {
                "informative_tested": self.snp_stats.informative_tested,
                "derived": self.snp_stats.derived,
                "ancestral": self.snp_stats.ancestral,
                "missing": self.snp_stats.missing,
                "path_tested": self.snp_stats.path_tested,
                "path_derived": self.snp_stats.path_derived,
                "path_ancestral": self.snp_stats.path_ancestral,
                "path_missing": self.snp_stats.path_missing,
                "filtered_damage": self.snp_stats.filtered_damage,
            },
            "quality_scores": {
                "qc1_backbone": self.qc_scores.qc1_backbone,
                "qc2_terminal": self.qc_scores.qc2_terminal,
                "qc3_path": self.qc_scores.qc3_path,
            },
            "path": self.path,
            "defining_snps": self.defining_snps,
            "alternative_calls": [
                {"haplogroup": hg, alternative_score: score} for hg, score in self.alternatives
            ],
        }

        # Bayesian results always carry both fields, a no-call as null and []
        if self.posterior is not None or self.confidence_type == POSTERIOR:
            result["posterior"] = self.posterior
        if self.credible_set_95 or self.confidence_type == POSTERIOR:
            result["credible_set_95"] = self.credible_set_95
        if self._log_likelihood is not None:
            result["log_likelihood"] = self._log_likelihood

        return result


def _get_log_likelihood(call: HaplogroupCall) -> float | None:
    warn_deprecated("HaplogroupCall.log_likelihood", NO_REPLACEMENT)
    return call._log_likelihood


def _set_log_likelihood(call: HaplogroupCall, value: float | None) -> None:
    warn_deprecated("HaplogroupCall.log_likelihood", NO_REPLACEMENT)
    call._log_likelihood = value


# Decision 22: the attribute warns when read or set; the constructor argument when given.
# Set after the class, since the dataclass takes the name for its InitVar
_LOG_LIKELIHOOD = property(_get_log_likelihood, _set_log_likelihood)
setattr(HaplogroupCall, "log_likelihood", _LOG_LIKELIHOOD)  # noqa: B010 (mypy: not a field)


# The major clades: the single-letter haplogroups B to T, and the A lineages,
# which YFull names A00, A0, A1a and A1b1.
A_MAJOR_CLADES = frozenset({"A00", "A0", "A1a", "A1b1"})


def is_major_clade(name: str) -> bool:
    """
    Whether a tree node is a major clade (B to T, or one of the A lineages).

    Some major clades contain others (F holds G to T, K holds L to T, P holds Q and R),
    so the nearest one on a call's path is the one QC3 stops at: R for an R call, not P
    or K. A backbone node above every major clade (BT, CT, CF, DE, ...) has none.
    """
    return (len(name) == 1 and "B" <= name <= "T") or name in A_MAJOR_CLADES


def _same_clade_ancestors(path: list[str]) -> list[str]:
    """
    The ancestors of path[0] inside its major clade, the clade's own node included.

    path runs from the node up to the root. A node that is a major clade, or that
    sits above every major clade, has none.
    """
    for i, name in enumerate(path):
        if is_major_clade(name):
            return path[1 : i + 1]
    return []


class HaplogroupClassifier:
    """
    Classifier for Y-chromosome haplogroups.

    The default engine counts derived and ancestral calls on each branch and
    picks the deepest well-supported haplogroup (`_find_best_haplogroup`). With
    `bayesian=True` it computes posteriors over the tree instead, using allelic
    depths when the input has them.
    """

    def __init__(
        self,
        tree: Tree,
        snp_db: SNPDatabase,
        reference: ReferenceGenome = "grch38",
        min_depth: int = 1,
        min_quality: int = 20,
        ancient_mode: bool = False,
        transversions_only: bool = False,
        damage_rescale: DamageRescaleMode = "none",
        bayesian: bool = False,
        error_rate: float = 0.001,
        damage_rate: float = 0.1,
        prior_type: str = "uniform",
        branch_p_value: float = DEFAULT_BRANCH_P_VALUE,
        branch_error_rate: float = BRANCH_ERROR_RATE,
        min_path_derived: int | None = None,
    ):
        """
        Initialize classifier.

        Args:
            tree: YFull phylogenetic tree
            snp_db: SNP database with position mappings
            reference: Reference genome for position lookup
            min_depth: Minimum read depth to use variant
            min_quality: Minimum genotype quality to use variant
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
        """
        if min_path_derived is None:
            min_path_derived = default_min_path_derived(bayesian)
        if min_path_derived < 1:
            raise ValueError(f"min_path_derived must be at least 1, not {min_path_derived}")
        self.tree = tree
        self.snp_db = snp_db
        # Refuses a tree and SNP database from different bundles (see yallhap.bundle)
        self.bundle = bundle_of(
            [(tree.source_path, tree.sha256), (snp_db.source_path, snp_db.source_sha256)]
        )
        self.reference = reference
        self.min_depth = min_depth
        self.min_quality = min_quality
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
            )

    def _build_position_index(self) -> None:
        """
        Build indices for SNP lookups.

        Creates:
        - _snp_name_to_pos: Maps SNP name → position
        - _snp_name_to_snp: Maps SNP name → SNP object (for correct allele lookup)
        - _node_to_snp_info: Maps tree node → list of (position, snp_name) tuples
        """
        self._snp_name_to_pos: dict[str, int] = {}
        self._snp_name_to_snp: dict[str, SNP] = {}
        self._node_to_snp_info: dict[str, list[tuple[int, str]]] = {}

        # Build SNP name → position and SNP name → SNP indices
        for snp in self.snp_db:
            pos = snp.get_position(self.reference)
            if pos is not None:
                # Index by primary name and aliases
                self._snp_name_to_pos[snp.name] = pos
                self._snp_name_to_snp[snp.name] = snp
                for alias in snp.aliases:
                    self._snp_name_to_pos[alias] = pos
                    self._snp_name_to_snp[alias] = snp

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
            raise ValueError(
                f"No tree SNP has a {self.reference} position in the SNP database, so "
                f"nothing can be called. Check that -r matches the database (YBrowse "
                f"hg38 CSVs are grch38, hg19 CSVs grch37; t2t lifts from grch38)."
            )

    def classify_batch(
        self,
        vcf_path: Path | str,
        samples: list[str],
        threads: int = 1,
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
            threads: Number of parallel threads for classification (default: 1)
            progress_callback: Optional callback invoked after each sample is classified

        Returns:
            List of HaplogroupCall results, one per sample (in input order)
        """
        sample_variants = self.read_batch(vcf_path, samples)

        def classify_one(sample_name: str) -> HaplogroupCall:
            return self._classify_variants(sample_variants[sample_name], sample_name)

        if threads <= 1:
            results = []
            for s in samples:
                results.append(classify_one(s))
                if progress_callback:
                    progress_callback()
            return results

        from concurrent.futures import ThreadPoolExecutor, as_completed

        results_dict: dict[str, HaplogroupCall] = {}
        with ThreadPoolExecutor(max_workers=threads) as executor:
            futures = {executor.submit(classify_one, s): s for s in samples}
            for future in as_completed(futures):
                results_dict[futures[future]] = future.result()
                if progress_callback:
                    progress_callback()
        return [results_dict[s] for s in samples]

    def read_batch(self, vcf_path: Path | str, samples: list[str]) -> dict[str, dict[int, Variant]]:
        """
        Read several samples' filtered variants in one pass, by sample then position.

        Classifiers that share depth and quality filters can classify the same
        batch with classify_variants, so a VCF is read once for many engines.
        """
        sample_variants: dict[str, dict[int, Variant]] = {s: {} for s in samples}
        with VCFReader(vcf_path) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            for by_sample in reader.iter_sample_variants(samples, self._sites_at_pos):
                for name, variant in by_sample.items():
                    if self._passes_filters(variant):
                        sample_variants[name][variant.position] = variant
        return sample_variants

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
        variants: dict[int, Variant] = {}
        with VCFReader(vcf_path, sample) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            actual_sample = reader.sample
            for variant in reader.iter_variants(self._sites_at_pos):
                if self._passes_filters(variant):
                    variants[variant.position] = variant

        return self._classify_variants(variants, actual_sample)

    def classify_from_bam(
        self,
        bam_path: Path | str,
        min_base_quality: int = 20,
        min_mapping_quality: int = 20,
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
        variants, sample_name = self.read_bam_variants(
            bam_path, min_base_quality, min_mapping_quality
        )

        # Apply depth filter (BAM variants already passed quality filter)
        filtered_variants: dict[int, Variant] = {}
        for pos, variant in variants.items():
            if variant.depth is not None and variant.depth < self.min_depth:
                continue
            filtered_variants[pos] = variant

        return self._classify_variants(filtered_variants, sample_name)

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

        The heuristic never calls a branch with one site (BRANCH_MIN_DERIVED), so a
        sample derived there is called at the branch above. The walk goes down from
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
        # MIN_LINEAGE_POSTERIOR on its lineage; its confidence is its clade's mass.
        # The root holds the prior mass of every branch the data doesn't reach,
        # so a root call says only that the sample is a man; a call with fewer
        # derived calls on its path than the floor places him no better. (A tree
        # with no SNP names has no sites to count, so only the root rule applies.)
        best_hg, best_prob = self._bayesian_classifier.lineage_call(posteriors)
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
        if variant.depth is not None and variant.depth < self.min_depth:
            return False
        if variant.quality is not None and variant.quality < self.min_quality:
            return False
        return variant.is_snp

    def _read_variants(self, vcf_path: Path | str, sample: str | None) -> dict[int, Variant]:
        """Read filtered Y-chromosome variants for one sample, indexed by position."""
        with VCFReader(vcf_path, sample) as reader:
            check_chry_length(reader.y_contig_length, self.reference, f"VCF {vcf_path}")
            return {
                v.position: v
                for v in reader.iter_variants(self._sites_at_pos)
                if self._passes_filters(v)
            }

    def _score_haplogroups(
        self, variants: dict[int, Variant], damage_filter: bool | None = None
    ) -> dict[str, dict[str, int]]:
        """
        Count each branch's derived, ancestral and missing sites for a sample.

        Every tree site starts as missing; only the positions the sample has
        calls at are visited, each moving its sites to derived or ancestral.
        Sites are matched to SNPs by name, so several SNPs can share a position.

        With damage_filter (by default, in ancient mode), a call deamination
        could have produced stays missing and is counted under "damage", unless
        yallhap.damage_evidence vouches for it: a derived call with unanimous
        reads, or, for calls without read counts, any derived call in a sample
        whose damage is clearly low. The Bayesian engine's counts turn the filter
        off: it models damage in its likelihood.

        Returns {haplogroup: {"derived": n, "ancestral": n, "missing": n, "damage": n}}
        """
        if damage_filter is None:
            damage_filter = self.ancient_mode
        scores, set_aside, exposed = self._count_sites(variants, damage_filter)
        if set_aside and damage_rate_is_low(*self._damage_estimate(scores, set_aside, exposed)):
            return self._count_set_aside(scores, set_aside)
        return scores

    def _count_sites(
        self, variants: dict[int, Variant], damage_filter: bool
    ) -> tuple[dict[str, dict[str, int]], dict[str, int], dict[str, int]]:
        """
        The per-site pass of _score_haplogroups: the scores before the sample's damage
        rate is tested, plus, per branch, the derived calls set aside for the sample to
        decide and the damage trials (_is_damage_trial).
        """
        scores = {
            node_name: {"derived": 0, "ancestral": 0, "missing": len(snp_info), "damage": 0}
            for node_name, snp_info in self._node_to_snp_info.items()
        }
        # Per branch, for calls without read counts: damage-like derived calls set
        # aside, and ancestral calls at sites where damage could fake a derived one
        set_aside: dict[str, int] = {}
        exposed: dict[str, int] = {}

        for pos, variant in variants.items():
            sites = self._sites_at_pos.get(pos)
            called = variant.called_allele
            if sites is None or called is None:
                continue
            for node_name, snp in sites:
                if not self._site_usable(snp, variant):
                    continue
                if called not in (snp.derived, snp.ancestral):
                    # Discordant genotype - neither ancestral nor derived
                    continue
                # Ancient DNA filter: a call that deamination (C>T, G>A) could
                # have produced from the other allele is treated as missing,
                # unless the data vouch for it (H1b, yallhap.damage_evidence)
                is_derived = called == snp.derived
                if damage_filter:
                    verdict = self._damage_verdict(snp, variant, called)
                    if verdict != COUNT:
                        scores[node_name]["damage"] += 1
                        if verdict == SAMPLE_DECIDES:
                            set_aside[node_name] = set_aside.get(node_name, 0) + 1
                        continue
                counts = scores[node_name]
                counts["derived" if is_derived else "ancestral"] += 1
                counts["missing"] -= 1
                if damage_filter and self._is_damage_trial(snp, variant, called):
                    exposed[node_name] = exposed.get(node_name, 0) + 1
        return scores, set_aside, exposed

    def _damage_verdict(self, snp: SNP, variant: Variant, called: str) -> Verdict:
        """
        Under ancient mode's damage filter, whether a call counts (COUNT), is set
        aside (SET_ASIDE), or is set aside unless the sample's damage proves low
        (SAMPLE_DECIDES). A derived call with read counts is decided by its reads alone.
        """
        if not self._is_damage_like(snp, called):
            return COUNT
        if called != snp.derived:
            return SET_ASIDE
        reads = read_support(snp, variant)
        if reads is None:
            return SAMPLE_DECIDES
        return COUNT if reads_vouch(*reads) else SET_ASIDE

    def _is_damage_trial(self, snp: SNP, variant: Variant, called: str) -> bool:
        """An ancestral call, without read counts, at a site where damage could fake a derived one."""
        return (
            called == snp.ancestral
            and self._is_damage_like(snp, snp.derived)
            and read_support(snp, variant) is None
        )

    @staticmethod
    def _damage_estimate(
        scores: dict[str, dict[str, int]], set_aside: dict[str, int], exposed: dict[str, int]
    ) -> tuple[int, int]:
        """
        (hits, trials) for the sample's damage-like rate, taken on branches with no
        counted derived call and an ancestral call that is not itself a trial. Each
        derived call set aside there for the sample to decide is a hit; each damage
        trial (_is_damage_trial) a miss. A branch chosen by a trial would join the
        estimate when that site is undamaged and leave it when the site is damaged,
        biasing the rate low.
        """
        hits = trials = 0
        for node_name, counts in scores.items():
            if counts["derived"] == 0 and counts["ancestral"] - exposed.get(node_name, 0) >= 1:
                hit = set_aside.get(node_name, 0)
                hits += hit
                trials += hit + exposed.get(node_name, 0)
        return hits, trials

    @staticmethod
    def _count_set_aside(
        scores: dict[str, dict[str, int]], set_aside: dict[str, int]
    ) -> dict[str, dict[str, int]]:
        """The scores with each branch's set-aside derived calls counted as derived."""
        counted = {}
        for node_name, counts in scores.items():
            n = set_aside.get(node_name, 0)
            counted[node_name] = {
                **counts,
                "derived": counts["derived"] + n,
                "missing": counts["missing"] - n,
                "damage": counts["damage"] - n,
            }
        return counted

    def _snp_stats(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> SNPStats:
        """Site counts for a called haplogroup's own branch and for its whole path."""
        if haplogroup not in self.tree:
            return SNPStats()
        empty = {"derived": 0, "ancestral": 0, "missing": 0, "damage": 0}
        branch = scores.get(haplogroup, empty)
        on_path = [scores.get(name, empty) for name in self.tree.path_to_root(haplogroup)]
        path = {key: sum(counts[key] for counts in on_path) for key in empty}
        return SNPStats(
            informative_tested=branch["derived"] + branch["ancestral"] + branch["missing"],
            derived=branch["derived"],
            ancestral=branch["ancestral"],
            missing=branch["missing"],
            filtered_damage=path["damage"],
            path_tested=path["derived"] + path["ancestral"] + path["missing"],
            path_derived=path["derived"],
            path_ancestral=path["ancestral"],
            path_missing=path["missing"],
        )

    def _site_usable(self, snp: SNP, variant: Variant) -> bool:
        """
        Decide whether an observed site may be used as evidence, in either engine.

        Applies --transversions-only and --damage-rescale. The ancient-mode
        damage filter stays heuristic-only: the Bayesian engine models damage
        in its likelihood instead.
        """
        from yallhap.ancient import is_transversion

        if self.transversions_only and not is_transversion(snp.ancestral, snp.derived):
            return False
        called = variant.called_allele
        if (
            self.damage_rescale != "none"
            and variant.quality is not None
            and called in (snp.ancestral, snp.derived)
        ):
            # A derived call is penalised by its change from the ancestral allele, as
            # before. An ancestral call is penalised only when it could be damage: a
            # derived C deaminated to an ancestral T (at a T>C site), or G to A
            rescaled: float = variant.quality
            if called == snp.derived:
                rescaled = apply_damage_rescale(
                    variant.quality, snp.ancestral, called, mode=self.damage_rescale
                )
            elif self._is_damage_like(snp, called):
                rescaled = apply_damage_rescale(
                    variant.quality, snp.derived, called, mode=self.damage_rescale
                )
            if rescaled < self.min_quality:
                return False
        return True

    def _is_damage_like(self, snp: SNP, called: str) -> bool:
        """
        Check if a call could be deamination of the site's other allele.

        C>T (G>A on the other strand) can fake a derived T/A at a C>T or G>A
        SNP, and fake an ancestral T/A at a T>C or A>G SNP.
        """
        other = snp.ancestral if called == snp.derived else snp.derived
        return (other, called) in {("C", "T"), ("G", "A")}

    def _find_best_haplogroup(
        self,
        haplogroup_scores: dict[str, dict[str, int]],
    ) -> tuple[str, float, QCScores]:
        """
        Find the best haplogroup assignment (the heuristic engine).

        1. Candidates are the haplogroups with a derived call and a confidence
           above 0, the geometric mean of QC1-QC3. Ancient mode drops those whose
           path is contradicted (`_path_contradicted`).
        2. The first non-empty tier is kept: fully supported branches, then
           looser backbone and derived-count thresholds, then confidence >= 0.5,
           then every candidate.
        3. Of those, the call has the most ancestors with 3 or more derived
           calls, then the greatest depth, then the most derived calls.

        Returns (haplogroup, confidence, qc_scores); "NA" when no candidate is left.
        """
        # Find all candidate haplogroups with derived calls
        candidates: list[tuple[str, float, QCScores, SNPStats]] = []

        for hg, scores in haplogroup_scores.items():
            if hg not in self.tree:
                continue

            # Must have at least some derived calls
            if scores["derived"] == 0:
                continue

            total = scores["derived"] + scores["ancestral"]
            if total == 0:
                continue

            # Calculate QC2: terminal marker consistency (derived ratio)
            qc2 = scores["derived"] / total

            # Calculate QC3: path consistency
            qc3 = self._calculate_path_score(hg, haplogroup_scores)

            # Calculate QC1: backbone consistency
            qc1 = self._calculate_backbone_score(hg, haplogroup_scores)

            # Combined confidence (geometric mean)
            confidence = (qc1 * qc2 * qc3) ** (1 / 3) if qc1 > 0 and qc2 > 0 and qc3 > 0 else 0

            if confidence > 0:
                qc = QCScores(qc1_backbone=qc1, qc2_terminal=qc2, qc3_path=qc3)
                stats = SNPStats(
                    informative_tested=total + scores["missing"],
                    derived=scores["derived"],
                    ancestral=scores["ancestral"],
                    missing=scores["missing"],
                )
                candidates.append((hg, confidence, qc, stats))

        # Ancient mode tolerates the ancestral calls that errors produce: a branch
        # is contradicted only when its ancestral calls are improbable at the error
        # rate. A count would grow with a branch's length, so backbone branches with
        # hundreds of sites would drop every candidate below them.
        if self.ancient_mode:
            candidates = [
                c for c in candidates if not self._path_contradicted(c[0], haplogroup_scores)
            ]

        if not candidates:
            return "NA", 0.0, QCScores()

        # Step 2: progressively looser thresholds on the backbone score (path
        # consistency, which filters out wrong lineages) and the derived count
        def filter_candidates(cands: list, min_backbone: float, min_derived: int) -> list:
            return [
                c
                for c in cands
                if (c[2].qc1_backbone or 0.0) >= min_backbone and c[3].derived >= min_derived
            ]

        # A branch is fully supported when it has as many derived calls as it can
        # offer (up to BRANCH_SUPPORT_K) and is consistent; short branches therefore
        # need every called SNP derived. Fall back to the count tiers when none is.
        def branch_supported(c: tuple[str, float, QCScores, SNPStats]) -> bool:
            n_positions = len(self._node_to_snp_info.get(c[0], ()))
            needed = max(BRANCH_MIN_DERIVED, min(BRANCH_SUPPORT_K, n_positions))
            return (
                (c[2].qc1_backbone or 0.0) >= 0.9
                and c[3].derived >= needed
                and (c[2].qc2_terminal or 0.0) >= BRANCH_MIN_DERIVED_RATIO
            )

        # Try strict thresholds first, then relax
        selected = (
            [c for c in candidates if branch_supported(c)]
            or filter_candidates(candidates, 0.9, 5)
            or filter_candidates(candidates, 0.9, 3)
            or filter_candidates(candidates, 0.8, 3)
            or filter_candidates(candidates, 0.8, 2)
            or filter_candidates(candidates, 0.7, 2)
            or [c for c in candidates if c[1] >= 0.5]
            or candidates
        )

        # Step 3: a deep haplogroup with no evidence in its ancestors is likely a
        # false positive, so lineage support ranks before depth
        def score_lineage_support(hg: str) -> int:
            """Count how many ancestors have derived calls."""
            path = list(self.tree.path_to_root(hg))
            support = 0
            for ancestor in path[1:]:  # Skip the haplogroup itself
                if ancestor in haplogroup_scores and haplogroup_scores[ancestor]["derived"] >= 3:
                    support += 1
            return support

        # Add lineage support to selection criteria
        selected.sort(
            key=lambda c: (
                score_lineage_support(c[0]),  # lineage support - PRIMARY
                self.tree.get(c[0]).depth,  # depth - SECONDARY
                c[3].derived,  # derived count - TERTIARY
            ),
            reverse=True,
        )

        # Return the best candidate
        best_hg, best_confidence, best_qc, _ = selected[0]
        return best_hg, best_confidence, best_qc

    def _path_contradicted(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> bool:
        """Whether some branch from the root down to a haplogroup has too many ancestral calls."""
        for name in self.tree.path_to_root(haplogroup):
            counts = scores.get(name)
            if not counts or not counts["ancestral"]:
                continue
            called = counts["derived"] + counts["ancestral"]
            if (
                binomial_tail(counts["ancestral"], called, self.branch_error_rate)
                < self.branch_p_value
            ):
                return True
        return False

    def _calculate_path_score(self, haplogroup: str, scores: dict[str, dict[str, int]]) -> float:
        """
        QC3: share of called ancestors inside the call's major clade that are
        mostly derived.

        The major clade is found on the tree (the nearest node at or above the
        call that is a major clade), not by a letter in the name, so IJK and
        HIJK do not count for an I call, nor DE for an E call.
        """
        matching = 0
        total = 0
        for ancestor in _same_clade_ancestors(self.tree.path_to_root(haplogroup)):
            counts = scores.get(ancestor)
            if not counts or counts["derived"] + counts["ancestral"] == 0:
                continue
            total += 1
            if counts["derived"] >= counts["ancestral"]:
                matching += 1
        return matching / total if total > 0 else 1.0

    def _calculate_backbone_score(
        self, haplogroup: str, scores: dict[str, dict[str, int]]
    ) -> float:
        """
        QC1: share of called branches on the path, the call's own included,
        whose derived calls are at least their ancestral ones.
        """
        matching = 0
        total = 0
        for node_name in self.tree.path_to_root(haplogroup):
            counts = scores.get(node_name)
            if not counts or counts["derived"] + counts["ancestral"] == 0:
                continue
            total += 1
            if counts["derived"] >= counts["ancestral"]:
                matching += 1
        return matching / total if total > 0 else 0.5

    def _get_alternatives(
        self, scores: dict[str, dict[str, int]], best_hg: str
    ) -> list[tuple[str, float]]:
        """
        Other branches most of whose called sites are derived, with that share.

        The call's own ancestors are left out: they are part of the call, not
        alternatives to it.
        """
        on_path = set(self.tree.path_to_root(best_hg)) if best_hg in self.tree else {best_hg}
        alternatives: list[tuple[str, float]] = []

        for hg, hg_scores in scores.items():
            if hg in on_path:
                continue

            total = hg_scores["derived"] + hg_scores["ancestral"]
            if total == 0:
                continue

            derived_ratio = hg_scores["derived"] / total
            if derived_ratio > 0.5:  # Only include reasonable alternatives
                alternatives.append((hg, round(derived_ratio, 3)))

        alternatives.sort(key=lambda x: x[1], reverse=True)

        return alternatives[:5]  # Return top 5 alternatives


def classify(
    input_path: Path | str,
    tree: Tree | Path | str,
    snp_db: SNPDatabase | Path | str,
    *,
    reference: ReferenceGenome = "grch38",
    sample: str | None = None,
    ancient: bool = False,
    transversions_only: bool = False,
    damage_rescale: DamageRescaleMode = "none",
    min_depth: int | None = None,
    min_quality: int | None = None,
    bayesian: bool = False,
    prior: str = "uniform",
    error_rate: float = 0.001,
    damage_rate: float = 0.1,
    branch_p_value: float = DEFAULT_BRANCH_P_VALUE,
    branch_error_rate: float = BRANCH_ERROR_RATE,
    min_path_derived: int | None = None,
) -> HaplogroupCall:
    """
    Classify one sample from a VCF or BAM, with the defaults of `yallhap classify`.

    To classify many samples, build one HaplogroupClassifier and reuse it:
    loading the tree and SNP database takes far longer than a classification.

    Args:
        input_path: Indexed VCF, or indexed BAM (by its .bam extension)
        tree: YFull tree, or the path of its JSON file
        snp_db: SNP database, or the path of its CSV file (see SNPDatabase.load).
            For reference="t2t" it must hold T2T positions, as
            ybrowse_snps_t2t.csv from 'yallhap download --t2t' does.
        reference: Reference genome of the input: grch37, grch38 or t2t
        sample: Sample name in a multi-sample VCF (default: the first)
        ancient: Ancient DNA mode
        transversions_only: Use transversions only
        damage_rescale: Quality rescaling for damage-like calls
        min_depth: Minimum read depth (default 10; 1 with ancient)
        min_quality: Minimum genotype quality (default 20; 0 with ancient)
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

    Returns:
        HaplogroupCall with classification result
    """
    for name, value, allowed in (
        ("reference", reference, get_args(ReferenceGenome)),
        ("damage_rescale", damage_rescale, get_args(DamageRescaleMode)),
        ("prior", prior, PRIOR_TYPES),
    ):
        if value not in allowed:
            raise ValueError(f"{name} must be one of {', '.join(allowed)}; got {value!r}")
    if min_depth is None:
        min_depth = 1 if ancient else 10
    if min_quality is None:
        min_quality = 0 if ancient else 20

    classifier = HaplogroupClassifier(
        tree=tree if isinstance(tree, Tree) else Tree.from_json(tree),
        snp_db=snp_db if isinstance(snp_db, SNPDatabase) else SNPDatabase.load(snp_db),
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
    )

    if Path(input_path).suffix.lower() == ".bam":
        return classifier.classify_from_bam(input_path)
    return classifier.classify(input_path, sample)
