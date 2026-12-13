"""
A haplogroup call: what both engines return, and its counts and QC scores.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from yallhap import __version__
from yallhap._deprecation import NO_REPLACEMENT, warn_deprecated

# What HaplogroupCall.confidence is: the heuristic's support score (a geometric
# mean of consistency ratios, not a probability) or the Bayesian posterior
SUPPORT_SCORE = "support_score"
POSTERIOR = "posterior"

# A call's status: a call, NA with derived calls too few or too inconsistent
# to place the sample, or NA with no derived call at any tree site
CALL_OK = "ok"
CALL_LOW_EVIDENCE = "low_evidence"
CALL_NO_CALL = "no_call"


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
            so always None unless a caller passes it, which warns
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
    log_likelihood: float | None = None
    reference_data: dict[str, object] = field(default_factory=dict)
    call_status: str = CALL_OK
    stopped_above: str | None = None

    def __post_init__(self) -> None:
        # Only passing a value warns: reading or setting the attribute can't, since the
        # dataclass's own __eq__, __repr__, asdict and replace read it (Decision 22)
        if self.log_likelihood is not None:
            warn_deprecated("HaplogroupCall.log_likelihood", NO_REPLACEMENT, stacklevel=4)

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
        if self.log_likelihood is not None:
            result["log_likelihood"] = self.log_likelihood

        return result


# I4 moved these types here from yallhap.classifier, which still exports them. A pickle
# and help() name a class by its __module__, so keep the old one: a call pickled by 2.2
# then loads in 2.0 and 2.1
SNPStats.__module__ = "yallhap.classifier"
QCScores.__module__ = "yallhap.classifier"
HaplogroupCall.__module__ = "yallhap.classifier"
