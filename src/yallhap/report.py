"""
What `yallhap classify` and `yallhap batch` write for a call, as JSON or TSV.

`ClassifyExtras` holds the fields classify writes beside the call: the options
that shaped it, and the ISOGG label and contamination estimates when asked for.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import TextIO

from yallhap.classifier import POSTERIOR, HaplogroupCall
from yallhap.contamination import ContaminationResult

CONTAMINATION_FIELDS = (
    "contamination_rate",
    "contamination_ci_low",
    "contamination_ci_high",
    "contamination_sites",
    "contamination_reads",
    "contamination_deep_rate",
    "contamination_deep_ci_low",
    "contamination_deep_ci_high",
    "contamination_deep_sites",
)

# One call's columns, shared by `classify --format tsv` and `batch`. qc1-qc3 are
# the heuristic's consistency ratios (NA for Bayesian calls); derived, ancestral
# and missing count the called branch's sites and path_* the whole called path.
CALL_COLUMNS = [
    "sample",
    "haplogroup",
    "call_status",
    "confidence",
    "confidence_type",
    "qc1",
    "qc2",
    "qc3",
    "derived",
    "ancestral",
    "missing",
    "path_derived",
    "path_ancestral",
    "path_missing",
]


@dataclass(frozen=True)
class IsoggLabel:
    """The ISOGG name for a call, and how it was matched; both None when there is none."""

    haplogroup: str | None
    status: str | None


@dataclass(frozen=True)
class ClassifyExtras:
    """The fields `yallhap classify` writes beside the call, in output order."""

    branch_p_value: float
    branch_error_rate: float
    min_path_derived: int
    min_posterior: float
    # With --isogg or --isogg-db, written even when the call has no ISOGG name
    isogg: IsoggLabel | None = None
    # With --estimate-contamination: over the called path, and its deepest branches
    contamination: tuple[ContaminationResult, ContaminationResult] | None = None

    def as_dict(self) -> dict[str, object]:
        """The fields by output name; JSON writes them after the call's own."""
        fields: dict[str, object] = {
            "branch_p_value": self.branch_p_value,
            "branch_error_rate": self.branch_error_rate,
            "min_path_derived": self.min_path_derived,
            "min_posterior": self.min_posterior,
        }
        if self.isogg is not None:
            fields["isogg_haplogroup"] = self.isogg.haplogroup
            fields["isogg_status"] = self.isogg.status
        if self.contamination is not None:
            whole, deep = self.contamination
            values = (
                *(whole.rate, whole.ci_low, whole.ci_high, whole.n_sites, whole.n_reads),
                *(deep.rate, deep.ci_low, deep.ci_high, deep.n_sites),
            )
            fields.update(zip(CONTAMINATION_FIELDS, values, strict=True))
        return fields


def tsv_value(value: object) -> str:
    """A value as a TSV cell: NA for None, four decimals for a float."""
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


def call_row(result: HaplogroupCall) -> list[str]:
    """A call's values for CALL_COLUMNS."""
    qc = result.qc_scores
    stats = result.snp_stats
    values: list[object] = [
        result.sample,
        result.haplogroup,
        result.call_status,
        result.confidence,
        result.confidence_type,
        qc.qc1_backbone,
        qc.qc2_terminal,
        qc.qc3_path,
        stats.derived,
        stats.ancestral,
        stats.missing,
        stats.path_derived,
        stats.path_ancestral,
        stats.path_missing,
    ]
    return [tsv_value(value) for value in values]


def write_result(
    result: HaplogroupCall,
    file: TextIO,
    format: str,
    extras: ClassifyExtras | None = None,
) -> None:
    """Write a call, and the extra fields classify was asked for, as JSON or TSV."""
    extra = extras.as_dict() if extras is not None else {}
    if format == "json":
        output_dict = result.to_dict()
        output_dict.update(extra)
        json.dump(output_dict, file, indent=2)
        file.write("\n")
    elif format == "tsv":
        header = list(CALL_COLUMNS)
        row = call_row(result)

        # Bayesian columns, on every Bayesian row: a no-call has NA in both
        if result.posterior is not None or result.confidence_type == POSTERIOR:
            header.extend(["posterior", "credible_set_95"])
            row.extend(
                [
                    "NA" if result.posterior is None else f"{result.posterior:.4f}",
                    ";".join(result.credible_set_95) or "NA",
                ]
            )

        # The ISOGG and contamination columns, when asked for; not the options
        extra_columns = [
            key
            for key in ("isogg_haplogroup", "isogg_status", *CONTAMINATION_FIELDS)
            if key in extra
        ]
        header.extend(extra_columns)
        row.extend(tsv_value(extra[key]) for key in extra_columns)

        file.write("\t".join(header) + "\n")
        file.write("\t".join(row) + "\n")
