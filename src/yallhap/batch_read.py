"""
One read of a VCF as Variants by sample and position, for several classifiers at once.

For scripts and callers that work on the Variants. Classifying doesn't need them: see
yallhap.fast_vcf.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import groupby
from pathlib import Path
from typing import TYPE_CHECKING

from yallhap.snps import check_chry_length
from yallhap.vcf import Variant, VCFReader, merge_split_records

if TYPE_CHECKING:
    from yallhap.classifier import HaplogroupClassifier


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
    distinct call checked once per classifier, then each sample's calls as a whole, so
    the cost of a second filter setting isn't a second pass over the VCF.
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
                    if clf._filter.may_pass(variant):
                        for name in names:
                            sample_variants[name][variant.position] = variant
    for clf, sample_variants in zip(classifiers, out, strict=True):
        for name in samples:  # one at a time, so only one sample's calls are held twice
            sample_variants[name] = clf._filter.keep(sample_variants[name])
    return out
