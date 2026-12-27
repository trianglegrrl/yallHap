"""
What `yallhap batch` has to do, as jobs a worker process can take one at a time.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from yallhap.classifier import HaplogroupCall, HaplogroupClassifier
from yallhap.cli_common import _is_bam_file
from yallhap.config import DEFAULTS
from yallhap.vcf import VCFReader

# The fewest samples worth reading a VCF once more for in another worker process
MIN_SAMPLES_PER_JOB = 25


@dataclass(frozen=True)
class Job:
    """One file, or some of its samples, to classify."""

    path: Path
    samples: tuple[str, ...] | None = None  # None: a BAM's one sample, a VCF's first
    min_base_quality: int = DEFAULTS.min_base_quality
    min_mapping_quality: int = DEFAULTS.min_mapping_quality
    file: int = 0  # which of the input files, since one can be given twice
    threads: int = 1  # those past the first decompress a BAM; a VCF uses one

    def run(self, classifier: HaplogroupClassifier) -> list[HaplogroupCall]:
        """This job's calls, in the order of its samples."""
        if _is_bam_file(self.path):
            quality = (self.min_base_quality, self.min_mapping_quality)
            return [classifier.classify_from_bam(self.path, *quality, self.threads)]
        if self.samples is None:
            return [classifier.classify(self.path)]
        return classifier.classify_batch(self.path, list(self.samples))


def vcf_samples(path: Path) -> list[str] | None:
    """
    A VCF's sample names, or None for a BAM or a file that can't be opened.

    Classifying that file gives its error, which then goes in its row.
    """
    if _is_bam_file(path):
        return None
    try:
        with VCFReader(path) as reader:
            return list(reader.samples)
    except Exception:  # raised again, and reported, when the file is classified
        return None


def plan(
    paths: Sequence[Path],
    samples: Sequence[list[str] | None],
    all_samples: bool,
    threads: int,
    min_base_quality: int,
    min_mapping_quality: int,
) -> list[Job]:
    """
    The jobs for these files, in order; a file's samples are shared among `threads`.

    Each job is a worker's. Where there are more threads than jobs, each job has an equal
    share of them, and a BAM's decompress it.
    """
    jobs = []
    for n, (path, names) in enumerate(zip(paths, samples, strict=True)):
        parts: list[tuple[str, ...] | None] = [None]
        if all_samples and names:
            size = max(MIN_SAMPLES_PER_JOB, -(-len(names) // threads))
            parts = [tuple(names[i : i + size]) for i in range(0, len(names), size)]
        jobs += [Job(path, part, min_base_quality, min_mapping_quality, n) for part in parts]
    share = max(1, threads // max(1, len(jobs)))
    return [replace(job, threads=share) for job in jobs]
