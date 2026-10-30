"""
Tests for scripts/score_attainable.py.
"""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "score_attainable.py"


def _load():
    spec = importlib.util.spec_from_file_location("score_attainable", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _vcf(path: Path, rows: list[str]) -> Path:
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
    with gzip.open(path, "wt") as f:
        f.write(header + "".join(r + "\n" for r in rows))
    return path


class TestCalledMatrix:
    """A site is called for a man when his GT is, whatever else FORMAT holds."""

    def test_gt_only_haploid(self, tmp_path: Path) -> None:
        vcf = _vcf(
            tmp_path / "a.vcf.gz",
            ["Y\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0\t.", "Y\t9\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1"],
        )
        positions, called = _load().called_matrix(vcf, ["B", "A"])
        assert positions == {5: 0, 9: 1}
        assert called.tolist() == [[False, True], [True, True]]

    def test_diploid_missing_and_extra_fields(self, tmp_path: Path) -> None:
        # gnomAD: missing calls are ./. and genotypes carry GQ, DP and AD
        vcf = _vcf(
            tmp_path / "g.vcf.gz",
            [
                "chrY\t5\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0:20:21:.\t./.:.:.:.",
                "chrY\t9\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t./.\t1/1:99:30:0,30",
            ],
        )
        _, called = _load().called_matrix(vcf, ["A", "B"])
        assert called.tolist() == [[True, False], [False, True]]
