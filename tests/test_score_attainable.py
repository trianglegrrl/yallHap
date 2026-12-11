"""
Tests for scripts/score_attainable.py.
"""

from __future__ import annotations

import gzip
import importlib.util
from collections import Counter
from pathlib import Path

import numpy as np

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


class TestPerConfigAttainable:
    """The attainable node is the deepest one with a site the configuration can use (C4b)."""

    @staticmethod
    def _inputs():
        from yallhap.snps import SNP
        from yallhap.tree import Tree

        tree = Tree.from_dict({"ROOT": ["A"], "A": ["B"]})
        # A's branch has an A>T transversion at 5; B's only site is a C>T transition at 10
        node_sites = {
            "A": [(5, SNP(name="a", ancestral="A", derived="T"))],
            "B": [(10, SNP(name="b", ancestral="C", derived="T"))],
        }
        positions = {5: 0, 10: 1}
        called = np.array([[True], [True]])  # one man, both sites called
        return tree, node_sites, positions, called

    def _attainable(self, options: dict) -> str:
        tree, node_sites, positions, called = self._inputs()
        mod = _load()
        rows = mod.config_node_rows(node_sites, positions, options)
        return mod.attainable_nodes(tree, ["B"], rows, called)[0]

    def test_plain_config_reaches_the_transition_branch(self) -> None:
        assert self._attainable({}) == "B"

    def test_transversions_only_cannot_use_the_transition_site(self) -> None:
        assert self._attainable({"ancient_mode": True, "transversions_only": True}) == "A"

    def test_heuristic_ancient_sets_damage_prone_sites_aside(self) -> None:
        assert self._attainable({"ancient_mode": True}) == "A"

    def test_bayesian_ancient_models_damage_and_keeps_the_site(self) -> None:
        assert self._attainable({"bayesian": True, "ancient_mode": True}) == "B"

    def test_a_site_called_in_no_man_is_not_informative(self) -> None:
        tree, node_sites, positions, _ = self._inputs()
        mod = _load()
        rows = mod.config_node_rows(node_sites, positions, {})

        nodes = mod.attainable_nodes(tree, ["B"], rows, np.array([[True], [False]]))

        assert nodes == ["A"]


class TestMedianGap:
    """The median levels a label lies below its attainable node counts only men who fall short."""

    def test_men_at_the_label_do_not_pull_it_to_zero(self) -> None:
        assert _load().median_gap(Counter([0, 0, 0, 0, 3, 5, 4])) == 4

    def test_no_man_short_is_none(self) -> None:
        assert _load().median_gap(Counter([0, 0])) is None
