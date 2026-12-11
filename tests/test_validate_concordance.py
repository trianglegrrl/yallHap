"""
Tests for scripts/validate_concordance.py.
"""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "validate_concordance.py"


def _load():
    spec = importlib.util.spec_from_file_location("validate_concordance", SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _vcf(path: Path, rows: list[str]) -> Path:
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
    with gzip.open(path, "wt") as f:
        f.write(header + "".join(r + "\n" for r in rows))
    return path


class TestCallDensity:
    """Call density counts genotype calls, whatever the FORMAT holds."""

    def test_gt_only_haploid(self, tmp_path: Path) -> None:
        vcf = _vcf(
            tmp_path / "a.vcf.gz",
            ["Y\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0\t.", "Y\t2\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1"],
        )
        assert _load().call_density(vcf) == {"A": 1.0, "B": 0.5}

    def test_diploid_missing_and_extra_fields(self, tmp_path: Path) -> None:
        # gnomAD: missing calls are ./. and genotypes carry GQ, DP and AD
        vcf = _vcf(
            tmp_path / "g.vcf.gz",
            [
                "chrY\t1\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0:20:21:.\t./.:.:.:.",
                "chrY\t2\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t./.\t1/1:99:30:0,30",
            ],
        )
        assert _load().call_density(vcf) == {"A": 0.5, "B": 0.5}


class TestConfigOptions:
    """Each configuration runs with the options the CLI gives it (C7)."""

    def test_modern_configs_use_the_cli_defaults(self) -> None:
        options = _load().config_options()

        for name in ("heuristic", "bayes_uniform", "bayes_edge"):
            assert (options[name]["min_depth"], options[name]["min_quality"]) == (10, 20)

    def test_ancient_configs_use_the_cli_ancient_defaults(self) -> None:
        options = _load().config_options()

        for name in ("heuristic_ancient", "heuristic_ancient_tv", "bayes_ancient"):
            assert (options[name]["min_depth"], options[name]["min_quality"]) == (1, 0)

    def test_options_keep_the_config_s_own_flags(self) -> None:
        options = _load().config_options()

        assert options["bayes_ancient_tv"]["transversions_only"] is True
        assert options["bayes_edge"]["prior_type"] == "edge-length"
        assert "transversions_only" not in options["heuristic"]

    def test_filter_groups_read_the_vcf_once_per_distinct_filter(self) -> None:
        groups = _load().filter_groups()

        assert sorted(groups[(10, 20)]) == ["bayes_edge", "bayes_uniform", "heuristic"]
        assert (1, 0) in groups and len(groups) == 2
