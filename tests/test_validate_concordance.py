"""
Tests for scripts/validate_concordance.py.
"""

from __future__ import annotations

import gzip
import importlib.util
import shutil
import subprocess
from pathlib import Path

import click
import pytest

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


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
        cwd=repo,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """A git repo with one commit tagged v2.2.0."""
    if shutil.which("git") is None:
        pytest.skip("git is not installed")
    _git(tmp_path, "init", "-q")
    (tmp_path / "a.txt").write_text("a")
    _git(tmp_path, "add", "a.txt")
    _git(tmp_path, "commit", "-q", "-m", "x")
    _git(tmp_path, "tag", "v2.2.0")
    return tmp_path


class TestReleaseState:
    """Published numbers come from a clean tree at the tag of the package's version (C8)."""

    def test_clean_tagged_tree_is_recorded(self, repo: Path) -> None:
        state = _load().release_state(repo, "2.2.0", allow_dirty=False)

        assert state == {"commit": _git(repo, "rev-parse", "HEAD"), "dirty": False}

    def test_modified_tracked_file_is_refused(self, repo: Path) -> None:
        (repo / "a.txt").write_text("changed")

        with pytest.raises(click.UsageError, match="uncommitted"):
            _load().release_state(repo, "2.2.0", allow_dirty=False)

    def test_version_that_does_not_match_the_tag_is_refused(self, repo: Path) -> None:
        with pytest.raises(click.UsageError, match="v2.2.1"):
            _load().release_state(repo, "2.2.1", allow_dirty=False)

    def test_untagged_head_is_refused(self, repo: Path) -> None:
        (repo / "b.txt").write_text("b")
        _git(repo, "add", "b.txt")
        _git(repo, "commit", "-q", "-m", "y")

        with pytest.raises(click.UsageError, match="v2.2.0"):
            _load().release_state(repo, "2.2.0", allow_dirty=False)

    def test_allow_dirty_runs_and_records_dirty(self, repo: Path) -> None:
        (repo / "a.txt").write_text("changed")

        state = _load().release_state(repo, "2.2.1", allow_dirty=True)

        assert state["dirty"] is True
        assert state["commit"] == _git(repo, "rev-parse", "HEAD")

    def test_not_a_git_checkout_is_refused(self, tmp_path: Path) -> None:
        if shutil.which("git") is None:
            pytest.skip("git is not installed")

        with pytest.raises(click.UsageError, match="git"):
            _load().release_state(tmp_path, "2.2.0", allow_dirty=False)


class TestSupportScoreColumn:
    """calls.tsv carries each heuristic configuration's support_score (G5)."""

    def test_heuristic_configs_have_a_support_score_column_and_bayesian_ones_do_not(
        self, tmp_path: Path
    ) -> None:
        mod = _load()
        outcome = type("O", (), {"relation": "exact", "depth_difference": 0})()
        calls = {
            c: {
                "S1": {
                    "haplogroup": "R",
                    "posterior": None if "bayes" not in c else 0.9,
                    "support_score": 0.5,
                }
            }
            for c in mod.CONFIGS
        }
        outcomes = {c: {"S1": outcome} for c in mod.CONFIGS}
        men = {"S1": {"data_type": "", "date_bp": "", "label": "R"}}
        path = tmp_path / "calls.tsv"

        mod._write_calls(path, ["S1"], men, {"S1": 1.0}, {"S1": "R"}, calls, outcomes)

        header, row = (line.split("\t") for line in path.read_text().splitlines())
        record = dict(zip(header, row, strict=True))
        assert record["heuristic.support_score"] == "0.5000"
        assert record["heuristic_ancient.support_score"] == "0.5000"
        assert not any(h.startswith("bayes") and h.endswith("support_score") for h in header)
