"""
Tests for scripts/validate_concordance.py.
"""

from __future__ import annotations

import gzip
import importlib.util
import inspect
import json
import shutil
import subprocess
from pathlib import Path

import click
import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, write_vcf

import yallhap
from yallhap.classifier import HaplogroupClassifier
from yallhap.cli import classify as cli_classify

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
            assert (options[name]["min_depth"], options[name]["min_quality"]) == (None, None)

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

        assert sorted(groups[(None, None)]) == ["bayes_edge", "bayes_uniform", "heuristic"]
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
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A git repo with one commit tagged v2.2.0, whose src/ the package is imported from."""
    if shutil.which("git") is None:
        pytest.skip("git is not installed")
    monkeypatch.setattr(yallhap, "__file__", str(tmp_path / "src" / "yallhap" / "__init__.py"))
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

    def test_package_imported_from_elsewhere_is_refused(
        self, repo: Path, monkeypatch: pytest.MonkeyPatch, tmp_path_factory: pytest.TempPathFactory
    ) -> None:
        elsewhere = tmp_path_factory.mktemp("site-packages") / "yallhap" / "__init__.py"
        monkeypatch.setattr(yallhap, "__file__", str(elsewhere))

        with pytest.raises(click.UsageError, match="imported from"):
            _load().release_state(repo, "2.2.0", allow_dirty=False)

    def test_package_elsewhere_is_allowed_and_dirty_with_allow_dirty(
        self, repo: Path, monkeypatch: pytest.MonkeyPatch, tmp_path_factory: pytest.TempPathFactory
    ) -> None:
        elsewhere = tmp_path_factory.mktemp("site-packages") / "yallhap" / "__init__.py"
        monkeypatch.setattr(yallhap, "__file__", str(elsewhere))

        assert _load().release_state(repo, "2.2.0", allow_dirty=True)["dirty"] is True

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
        assert record["bayes_uniform.posterior"] == "0.900000"
        assert record["heuristic.support_score"] == "0.5000"
        assert record["heuristic_ancient.support_score"] == "0.5000"
        assert not any(h.startswith("bayes") and h.endswith("support_score") for h in header)


class TestPosteriorPrecision:
    """Posteriors are written to six decimals, so a bin edge at 0.999 isn't decided by rounding (G5)."""

    def test_a_posterior_just_under_a_bin_edge_stays_under_it(self, tmp_path: Path) -> None:
        mod = _load()
        outcome = type("O", (), {"relation": "exact", "depth_difference": 0})()
        calls = {
            c: {"S1": {"haplogroup": "R", "posterior": 0.998996, "support_score": None}}
            for c in mod.CONFIGS
        }
        outcomes = {c: {"S1": outcome} for c in mod.CONFIGS}
        men = {"S1": {"data_type": "", "date_bp": "", "label": "R"}}
        path = tmp_path / "calls.tsv"

        mod._write_calls(path, ["S1"], men, {"S1": 1.0}, {"S1": "R"}, calls, outcomes)

        header, row = (line.split("\t") for line in path.read_text().splitlines())
        assert dict(zip(header, row, strict=True))["bayes_uniform.posterior"] == "0.998996"


class _FakeClassifier:
    """Stands in for a configuration's classifier: its name and an NA call."""

    def __init__(self, config: str) -> None:
        self.config = config

    def classify_variants(self, _variants: dict, _sample: str):  # type: ignore[no-untyped-def]
        stats = type("S", (), {"derived": 0, "ancestral": 0})()
        return type(
            "C",
            (),
            {
                "haplogroup": "NA",
                "posterior": None,
                "confidence": 0.0,
                "confidence_type": "support_score",
                "snp_stats": stats,
            },
        )()


class TestClassifyReadsOncePerChunk:
    """One read of a chunk serves every filter group, each with its own filters (C7, K13)."""

    def test_one_read_gives_each_filter_group_its_own_filters(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        mod = _load()
        reads: list[list[str]] = []

        def fake_read(readers, _vcf, samples):  # type: ignore[no-untyped-def]
            reads.append([r.config for r in readers])
            return [{s: {} for s in samples} for _ in readers]

        monkeypatch.setattr(mod, "_classifier", _FakeClassifier)
        monkeypatch.setattr(mod, "read_batches", fake_read)

        results = mod._classify("x.vcf.gz", ["S1", "S2"])

        options = mod.config_options()
        assert len(reads) == 1
        read_filters = sorted(
            ((options[c]["min_depth"], options[c]["min_quality"]) for c in reads[0]), key=str
        )
        assert read_filters == sorted(mod.filter_groups(), key=str)
        assert set(results) == set(mod.CONFIGS)
        assert all(len(rows) == 2 for rows in results.values())


class _InlinePool:
    """A stand-in for worker_pool that runs in this process (the module isn't importable)."""

    def __init__(self, _workers: int, initializer, initargs) -> None:  # type: ignore[no-untyped-def]
        initializer(*initargs)

    def __enter__(self) -> _InlinePool:
        return self

    def __exit__(self, *exc: object) -> None:
        return None

    def submit(self, fn, *args):  # type: ignore[no-untyped-def]
        result = fn(*args)
        return type("F", (), {"result": lambda _self: result})()


class TestMain:
    """summary.json records the options the configurations ran with (C7)."""

    def test_configs_are_the_cli_options_not_the_bare_config_flags(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        mod = _load()
        monkeypatch.setattr(mod, "worker_pool", _InlinePool)
        bundle = tmp_path / "bundle"
        bundle.mkdir()
        shutil.copy(MINITREE_DIR / "tree.json", bundle / "yfull_tree.json")
        shutil.copy(MINITREE_DIR / "snps_grch37.csv", bundle / "ybrowse_snps_grch37.csv")
        pos = 14496387  # F3's only SNP
        vcf = write_vcf(
            tmp_path / "m.vcf.gz", {pos: ("C", "T")}, {"S1": {pos: 1}}, contig_length=59373566
        )
        labels = tmp_path / "labels.tsv"
        labels.write_text("S1\tF3\n")
        out = tmp_path / "out"

        result = CliRunner().invoke(
            mod.main,
            ["--vcf", str(vcf), "--labels", str(labels), "--bundle", str(bundle)]
            + ["--out", str(out), "--workers", "1", "--allow-dirty"],
        )

        assert result.exit_code == 0, result.output
        summary = json.loads((out / "summary.json").read_text())
        assert summary["configs"] == mod.config_options()
        assert summary["configs"]["heuristic"]["min_depth"] is None
        assert summary["n_samples"] == 1


class TestCliDefaultsMatchTheClassifier:
    """The configurations rely on the CLI's defaults equalling the library's (C7)."""

    @pytest.mark.parametrize(
        ("cli_param", "argument"),
        [
            ("error_rate", "error_rate"),
            ("damage_rate", "damage_rate"),
            ("branch_p_value", "branch_p_value"),
            ("branch_error_rate", "branch_error_rate"),
            ("min_path_derived", "min_path_derived"),
            ("min_posterior", "min_posterior"),
            ("damage_rescale", "damage_rescale"),
            ("prior_type", "prior_type"),
        ],
    )
    def test_default_is_the_same(self, cli_param: str, argument: str) -> None:
        cli_default = {p.name: p.default for p in cli_classify.params}[cli_param]
        signature = inspect.signature(HaplogroupClassifier.__init__)

        assert cli_default == signature.parameters[argument].default


class TestReference:
    """summary.json names the files a run read, not only what BUNDLE.json claims (V4)."""

    def _data(self, tmp_path: Path) -> Path:
        data = tmp_path / "data"
        data.mkdir()
        shutil.copy(MINITREE_DIR / "tree.json", data / "yfull_tree.json")
        shutil.copy(MINITREE_DIR / "snps_grch37.csv", data / "ybrowse_snps_grch37.csv")
        return data

    def test_checksums_come_from_the_files_with_the_download_beside_them(
        self, tmp_path: Path
    ) -> None:
        mod, data = _load(), self._data(tmp_path)
        snps = data / "ybrowse_snps_grch37.csv"
        (data / "MANIFEST.json").write_text(
            json.dumps(
                {
                    "ybrowse_snps_grch37.csv": {
                        "sha256": mod.file_sha256(snps),
                        "downloaded": "2026-12-14T14:05:39+00:00",
                        "url": "liftover:hg38ToHg19",
                    }
                }
            )
        )
        ref = mod._reference(data)
        assert ref["bundle"] is None
        assert ref["tree_sha256"] == mod.file_sha256(data / "yfull_tree.json")
        assert ref["snp_db_sha256"] == {
            "ybrowse_snps_grch37.csv": mod.file_sha256(snps),
            "ybrowse_snps_grch38.csv": None,
        }
        assert ref["files"]["ybrowse_snps_grch37.csv"] == {
            "sha256": mod.file_sha256(snps),
            "size": snps.stat().st_size,
            "downloaded": "2026-12-14T14:05:39+00:00",
            "source": "liftover:hg38ToHg19",
        }
        assert ref["files"]["yfull_tree.json"]["downloaded"] is None

    def test_names_the_bundle_only_when_every_file_read_is_the_bundles(
        self, tmp_path: Path
    ) -> None:
        mod, data = _load(), self._data(tmp_path)
        files = {
            name: {"sha256": mod.file_sha256(data / name)}
            for name in ("yfull_tree.json", "ybrowse_snps_grch37.csv")
        }
        (data / "BUNDLE.json").write_text(json.dumps({"bundle": "2026.10", "files": files}))
        assert mod._reference(data)["bundle"] == "2026.10"
        files["ybrowse_snps_grch37.csv"]["sha256"] = "0" * 64
        (data / "BUNDLE.json").write_text(json.dumps({"bundle": "2026.10", "files": files}))
        assert mod._reference(data)["bundle"] is None
