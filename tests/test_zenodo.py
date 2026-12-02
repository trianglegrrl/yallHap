"""The validation record for Zenodo (task C9).

The v4 record carried reference files (among them T2T chains in the wrong direction and
YBrowse's database, which states no licence), results from runners that scored
first-letter matches, and a manifest naming scripts that don't exist. The record is now
the results, tables and scripts of this repository, built the same way every time.
"""

from __future__ import annotations

import importlib.util
import json
import re
import tarfile
from pathlib import Path
from types import ModuleType

import pytest

import yallhap

REPO = Path(__file__).parent.parent
DATASETS = ("1kg_phase3", "aadr_v66p1", "gnomad_v312_1kg", "gnomad_v312_hgdp")


@pytest.fixture(scope="module")
def prep() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "prep_for_zenodo", REPO / "scripts" / "prep_for_zenodo.py"
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestBundleContents:
    def test_every_listed_file_exists(self, prep: ModuleType) -> None:
        files = prep.bundle_files(REPO)

        assert files, "nothing to bundle"
        assert [f for f in files if not (REPO / f).is_file()] == []

    def test_holds_results_tables_and_the_scripts_that_made_them(self, prep: ModuleType) -> None:
        files = set(prep.bundle_files(REPO))

        for dataset in DATASETS:
            assert f"results/{dataset}/calls.tsv" in files
            assert f"results/{dataset}/summary.json" in files
            assert f"docs/validation/{dataset}.md" in files
        for script in ("validate_concordance", "score_attainable", "render_validation"):
            assert f"scripts/{script}.py" in files
        assert {"ZENODO_MANIFEST.md", "VALIDATION_TESTING.md", "LICENSE"} <= files

    def test_leaves_out_untracked_files(self, prep: ModuleType) -> None:
        stray = REPO / "results" / "1kg_phase3" / "scratch.tmp"
        if prep._tracked(REPO) is None:
            pytest.skip("not a git checkout, or no git")
        stray.write_text("x")
        try:
            assert "results/1kg_phase3/scratch.tmp" not in prep.bundle_files(REPO)
        finally:
            stray.unlink()

    def test_redistributes_no_reference_or_genotype_data(self, prep: ModuleType) -> None:
        """Inputs are named with their sources; the reference files have their own record."""
        suffixes = (".chain", ".chain.gz", ".vcf.gz", ".bam", ".csv", ".geno")

        assert [f for f in prep.bundle_files(REPO) if f.endswith(suffixes)] == []


class TestBuild:
    def test_archive_and_checksums(self, prep: ModuleType, tmp_path: Path) -> None:
        archive = prep.build(REPO, tmp_path)

        root = f"yallhap-validation-{prep.VERSION}"
        assert archive.name == f"{root}.tar.gz"
        with tarfile.open(archive) as tar:
            names = set(tar.getnames())
            manifest = json.load(tar.extractfile(f"{root}/BUNDLE.json"))  # type: ignore[arg-type]
        assert names == {f"{root}/{f}" for f in prep.bundle_files(REPO)} | {f"{root}/BUNDLE.json"}
        assert manifest["yallhap_version"] == yallhap.__version__
        assert set(manifest["files"]) == set(prep.bundle_files(REPO))
        listed = manifest["files"]["results/1kg_phase3/summary.json"]
        assert listed["sha256"] == prep.sha256(REPO / "results/1kg_phase3/summary.json")

        checksum = (tmp_path / f"{root}.sha256").read_text().split()
        assert checksum == [prep.sha256(archive), archive.name]

    def test_is_reproducible(self, prep: ModuleType, tmp_path: Path) -> None:
        first = prep.build(REPO, tmp_path / "a")
        second = prep.build(REPO, tmp_path / "b")

        assert first.read_bytes() == second.read_bytes()


class TestDocuments:
    def test_manifest_names_only_files_in_the_bundle(self, prep: ModuleType) -> None:
        text = (REPO / "ZENODO_MANIFEST.md").read_text()
        named = set(re.findall(r"`((?:scripts|results|docs)/[\w./-]+\.\w+)`", text))

        assert named, "the manifest should list files"
        assert named - set(prep.bundle_files(REPO)) == set()

    def test_manifest_describes_this_version(self, prep: ModuleType) -> None:
        text = (REPO / "ZENODO_MANIFEST.md").read_text()

        assert f"**Version:** {prep.VERSION}" in text
        assert f"yallhap-validation-{prep.VERSION}.tar.gz" in text
        for stale in ("v54", "7,333", "ybrowse_snps.csv", "run_benchmarks", "generate_assets"):
            assert stale not in text

    def test_validation_guide_has_no_placeholder_download(self) -> None:
        text = (REPO / "VALIDATION_TESTING.md").read_text()

        assert "XXXXXX" not in text
        assert "yallhap-validation-v3" not in text
        assert "AADR v54" not in text
