"""
Tests for versioned, checksummed reference bundles (task E3).

A bundle is a manifest naming every reference file with its sha256 and size.
'yallhap bundle create' writes one from a data directory, 'yallhap download
--bundle' fetches and verifies one, results name the bundle they used, and
files from different snapshots are refused.

YBrowse states no licence, so its files (and the ones lifted from them) are
listed by checksum but not mirrored: they come from upstream, and the result
names the bundle only if they still match.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR

from yallhap import bundle, cli, download
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

MIRROR = "https://mirror.example/files/"


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@pytest.fixture
def data_dir(tmp_path: Path) -> Path:
    """A downloaded data directory: mini tree, GRCh38 SNPs, release and MANIFEST."""
    d = tmp_path / "data"
    d.mkdir()
    shutil.copy(MINITREE_DIR / "tree.json", d / "yfull_tree.json")
    shutil.copy(MINITREE_DIR / "snps_grch38.csv", d / "ybrowse_snps_grch38.csv")
    (d / "yfull_tree.version").write_text("14.06.0\n")
    manifest = {
        name: {
            "url": f"https://upstream/{name}",
            "sha256": _sha256((d / name).read_bytes()),
            "size": (d / name).stat().st_size,
        }
        for name in ("yfull_tree.json", "ybrowse_snps_grch38.csv")
    }
    manifest["yfull_tree.json"]["release"] = "14.06.0"
    (d / "MANIFEST.json").write_text(json.dumps(manifest))
    return d


def _load(directory: Path) -> HaplogroupClassifier:
    return HaplogroupClassifier(
        Tree.from_json(directory / "yfull_tree.json"),
        SNPDatabase.from_ybrowse_gff_csv(directory / "ybrowse_snps_grch38.csv"),
        reference="grch38",
    )


class TestCreate:
    def test_manifest_lists_each_file_with_checksum(self, data_dir: Path) -> None:
        path = bundle.create_bundle(data_dir, "2026.10", [MIRROR])

        assert path == data_dir / "yallhap-reference-2026.10.json"
        manifest = json.loads(path.read_text())
        assert manifest["bundle"] == "2026.10"
        assert manifest["base_urls"] == [MIRROR]
        tree = manifest["files"]["yfull_tree.json"]
        assert tree["sha256"] == _sha256((data_dir / "yfull_tree.json").read_bytes())
        assert tree["release"] == "14.06.0"
        assert tree["url"] == "https://upstream/yfull_tree.json"
        assert set(manifest["files"]) == {
            "yfull_tree.json",
            "yfull_tree.version",
            "ybrowse_snps_grch38.csv",
        }
        assert (data_dir / bundle.BUNDLE_FILE).exists()

    def test_ybrowse_files_are_listed_but_not_mirrored(self, data_dir: Path) -> None:
        manifest = json.loads(bundle.create_bundle(data_dir, "2026.10", [MIRROR]).read_text())

        assert manifest["files"]["ybrowse_snps_grch38.csv"]["mirrored"] is False
        assert manifest["files"]["yfull_tree.json"]["mirrored"] is True

    def test_file_changed_since_download_is_refused(self, data_dir: Path) -> None:
        with open(data_dir / "ybrowse_snps_grch38.csv", "a") as f:
            f.write("\n")

        with pytest.raises(ValueError, match="ybrowse_snps_grch38.csv"):
            bundle.create_bundle(data_dir, "2026.10", [MIRROR])

    def test_grch37_lifted_from_another_grch38_file_is_refused(self, data_dir: Path) -> None:
        (data_dir / "ybrowse_snps_grch37.csv").write_text("lifted\n")
        manifest = json.loads((data_dir / "MANIFEST.json").read_text())
        manifest["ybrowse_snps_grch37.csv"] = {
            "url": "liftover:hg38ToHg19",
            "sha256": _sha256(b"lifted\n"),
            "size": 7,
            "derived_from": {"ybrowse_snps_grch38.csv": "0" * 64},
        }
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest))

        with pytest.raises(ValueError, match="lifted from a different"):
            bundle.create_bundle(data_dir, "2026.10", [MIRROR])

    def test_a_chain_that_is_not_the_published_one_is_refused(self, data_dir: Path) -> None:
        chain = data_dir / "liftover" / "grch38-chm13v2.chain"
        chain.parent.mkdir()
        chain.write_text("chain 1 chrY 62460029 + 0 1 chrY 57227415 + 0 1 1\n1\n\n")

        with pytest.raises(ValueError, match="grch38-chm13v2.chain"):
            bundle.create_bundle(data_dir, "2026.12", ["https://m/"])

    def test_name_must_be_a_plain_word(self, data_dir: Path) -> None:
        with pytest.raises(ValueError):
            bundle.create_bundle(data_dir, "../x", [MIRROR])


class TestResults:
    def test_result_names_the_bundle(self, data_dir: Path) -> None:
        bundle.create_bundle(data_dir, "2026.10", [MIRROR])

        assert _load(data_dir).reference_data["bundle"] == "2026.10"

    def test_no_bundle_outside_a_bundle_directory(self, data_dir: Path) -> None:
        assert _load(data_dir).reference_data["bundle"] is None

    def test_file_changed_after_bundling_is_refused(self, data_dir: Path) -> None:
        bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        with open(data_dir / "yfull_tree.json", "a") as f:
            f.write("\n")

        with pytest.raises(ValueError, match="does not match bundle 2026.10"):
            _load(data_dir)

    def test_files_from_two_bundles_are_refused(self, data_dir: Path, tmp_path: Path) -> None:
        other = tmp_path / "other"
        shutil.copytree(data_dir, other)
        bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        bundle.create_bundle(other, "2026.11", [MIRROR])

        with pytest.raises(ValueError, match="different reference bundles"):
            HaplogroupClassifier(
                Tree.from_json(data_dir / "yfull_tree.json"),
                SNPDatabase.from_ybrowse_gff_csv(other / "ybrowse_snps_grch38.csv"),
                reference="grch38",
            )


class FakeMirror:
    """Serves a bundle's files by base name from any URL; `corrupt` names files served wrong."""

    def __init__(self, source: Path, corrupt: tuple[str, ...] = ()) -> None:
        self.source = source
        self.corrupt = corrupt
        self.urls: list[str] = []

    def get(self, url: str, **_kwargs):
        from test_download import FakeResponse

        self.urls.append(url)
        name = url.rsplit("/", 1)[1]
        if url == cli.YBROWSE_GRCH38_URL:
            name = "ybrowse_snps_grch38.csv"
        body = (self.source / name).read_bytes()
        if name in self.corrupt:
            body = body.replace(b"R", b"Q", 1)
        return FakeResponse(body, 200, {"Content-Length": str(len(body))})


class TestDownloadBundle:
    def test_bundle_is_fetched_and_verified(self, data_dir: Path, tmp_path: Path, monkeypatch):
        manifest = bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        mirror = FakeMirror(data_dir)
        monkeypatch.setattr(download.requests, "get", mirror.get)
        dest = tmp_path / "fresh"

        res = CliRunner().invoke(
            cli.main, ["download", "--data-dir", str(dest), "--bundle", str(manifest)]
        )

        assert res.exit_code == 0, res.output
        assert (dest / "yfull_tree.json").read_bytes() == (
            data_dir / "yfull_tree.json"
        ).read_bytes()
        assert json.loads((dest / bundle.BUNDLE_FILE).read_text())["bundle"] == "2026.10"
        assert _load(dest).reference_data["bundle"] == "2026.10"
        mirrored = [u.rsplit("/", 1)[1] for u in mirror.urls if u.startswith(MIRROR)]
        assert "ybrowse_snps_grch38.csv" not in mirrored
        # from YBrowse itself, never from a URL the manifest supplies
        assert cli.YBROWSE_GRCH38_URL in mirror.urls

    def test_changed_upstream_ybrowse_is_reported_not_bundled(
        self, data_dir: Path, tmp_path: Path, monkeypatch
    ) -> None:
        manifest = bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        monkeypatch.setattr(
            download.requests, "get", FakeMirror(data_dir, ("ybrowse_snps_grch38.csv",)).get
        )
        dest = tmp_path / "fresh"

        res = CliRunner().invoke(
            cli.main, ["download", "--data-dir", str(dest), "--bundle", str(manifest)]
        )

        assert res.exit_code == 0, res.output
        assert "has changed since bundle 2026.10" in res.output
        assert _load(dest).reference_data["bundle"] is None

    def test_checksum_mismatch_fails_and_leaves_no_file(
        self, data_dir: Path, tmp_path: Path, monkeypatch
    ) -> None:
        manifest = bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        monkeypatch.setattr(
            download.requests, "get", FakeMirror(data_dir, ("yfull_tree.json",)).get
        )
        monkeypatch.setattr(download.time, "sleep", lambda _s: None)
        dest = tmp_path / "fresh"

        res = CliRunner().invoke(
            cli.main, ["download", "--data-dir", str(dest), "--bundle", str(manifest)]
        )

        assert res.exit_code == 1
        assert "sha256" in res.output
        assert not (dest / "yfull_tree.json").exists()
        assert not (dest / bundle.BUNDLE_FILE).exists()


def test_bundle_create_command(data_dir: Path) -> None:
    res = CliRunner().invoke(
        cli.main,
        [
            "bundle",
            "create",
            "--data-dir",
            str(data_dir),
            "--name",
            "2026.10",
            "--base-url",
            MIRROR,
        ],
    )

    assert res.exit_code == 0, res.output
    assert (data_dir / "yallhap-reference-2026.10.json").exists()


def test_bundle_create_refuses_plain_http(data_dir: Path) -> None:
    res = CliRunner().invoke(
        cli.main,
        ["bundle", "create", "--data-dir", str(data_dir), "--name", "x", "--base-url", "http://m/"],
    )

    assert res.exit_code == 2


@pytest.mark.parametrize(
    "change",
    [
        {"files": {"../../.bashrc": {"sha256": "0" * 64, "size": 1}}},
        {"base_urls": ["http://plain.example/"]},
        {"format": 2},
    ],
)
def test_untrusted_manifest_is_checked_before_use(data_dir: Path, change: dict) -> None:
    manifest = json.loads(bundle.create_bundle(data_dir, "2026.10", [MIRROR]).read_text())

    with pytest.raises(ValueError):
        bundle.validate_manifest({**manifest, **change})


class TestBundleNames:
    """E6: a published bundle can be named instead of giving its manifest URL."""

    def test_published_name_resolves_to_its_zenodo_manifest(self) -> None:
        assert bundle.resolve_source("2026.10") == (
            "https://zenodo.org/records/23737214/files/yallhap-reference-2026.10.json"
        )

    def test_paths_and_urls_pass_through(self, tmp_path: Path) -> None:
        manifest = tmp_path / "m.json"
        manifest.write_text("{}")

        assert bundle.resolve_source(str(manifest)) == str(manifest)
        assert bundle.resolve_source("https://x/m.json") == "https://x/m.json"

    def test_unknown_name_lists_the_published_ones(self) -> None:
        with pytest.raises(ValueError, match="2026.10"):
            bundle.resolve_source("1999.01")


class TestPublishedManifestPin:
    """E7: a published bundle's manifest is checked against a sha256 kept in the code."""

    @staticmethod
    def _serve_manifest(monkeypatch: pytest.MonkeyPatch, body: bytes) -> None:
        from test_download import FakeResponse

        monkeypatch.setattr(download.requests, "get", lambda *_a, **_k: FakeResponse(body, 200, {}))

    def test_every_published_bundle_has_a_pin(self) -> None:
        assert set(bundle.PUBLISHED_SHA256) == set(bundle.PUBLISHED)
        for pin in bundle.PUBLISHED_SHA256.values():
            assert len(pin) == 64 and set(pin) <= set("0123456789abcdef")

    def test_replaced_manifest_is_refused(
        self, data_dir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        real = bundle.create_bundle(data_dir, "2026.10", [MIRROR]).read_bytes()
        monkeypatch.setitem(bundle.PUBLISHED_SHA256, "2026.10", _sha256(real))
        self._serve_manifest(monkeypatch, real.replace(b"mirror.example", b"evil.example"))

        with pytest.raises(ValueError, match="sha256"):
            download.fetch_bundle("2026.10", tmp_path / "fresh")

        assert not (tmp_path / "fresh" / bundle.BUNDLE_FILE).exists()

    def test_manifest_matching_its_pin_is_used(
        self, data_dir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        real = bundle.create_bundle(data_dir, "2026.10", [MIRROR]).read_bytes()
        monkeypatch.setitem(bundle.PUBLISHED_SHA256, "2026.10", _sha256(real))
        from test_download import FakeResponse

        mirror = FakeMirror(data_dir)

        def get(url: str, *args, **kwargs):
            if url == bundle.PUBLISHED["2026.10"]:
                return FakeResponse(real, 200, {})
            return mirror.get(url, *args, **kwargs)

        monkeypatch.setattr(download.requests, "get", get)

        manifest = download.fetch_bundle("2026.10", tmp_path / "fresh", progress=False)

        assert manifest["bundle"] == "2026.10"

    def test_unpinned_sources_are_not_checked(self, data_dir: Path) -> None:
        # a manifest file or URL the user names is theirs to trust
        path = bundle.create_bundle(data_dir, "2026.10", [MIRROR])
        assert download._load_manifest(str(path), None)["bundle"] == "2026.10"
