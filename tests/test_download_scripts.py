"""
The validation download scripts fetch through yallhap.download (task B3c).

Before, each streamed straight to its destination with plain requests (no .part,
no retry or resume), and the 1000 Genomes script used http://. requests is
replaced by the fake server from test_download, so nothing here uses the network.
"""

from __future__ import annotations

import hashlib
import importlib.util
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from test_download import BODY, FakeServer, fake_chain_pins, no_sleep  # noqa: F401

from yallhap import download, liftover

SCRIPTS = Path(__file__).parent.parent / "scripts"
pytestmark = pytest.mark.usefixtures("fake_chain_pins", "no_sleep")

NAMES = ("liftover_chains", "aadr", "yfull_tree", "1kg_validation")


def _load(name: str):
    spec = importlib.util.spec_from_file_location(
        f"download_{name}", SCRIPTS / f"download_{name}.py"
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def server(monkeypatch: pytest.MonkeyPatch) -> FakeServer:
    fake = FakeServer()
    monkeypatch.setattr(download.requests, "get", fake.get)
    return fake


@pytest.mark.parametrize("name", NAMES)
def test_script_has_no_cleartext_url_and_no_private_downloader(name: str) -> None:
    text = (SCRIPTS / f"download_{name}.py").read_text()

    assert "http://" not in text
    assert "requests.get" not in text
    assert "yallhap.download" in text


def test_liftover_chains_are_fetched_checked_and_not_refetched(
    server: FakeServer, tmp_path: Path
) -> None:
    script = _load("liftover_chains")
    out = ["--output-dir", str(tmp_path)]

    res = CliRunner().invoke(script.main, out)

    assert res.exit_code == 0, res.output
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "grch38-chm13v2.chain",
        "hg19-chm13v2.chain",
    ]
    assert all(u.startswith("https://") for u in server.urls)

    seen = len(server.urls)
    assert CliRunner().invoke(script.main, out).exit_code == 0
    assert len(server.urls) == seen  # skipped, as 'yallhap download' skips


@pytest.mark.usefixtures("server")
def test_liftover_chain_that_is_not_the_published_one_is_not_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setitem(
        liftover.CHAIN_SHA256, "grch38-chm13v2.chain", hashlib.sha256(b"x").hexdigest()
    )

    res = CliRunner().invoke(_load("liftover_chains").main, ["--output-dir", str(tmp_path)])

    assert res.exit_code == 1
    assert not (tmp_path / "grch38-chm13v2.chain").exists()
    assert not list(tmp_path.glob("*.part"))


def test_aadr_annotation_survives_a_dropped_connection(server: FakeServer, tmp_path: Path) -> None:
    server.truncate_first = 1  # the first response stops at byte 5

    res = CliRunner().invoke(_load("aadr").main, ["--output-dir", str(tmp_path)])

    assert res.exit_code == 0, res.output
    assert (tmp_path / "aadr_v54.1_anno.tsv").read_bytes() == BODY
    assert not list(tmp_path.glob("*.part"))


def test_aadr_failure_exits_1_and_leaves_no_file(server: FakeServer, tmp_path: Path) -> None:
    server.truncate_first = 99

    res = CliRunner().invoke(_load("aadr").main, ["--output-dir", str(tmp_path)])

    assert res.exit_code == 1
    assert not (tmp_path / "aadr_v54.1_anno.tsv").exists()


def test_yfull_tree_is_a_numbered_release_with_its_version(
    server: FakeServer, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dest = tmp_path / "yfull_tree.json"
    monkeypatch.setattr(sys, "argv", ["download_yfull_tree.py", "-o", str(dest)])

    assert _load("yfull_tree").main() == 0

    assert dest.read_bytes() == BODY
    assert dest.with_suffix(".version").read_text().strip() == "14.06.0"
    assert all(u.startswith("https://") for u in server.urls)


def test_yfull_tree_failure_returns_1(
    server: FakeServer, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server.truncate_first = 99
    dest = tmp_path / "yfull_tree.json"
    monkeypatch.setattr(sys, "argv", ["download_yfull_tree.py", "-o", str(dest)])

    assert _load("yfull_tree").main() == 1
    assert not dest.exists()


def test_1kg_downloads_use_https_and_atomic_writes(
    server: FakeServer, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        sys, "argv", ["download_1kg_validation.py", "--output-dir", str(tmp_path), "--skip-vcf"]
    )

    assert _load("1kg_validation").main() == 0

    assert (tmp_path / "1kg_sample_panel.txt").read_bytes() == BODY
    assert (tmp_path / "ybrowse_snps_hg19.csv").read_bytes() == BODY
    assert server.urls and all(u.startswith("https://") for u in server.urls)
    assert not list(tmp_path.glob("*.part"))


def test_1kg_panel_failure_returns_1(
    server: FakeServer, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server.truncate_first = 99
    monkeypatch.setattr(
        sys, "argv", ["download_1kg_validation.py", "--output-dir", str(tmp_path), "--skip-vcf"]
    )

    assert _load("1kg_validation").main() == 1
