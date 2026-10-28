"""
Tests for reference-data downloads (task B3), with requests replaced by a fake server.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import zipfile

import pytest
from click.testing import CliRunner

from yallhap import cli, download

BODY = b"0123456789"


def _tree_zip(release: str, body: bytes = BODY) -> bytes:
    """A YFull release archive as published in YTree/ytree/."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr(f"tree_{release}.json", body)
    return buffer.getvalue()


HG38_CSV = (
    b'"seqid","source","type","start","end","score","strand","phase","Name","ID",'
    b'"allele_anc","allele_der","YCC_haplogroup","ISOGG_haplogroup","mutation",'
    b'"count_tested","count_derived","ref","comment"\n'
    b'"chrY","point","snp","10","10",".","+",".","S10","S10","C","T","R","R","C to T",'
    b'"0","0","ref","."\n'
)
# hg38 chrY [0, 1000) -> hg19 [100, 1100)
HG38_TO_HG19 = gzip.compress(
    b"chain 1000 chrY 57227415 + 0 1000 chrY 59373566 + 100 1100 1\n1000\n\n"
)

# URL suffix -> body; every other URL serves BODY
ROUTES = {
    "current_version.txt": b"14.06.0\n",
    "tree_14.06.0.zip": _tree_zip("14.06.0"),
    "tree_14.05.0.zip": _tree_zip("14.05.0", b"older"),
    "snps_hg38.csv": HG38_CSV,
    "hg38ToHg19.over.chain.gz": HG38_TO_HG19,
    "grch38-chm13v2.chain": b"chain 1000 chrY 57227415 + 0 1000 chrY 62460029 + 7 1007 1\n1000\n\n",
}


class FakeResponse:
    def __init__(self, body: bytes, status: int = 200, headers: dict[str, str] | None = None):
        self._body = body
        self.status_code = status
        self.headers = headers or {}

    @property
    def text(self) -> str:
        return self._body.decode()

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise download.requests.HTTPError(f"HTTP {self.status_code}")

    def iter_content(self, chunk_size: int = 8192):  # noqa: ARG002 - requests' signature
        for i in range(0, len(self._body), 3):
            yield self._body[i : i + 3]

    def close(self) -> None:
        pass


class FakeServer:
    """Serves BODY; the first `truncate_first` responses drop at byte 5 of the file."""

    def __init__(self, truncate_first: int = 0, length_header: bool = True, encoding: str = ""):
        self.routes = ROUTES
        self.urls: list[str] = []
        self.truncate_first = truncate_first
        self.length_header = length_header
        self.encoding = encoding
        self.requests: list[dict[str, str]] = []

    def get(self, url: str, **kwargs):
        headers = kwargs.get("headers") or {}
        self.requests.append(headers)
        self.urls.append(url)
        full = next((b for suffix, b in self.routes.items() if url.endswith(suffix)), BODY)
        start = int(headers["Range"].split("=")[1].rstrip("-")) if "Range" in headers else 0
        body = full[start:]
        status = 206 if start else 200
        resp_headers = {"Accept-Ranges": "bytes"}
        if self.length_header:
            resp_headers["Content-Length"] = str(len(body))
        if self.encoding:
            resp_headers["Content-Encoding"] = self.encoding
            resp_headers["Content-Length"] = "3"  # compressed size, not the decoded body's
        if len(self.requests) <= self.truncate_first:
            body = full[start:5]  # the connection drops at byte 5 of the file
        return FakeResponse(body, status, resp_headers)


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(download.time, "sleep", lambda _s: None)


def _serve(monkeypatch: pytest.MonkeyPatch, server: FakeServer) -> FakeServer:
    monkeypatch.setattr(download.requests, "get", server.get)
    return server


class TestFetch:
    def test_complete_download_is_moved_into_place(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())
        dest = tmp_path / "f.csv"

        result = download.fetch("https://x/f", dest, "f", progress=False)

        assert dest.read_bytes() == BODY
        assert not (tmp_path / "f.csv.part").exists()
        assert result.sha256 == hashlib.sha256(BODY).hexdigest()
        assert result.size == len(BODY)

    def test_truncated_transfer_never_becomes_the_file(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer(truncate_first=99))
        dest = tmp_path / "f.csv"

        with pytest.raises(OSError, match="truncated"):
            download.fetch("https://x/f", dest, "f", progress=False)
        assert not dest.exists()

    def test_retry_resumes_from_the_partial_file(self, tmp_path, monkeypatch) -> None:
        server = _serve(monkeypatch, FakeServer(truncate_first=1))
        dest = tmp_path / "f.csv"

        download.fetch("https://x/f", dest, "f", progress=False)

        assert dest.read_bytes() == BODY
        assert server.requests[1].get("Range") == "bytes=5-"

    def test_missing_content_length_is_fine(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer(length_header=False))
        dest = tmp_path / "f.csv"

        download.fetch("https://x/f", dest, "f", progress=True)

        assert dest.read_bytes() == BODY

    def test_compressed_transfer_is_not_called_truncated(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer(encoding="gzip"))
        dest = tmp_path / "f.csv"

        download.fetch("https://x/f", dest, "f", progress=False)

        assert dest.read_bytes() == BODY


class TestDownloadCommand:
    def test_empty_leftover_is_refetched_and_manifest_written(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())
        for name in ("yfull_tree.json", "ybrowse_snps_grch38.csv"):
            (tmp_path / name).write_bytes(b"")

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert (tmp_path / "yfull_tree.json").read_bytes() == BODY
        manifest = json.loads((tmp_path / "MANIFEST.json").read_text())
        entry = manifest["ybrowse_snps_grch38.csv"]
        assert entry["sha256"] == hashlib.sha256(HG38_CSV).hexdigest()
        assert entry["url"].startswith("https://")

    def test_failure_says_rerun_fetches_only_the_rest(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer(truncate_first=99))

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code != 0
        assert "--force" not in res.output
        assert "Re-run" in res.output


class TestYFullRelease:
    """E1: the tree comes from a numbered YFull release, recorded beside it."""

    def test_latest_release_is_pinned_and_recorded(self, tmp_path, monkeypatch) -> None:
        server = _serve(monkeypatch, FakeServer())

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert (tmp_path / "yfull_tree.json").read_bytes() == BODY
        assert (tmp_path / "yfull_tree.version").read_text().strip() == "14.06.0"
        assert any(u.endswith("/ytree/tree_14.06.0.zip") for u in server.urls)
        assert "14.06.0" in res.output
        entry = json.loads((tmp_path / "MANIFEST.json").read_text())["yfull_tree.json"]
        assert entry["release"] == "14.06.0"
        assert entry["sha256"] == hashlib.sha256(BODY).hexdigest()

    def test_a_named_release_can_be_fetched(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())

        res = CliRunner().invoke(
            cli.main, ["download", "--data-dir", str(tmp_path), "--yfull-release", "14.05.0"]
        )

        assert res.exit_code == 0, res.output
        assert (tmp_path / "yfull_tree.json").read_bytes() == b"older"
        assert (tmp_path / "yfull_tree.version").read_text().strip() == "14.05.0"

    def test_malformed_release_is_refused(self, tmp_path) -> None:
        res = CliRunner().invoke(
            cli.main, ["download", "--data-dir", str(tmp_path), "--yfull-release", "../x"]
        )

        assert res.exit_code == 2
        assert "14.06.0" in res.output  # the error shows the expected form


class TestGRCh37FromLiftover:
    """E2: the GRCh37 file is lifted from the current GRCh38 one, not YBrowse's 2017 file."""

    def test_grch37_is_built_by_liftover(self, tmp_path, monkeypatch) -> None:
        server = _serve(monkeypatch, FakeServer())

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert not any(u.endswith("snps_hg19.csv") for u in server.urls)
        lifted = (tmp_path / "ybrowse_snps_grch37.csv").read_text()
        assert '"hg19ChrY","liftover:hg38ToHg19","snp","110","110"' in lifted
        entry = json.loads((tmp_path / "MANIFEST.json").read_text())["ybrowse_snps_grch37.csv"]
        assert entry["lifted"] == 1
        assert entry["derived_from"]["ybrowse_snps_grch38.csv"] == (
            hashlib.sha256(HG38_CSV).hexdigest()
        )
        assert entry["derived_from"]["liftover/hg38ToHg19.over.chain.gz"] == (
            hashlib.sha256(HG38_TO_HG19).hexdigest()
        )

    def test_a_2017_grch37_file_is_replaced_without_force(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())
        old = tmp_path / "ybrowse_snps_grch37.csv"
        old.write_bytes(HG38_CSV.replace(b'"chrY","point"', b'"hg19ChrY","point"'))

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert b"liftover:hg38ToHg19" in old.read_bytes()


def test_t2t_positions_are_built_once_at_download(tmp_path, monkeypatch) -> None:
    _serve(monkeypatch, FakeServer())

    res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--t2t"])

    assert res.exit_code == 0, res.output
    lifted = (tmp_path / "ybrowse_snps_t2t.csv").read_text()
    assert '"t2tChrY","liftover:grch38-chm13v2","snp","17","17"' in lifted
    entry = json.loads((tmp_path / "MANIFEST.json").read_text())["ybrowse_snps_t2t.csv"]
    assert entry["lifted"] == 1
