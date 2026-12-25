"""
Tests for reference-data downloads (task B3), with requests replaced by a fake server.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import threading
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest
from click.testing import CliRunner

from yallhap import cli, download, liftover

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
    def content(self) -> bytes:
        return self._body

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
        resp_headers = {"Accept-Ranges": "bytes", "ETag": '"fake"'}
        if start:
            resp_headers["Content-Range"] = f"bytes {start}-{len(full) - 1}/{len(full)}"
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


@pytest.fixture(autouse=True)
def fake_chain_pins(monkeypatch: pytest.MonkeyPatch) -> None:
    """Pin the chains this fake server serves, as yallhap pins the published ones."""
    for name in liftover.CHAIN_SHA256:
        body = next((b for suffix, b in ROUTES.items() if name.endswith(suffix)), BODY)
        monkeypatch.setitem(liftover.CHAIN_SHA256, name, hashlib.sha256(body).hexdigest())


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


class RangeServer:
    """A real local HTTP server with Range, If-Range and 416 support, whose file can change."""

    def __init__(
        self,
        body: bytes,
        etag: str | None = '"v1"',
        cut_at: int | None = None,
        honor_if_range: bool = True,
    ):
        self.body = body
        self.honor_if_range = honor_if_range
        self.etag = etag
        self.cut_at = cut_at  # the first full-length response stops sending here
        self.requests: list[dict[str, str]] = []
        outer = self

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args) -> None:
                pass

            def do_GET(self) -> None:
                outer.requests.append(dict(self.headers))
                body, total = outer.body, len(outer.body)
                start, status = 0, 200
                rng = self.headers.get("Range")
                same = self.headers.get("If-Range", outer.etag) == outer.etag
                if rng and (same or not outer.honor_if_range):
                    start = int(rng.split("=")[1].rstrip("-"))
                    if start >= total:
                        self.send_response(416)
                        self.send_header("Content-Range", f"bytes */{total}")
                        self.send_header("Content-Length", "0")
                        self.end_headers()
                        return
                    status = 206
                self.send_response(status)
                if outer.etag:
                    self.send_header("ETag", outer.etag)
                if status == 206:
                    self.send_header("Content-Range", f"bytes {start}-{total - 1}/{total}")
                self.send_header("Content-Length", str(total - start))
                self.end_headers()
                end = total
                if outer.cut_at is not None and start == 0:
                    end, outer.cut_at = outer.cut_at, None
                self.wfile.write(body[start:end])
                self.wfile.flush()
                self.close_connection = True

        self.httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.httpd.server_address[1]}/f"
        threading.Thread(
            target=self.httpd.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True
        ).start()

    def close(self) -> None:
        self.httpd.shutdown()
        self.httpd.server_close()


@pytest.fixture
def range_server(monkeypatch: pytest.MonkeyPatch):
    # small reads, so the bytes sent before a cut-off connection are written to the .part
    monkeypatch.setattr(download, "CHUNK_SIZE", 16)
    servers: list[RangeServer] = []

    def make(*args, **kwargs) -> RangeServer:
        servers.append(RangeServer(*args, **kwargs))
        return servers[-1]

    yield make
    for server in servers:
        server.close()


OLD = b"yesterday-" * 20
NEW = b"TODAY-----" * 20


class TestResumeValidation:
    """B3b: a leftover .part is resumed only if the server says it is the same file."""

    def test_changed_file_restarts_from_zero(self, tmp_path, range_server) -> None:
        server = range_server(OLD, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)
        assert 0 < (tmp_path / "f.csv.part").stat().st_size < len(OLD)

        server.body, server.etag = NEW, '"v2"'
        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == NEW
        assert server.requests[-2].get("If-Range") == '"v1"'
        assert not list(tmp_path.glob("f.csv.part*"))

    def test_unchanged_file_resumes(self, tmp_path, range_server) -> None:
        server = range_server(OLD, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)

        have = (tmp_path / "f.csv.part").stat().st_size

        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == OLD
        assert server.requests[-1]["Range"] == f"bytes={have}-"

    def test_part_without_a_validator_is_not_resumed(self, tmp_path, range_server) -> None:
        server = range_server(OLD, etag=None, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)

        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == OLD
        assert "Range" not in server.requests[-1]

    def test_complete_part_is_accepted_on_416(self, tmp_path, range_server) -> None:
        server = range_server(OLD, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)
        part = tmp_path / "f.csv.part"
        part.write_bytes(OLD)  # the rest arrived, the rename didn't

        result = download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == OLD
        assert result.size == len(OLD)
        assert not list(tmp_path.glob("f.csv.part*"))

    def test_part_longer_than_the_file_restarts(self, tmp_path, range_server) -> None:
        server = range_server(OLD, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)
        part = tmp_path / "f.csv.part"
        part.write_bytes(part.read_bytes() + b"x" * 500)

        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == OLD


class TestResumeEdgeCases:
    """B3b review: a 206 that doesn't validate must never leave a tail-only file."""

    def test_server_ignoring_if_range_cannot_splice_a_changed_file(
        self, tmp_path, range_server
    ) -> None:
        server = range_server(OLD, cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)

        server.body, server.etag, server.honor_if_range = NEW + b"more", '"v2"', False
        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == NEW + b"more"

    def test_unknown_total_is_not_resumed(self, tmp_path, monkeypatch) -> None:
        full = bytes(range(256)) * 40
        calls: list[dict[str, str]] = []

        def get(url, **kwargs):  # noqa: ARG001
            headers = kwargs.get("headers") or {}
            calls.append(headers)
            if len(calls) == 1:  # no Content-Length, then the connection resets
                resp = FakeResponse(full[:4000], 200, {"ETag": '"v1"'})
                inner = resp.iter_content

                def reset(chunk_size: int = 8192):
                    yield from inner(chunk_size)
                    raise download.requests.exceptions.ChunkedEncodingError("reset")

                resp.iter_content = reset  # type: ignore[method-assign]
                return resp
            start = int(headers["Range"].split("=")[1].rstrip("-")) if "Range" in headers else 0
            rng = {"Content-Range": f"bytes {start}-{len(full) - 1}/{len(full)}"} if start else {}
            return FakeResponse(full[start:], 206 if start else 200, {"ETag": '"v1"', **rng})

        monkeypatch.setattr(download.requests, "get", get)
        dest = tmp_path / "f.bin"

        download.fetch("https://x/f", dest, "f", progress=False)

        assert dest.read_bytes() == full

    def test_weak_etag_is_not_a_validator(self, tmp_path, range_server) -> None:
        server = range_server(OLD, etag='W/"v1"', cut_at=60)
        dest = tmp_path / "f.csv"
        with pytest.raises(OSError):
            download.fetch(server.url, dest, "f", retries=1, progress=False)

        download.fetch(server.url, dest, "f", progress=False)

        assert dest.read_bytes() == OLD
        assert "Range" not in server.requests[-1]
        assert "If-Range" not in server.requests[-1]

    def test_requests_ask_for_unencoded_bytes(self, tmp_path, range_server) -> None:
        server = range_server(OLD)

        download.fetch(server.url, tmp_path / "f.csv", "f", progress=False)

        assert server.requests[0]["Accept-Encoding"] == "identity"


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

    def test_force_discards_a_stale_partial_file(self, tmp_path, monkeypatch) -> None:
        server = _serve(monkeypatch, FakeServer())
        for name in ("ybrowse_snps_grch38.csv.part", "ybrowse_snps_grch38.csv.part.meta"):
            (tmp_path / name).write_bytes(b'STALE{"validator": "\\"fake\\""}')
        (tmp_path / "tree_14.06.0.zip.part").write_bytes(b"STALE")
        (tmp_path / "tree_14.06.0.zip.part.meta").write_bytes(b"{}")
        keep = tmp_path / "tree_notes.zip.partial"
        keep.write_bytes(b"mine")

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--force"])

        assert res.exit_code == 0, res.output
        assert all("Range" not in headers for headers in server.requests)
        assert (tmp_path / "ybrowse_snps_grch38.csv").read_bytes() == HG38_CSV
        assert not list(tmp_path.rglob("*.part")) + list(tmp_path.rglob("*.part.meta"))
        assert keep.exists()

    def test_tables_of_the_trees_snps_are_written(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())
        built: list = []
        monkeypatch.setattr(cli, "_build_snp_tables", built.append)
        args = ["download", "--data-dir", str(tmp_path)]

        first = CliRunner().invoke(cli.main, args)
        again = CliRunner().invoke(cli.main, args)  # every file present

        assert first.exit_code == again.exit_code == 0, first.output + again.output
        assert built == [tmp_path, tmp_path]

    def test_a_tree_that_cant_be_read_writes_no_table(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())  # its tree isn't YFull JSON

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert "classify writes them on its first run" in res.output
        assert not list(tmp_path.glob("*.tree-*"))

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


class TestChainPins:
    """A1b: chains already on disk are checked against the published ones, not just found."""

    # what 1.x saved as liftover/grch38-chm13v2.chain: the CHM13 -> GRCh38 chain
    REVERSED = b"chain 1000 chrY 62460029 + 7 1007 chrY 57227415 + 0 1000 1\n1000\n\n"

    def test_a_reversed_chain_left_by_1x_is_replaced_and_t2t_lifted_right(
        self, tmp_path, monkeypatch
    ) -> None:
        _serve(monkeypatch, FakeServer())
        chain = tmp_path / "liftover" / "grch38-chm13v2.chain"
        chain.parent.mkdir()
        chain.write_bytes(self.REVERSED)

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--t2t"])

        assert res.exit_code == 0, res.output
        assert "Replacing grch38-chm13v2.chain" in res.output
        assert chain.read_bytes() == ROUTES["grch38-chm13v2.chain"]
        lifted = (tmp_path / "ybrowse_snps_t2t.csv").read_text()
        assert '"t2tChrY","liftover:grch38-chm13v2","snp","17","17"' in lifted

    def test_a_served_chain_that_differs_from_the_pin_fails(self, tmp_path, monkeypatch) -> None:
        _serve(monkeypatch, FakeServer())
        monkeypatch.setitem(liftover.CHAIN_SHA256, "grch38-chm13v2.chain", "0" * 64)

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--t2t"])

        assert res.exit_code == 1
        assert "grch38-chm13v2.chain" in res.output and "sha256" in res.output
        assert not (tmp_path / "liftover" / "grch38-chm13v2.chain").exists()
        assert not (tmp_path / "ybrowse_snps_t2t.csv").exists()

    def test_present_chains_that_match_are_kept(self, tmp_path, monkeypatch) -> None:
        server = _serve(monkeypatch, FakeServer())
        args = ["download", "--data-dir", str(tmp_path), "--t2t"]
        assert CliRunner().invoke(cli.main, args).exit_code == 0
        server.urls.clear()

        res = CliRunner().invoke(cli.main, args)

        assert res.exit_code == 0, res.output
        assert not any("chain" in u for u in server.urls)

    @staticmethod
    def _stale_t2t(tmp_path) -> None:
        """A T2T file that 2.1.0 lifted with the reversed chain, recorded as such."""
        (tmp_path / "ybrowse_snps_t2t.csv").write_text("wrong positions")
        (tmp_path / "MANIFEST.json").write_text(
            json.dumps(
                {
                    "ybrowse_snps_t2t.csv": {
                        "derived_from": {"liftover/grch38-chm13v2.chain": "0" * 64}
                    }
                }
            )
        )

    def test_a_t2t_file_lifted_with_another_chain_is_rebuilt_by_a_plain_download(
        self, tmp_path, monkeypatch
    ) -> None:
        _serve(monkeypatch, FakeServer())
        self._stale_t2t(tmp_path)

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 0, res.output
        assert "ybrowse_snps_t2t.csv" in res.output and "not the published one" in res.output
        lifted = (tmp_path / "ybrowse_snps_t2t.csv").read_text()
        assert '"t2tChrY","liftover:grch38-chm13v2","snp","17","17"' in lifted

    def test_a_stale_t2t_file_is_removed_when_its_rebuild_fails(
        self, tmp_path, monkeypatch
    ) -> None:
        server = _serve(monkeypatch, FakeServer())
        monkeypatch.setitem(server.routes, "grch38-chm13v2.chain", b"not the chain")
        self._stale_t2t(tmp_path)

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--t2t"])

        assert res.exit_code == 1
        assert not (tmp_path / "ybrowse_snps_t2t.csv").exists()

    def test_no_lift_from_an_unpublished_chain_when_its_replacement_fails(
        self, tmp_path, monkeypatch
    ) -> None:
        server = _serve(monkeypatch, FakeServer())
        chain = tmp_path / "liftover" / "hg38ToHg19.over.chain.gz"
        chain.parent.mkdir()
        # right direction, but not the published file
        chain.write_bytes(
            gzip.compress(b"chain 1 chrY 57227415 + 0 1000 chrY 59373566 + 500 1500 1\n1000\n\n")
        )

        def offline_for_chains(url: str, **kwargs):
            if url.endswith(".chain.gz"):
                raise download.requests.ConnectionError("offline")
            return FakeServer.get(server, url, **kwargs)

        monkeypatch.setattr(download.requests, "get", offline_for_chains)

        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path)])

        assert res.exit_code == 1
        assert "not the published chain" in res.output
        assert not (tmp_path / "ybrowse_snps_grch37.csv").exists()


class TestStaleBundle:
    """B9: a plain download that replaces a bundle's file retires BUNDLE.json."""

    @staticmethod
    def _bundle(directory, tree: bytes, ybrowse: bytes) -> None:
        files = {
            "yfull_tree.json": {"sha256": hashlib.sha256(tree).hexdigest(), "mirrored": True},
            "ybrowse_snps_grch38.csv": {
                "sha256": hashlib.sha256(ybrowse).hexdigest(),
                "mirrored": False,
            },
        }
        (directory / "BUNDLE.json").write_text(json.dumps({"bundle": "t1", "files": files}))

    def _download(self, directory, monkeypatch):
        _serve(monkeypatch, FakeServer())
        return CliRunner().invoke(cli.main, ["download", "--data-dir", str(directory), "--force"])

    def test_replacing_a_mirrored_file_renames_bundle_json_and_says_so(
        self, tmp_path, monkeypatch
    ) -> None:
        self._bundle(tmp_path, b"an older tree", HG38_CSV)

        res = self._download(tmp_path, monkeypatch)

        assert res.exit_code == 0, res.output
        assert not (tmp_path / "BUNDLE.json").exists()
        assert (tmp_path / "BUNDLE.json.stale").is_file()
        assert "BUNDLE.json.stale" in res.output
        assert "yfull_tree.json" in res.output

    def test_refetching_identical_bytes_keeps_the_bundle(self, tmp_path, monkeypatch) -> None:
        self._bundle(tmp_path, BODY, HG38_CSV)  # what the fake server serves

        res = self._download(tmp_path, monkeypatch)

        assert res.exit_code == 0, res.output
        assert (tmp_path / "BUNDLE.json").is_file()
        assert not (tmp_path / "BUNDLE.json.stale").exists()

    def test_replacing_only_an_unmirrored_file_keeps_the_bundle(
        self, tmp_path, monkeypatch
    ) -> None:
        self._bundle(tmp_path, BODY, b"older ybrowse")

        res = self._download(tmp_path, monkeypatch)

        assert res.exit_code == 0, res.output
        assert (tmp_path / "BUNDLE.json").is_file()

    def test_download_without_a_bundle_leaves_none(self, tmp_path, monkeypatch) -> None:
        res = self._download(tmp_path, monkeypatch)

        assert res.exit_code == 0, res.output
        assert not list(tmp_path.glob("BUNDLE*"))
