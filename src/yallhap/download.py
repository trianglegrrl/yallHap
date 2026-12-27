"""
Download reference data files safely.

Each file is streamed to `<name>.part` and moved into place only once it is
complete, so an interrupted or truncated transfer can never pass for a valid
file. Failed transfers are retried, resuming from the partial file when the
server supports byte ranges. Every completed file is recorded, with its URL,
size and sha256, in MANIFEST.json in the download directory.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
import zipfile
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any

import click

from yallhap.bundle import BUNDLE_FILE, PUBLISHED_SHA256, resolve_source, validate_manifest
from yallhap.checksum import file_sha256
from yallhap.errors import InputError
from yallhap.tree import release_path

RETRIES = 3
CHUNK_SIZE = 1 << 16
MANIFEST_NAME = "MANIFEST.json"

# YFull publishes each tree release as YTree/ytree/tree_<release>.zip
YFULL_BASE_URL = "https://raw.githubusercontent.com/YFullTeam/YTree/master"
YFULL_RELEASE = re.compile(r"\d+\.\d+\.\d+")

if TYPE_CHECKING:
    import requests


def _requests() -> Any:
    """
    The requests module, imported when a download first needs it.

    Importing it takes about as long as importing numpy, and classifying never downloads.
    """
    import requests

    return requests


def __getattr__(name: str) -> Any:
    """`download.requests`, as when the module imported it at the top."""
    if name == "requests":
        return _requests()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


@dataclass(frozen=True)
class FetchResult:
    """A completed download."""

    url: str
    path: Path
    size: int
    sha256: str
    # Extra manifest fields: the YFull release, or what a derived file was built from
    notes: dict[str, object] = field(default_factory=dict)


def fetch(
    url: str,
    dest: Path,
    label: str,
    timeout: int = 300,
    retries: int = RETRIES,
    progress: bool = True,
) -> FetchResult:
    """
    Download `url` to `dest`, resuming and retrying on failure.

    Args:
        url: URL to download
        dest: Final path of the file
        label: Name shown in progress output
        timeout: Per-request timeout in seconds
        retries: Attempts before giving up
        progress: Show a progress bar on stderr

    Returns:
        FetchResult for the completed file

    Raises:
        OSError: If every attempt failed (the last error is chained)
    """
    part = dest.with_name(dest.name + ".part")
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            _fetch_once(url, part, label, timeout, progress)
            os.replace(part, dest)
            return FetchResult(url, dest, dest.stat().st_size, file_sha256(dest))
        except OSError as e:  # requests' errors are OSErrors
            last_error = e
            if attempt < retries:
                click.echo(f"  {label}: {e}; retrying ({attempt}/{retries - 1})", err=True)
                time.sleep(2 ** (attempt - 1))
    raise OSError(f"{label}: download failed after {retries} attempts: {last_error}") from (
        last_error
    )


def _meta_path(part: Path) -> Path:
    return part.with_name(part.name + ".meta")


def _discard(part: Path) -> None:
    part.unlink(missing_ok=True)
    _meta_path(part).unlink(missing_ok=True)


def discard_partial(dest: Path) -> None:
    """Delete the partial download of `dest` and the validator stored beside it."""
    _discard(dest.with_name(dest.name + ".part"))


def _read_meta(part: Path) -> dict[str, object]:
    try:
        meta = json.loads(_meta_path(part).read_text())
    except (OSError, ValueError):
        return {}
    return meta if isinstance(meta, dict) else {}


def _content_range_total(header: str | None) -> int | None:
    """The total in a Content-Range such as 'bytes 5-9/10' or 'bytes */10'."""
    match = re.fullmatch(r"bytes\s+(?:\d+-\d+|\*)/(\d+)", (header or "").strip())
    return int(match.group(1)) if match else None


def _validator(response: requests.Response) -> str | None:
    """What identifies this version of the file for If-Range: a strong ETag, else Last-Modified."""
    etag = response.headers.get("ETag")
    if etag and not etag.startswith("W/"):
        return etag
    return response.headers.get("Last-Modified")


def _fetch_once(url: str, part: Path, label: str, timeout: int, progress: bool) -> None:
    """
    One attempt: append to `part` from where it stopped, then check it is complete.

    A partial file is resumed only if the server vouches that it is the same file:
    the strong ETag or Last-Modified stored beside it goes out as If-Range, and
    the response must be a 206 whose total matches the stored one. Anything else
    (no stored validator or total, a 200, a different total) starts over from zero.
    Bytes are requested unencoded, since Range counts encoded bytes.
    """
    have = part.stat().st_size if part.exists() else 0
    meta = _read_meta(part)
    validator = meta.get("validator")
    if have and not (isinstance(validator, str) and isinstance(meta.get("total"), int)):
        have = 0  # nothing says what this partial file is a part of
    headers = {"Accept-Encoding": "identity"}
    if have and isinstance(validator, str):
        headers.update({"Range": f"bytes={have}-", "If-Range": validator})
    response = _requests().get(url, stream=True, timeout=timeout, headers=headers)
    try:
        if have and response.status_code == 416:
            if (
                _content_range_total(response.headers.get("Content-Range"))
                == have
                == meta.get("total")
            ):
                _meta_path(part).unlink(missing_ok=True)
                return  # the partial file is the whole file
            response.close()
            _discard(part)  # it doesn't fit the server's file: start over
            return _fetch_once(url, part, label, timeout, progress)
        response.raise_for_status()
        total = _content_range_total(response.headers.get("Content-Range"))
        if have and (response.status_code != 206 or total != meta.get("total")):
            # the file changed, or the server ignored the range: start over
            response.close()
            _discard(part)
            return _fetch_once(url, part, label, timeout, progress)
        expected = _expected_size(response, have)
        if not have:
            _meta_path(part).write_text(
                json.dumps(
                    {
                        "validator": _validator(response),
                        "total": expected,
                    }
                )
            )

        with open(part, "ab" if have else "wb") as f:
            chunks = (c for c in response.iter_content(chunk_size=CHUNK_SIZE) if c)
            if progress and expected is not None:
                with click.progressbar(length=expected, label=label, file=sys.stderr) as bar:
                    bar.update(have)
                    for chunk in chunks:
                        f.write(chunk)
                        bar.update(len(chunk))
            else:
                if progress:
                    click.echo(f"Downloading {label}...", err=True)
                for chunk in chunks:
                    f.write(chunk)
    finally:
        response.close()

    size = part.stat().st_size
    if size == 0:
        raise OSError(f"{label}: server returned an empty file")
    if expected is not None and size != expected:
        raise OSError(f"{label}: transfer truncated at {size:,} of {expected:,} bytes")
    _meta_path(part).unlink(missing_ok=True)


def _expected_size(response: requests.Response, have: int) -> int | None:
    """Full file size implied by the headers, or None when they can't say."""
    if response.headers.get("Content-Encoding"):
        return None  # Content-Length is the compressed size; the body is decoded
    length = response.headers.get("Content-Length")
    if length is None:
        return None
    return have + int(length)


def latest_yfull_release(timeout: int = 30) -> str:
    """The current YFull tree release number, from YTree's current_version.txt."""
    response = _requests().get(f"{YFULL_BASE_URL}/current_version.txt", timeout=timeout)
    response.raise_for_status()
    release = str(response.text).strip()
    if not YFULL_RELEASE.fullmatch(release):
        raise OSError(f"YFull current_version.txt holds {release[:40]!r}, not a release number")
    return release


def fetch_yfull_tree(release: str, dest: Path, progress: bool = True) -> FetchResult:
    """
    Download YFull tree `release` to `dest` and record the release beside it.

    The release archive holds one file, tree_<release>.json, which is
    extracted to `dest`; the release number goes to `dest` with a .version
    suffix, where Tree.from_json reads it.
    """
    if not YFULL_RELEASE.fullmatch(release):
        raise InputError(f"{release!r} is not a YFull release number such as 14.06.0")
    url = f"{YFULL_BASE_URL}/ytree/tree_{release}.zip"
    archive_path = dest.with_name(f"tree_{release}.zip")
    fetch(url, archive_path, f"YFull tree {release}", progress=progress)
    try:
        with zipfile.ZipFile(archive_path) as archive:
            content = archive.read(f"tree_{release}.json")
    except (zipfile.BadZipFile, KeyError) as e:
        raise OSError(f"YFull tree {release}: unexpected archive: {e}") from e
    finally:
        archive_path.unlink(missing_ok=True)

    part = dest.with_name(dest.name + ".part")
    part.write_bytes(content)
    os.replace(part, dest)
    release_path(dest).write_text(release + "\n")
    return FetchResult(url, dest, len(content), file_sha256(dest), {"release": release})


def fetch_bundle(source: str, data_dir: Path, progress: bool = True) -> dict:
    """
    Download and verify every file of a reference bundle into `data_dir`.

    Files already present with the right sha256 are kept. Each file is tried
    from each mirror in turn; one whose checksum doesn't match is deleted.
    Files the bundle doesn't mirror ("mirrored": false, the YBrowse ones) are
    left to the caller. BUNDLE.json and MANIFEST.json are written only when
    every mirrored file verified.

    Args:
        source: Published bundle name (e.g. "2026.10"), or path or https:// URL of a manifest
        data_dir: Directory to fill

    Returns:
        The manifest

    Raises:
        ValueError: If the manifest is invalid, or a published one doesn't match its pinned sha256
        OSError: If a file can't be fetched from any mirror or fails its checksum
    """
    manifest = validate_manifest(
        _load_manifest(resolve_source(source), PUBLISHED_SHA256.get(source))
    )
    for rel, entry in manifest["files"].items():
        if entry.get("mirrored") is False:
            continue
        dest = data_dir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        if is_present(dest) and file_sha256(dest) == entry["sha256"]:
            click.echo(f"Skipping {rel} (verified)", err=True)
            continue
        _fetch_member(manifest["base_urls"], rel, entry, dest, progress)

    text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    (data_dir / MANIFEST_NAME).write_text(json.dumps(manifest["files"], indent=2) + "\n")
    (data_dir / BUNDLE_FILE).write_text(text)
    return manifest


def _load_manifest(source: str, expected_sha256: str | None) -> object:
    """Read a manifest; a published one must match the sha256 pinned for it."""
    if source.startswith("https://"):
        response = _requests().get(source, timeout=60)
        response.raise_for_status()
        if expected_sha256 is not None:
            actual = hashlib.sha256(response.content).hexdigest()
            if actual != expected_sha256:
                raise InputError(
                    f"the manifest at {source} has sha256 {actual[:12]}..., but yallhap pins "
                    f"{expected_sha256[:12]}... for it; it was not used"
                )
        return json.loads(response.text)
    if "://" in source:
        raise InputError(f"bundle manifest must be a file or an https:// URL, not {source}")
    return json.loads(Path(source).read_text())


def _fetch_member(
    base_urls: list[str], rel: str, entry: dict[str, object], dest: Path, progress: bool
) -> None:
    """Fetch one bundle file from the first mirror that serves it intact."""
    errors: list[str] = []
    for base in base_urls:
        url = base.rstrip("/") + "/" + Path(rel).name
        try:
            result = fetch(url, dest, rel, progress=progress)
        except OSError as e:
            errors.append(str(e))
            continue
        if result.sha256 == entry["sha256"] and result.size == entry["size"]:
            return
        dest.unlink()
        errors.append(
            f"{rel} from {url}: sha256 {result.sha256[:12]}... does not match the bundle's "
            f"{str(entry['sha256'])[:12]}..."
        )
    raise OSError("; ".join(errors))


def is_present(path: Path) -> bool:
    """A previously downloaded file counts only if it is non-empty."""
    return path.is_file() and path.stat().st_size > 0


def record(directory: Path, results: list[FetchResult]) -> Path:
    """Add completed downloads to MANIFEST.json in `directory`, keeping earlier entries."""
    manifest_path = directory / MANIFEST_NAME
    manifest: dict[str, dict[str, object]] = {}
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
    now = datetime.now(UTC).isoformat(timespec="seconds")
    for result in results:
        entry: dict[str, object] = {
            "url": result.url,
            "size": result.size,
            "sha256": result.sha256,
            "downloaded": now,
        }
        entry.update(result.notes)
        manifest[result.path.relative_to(directory).as_posix()] = entry
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return manifest_path
