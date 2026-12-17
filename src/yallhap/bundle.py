"""
Versioned, checksummed reference bundles.

A bundle is a JSON manifest naming a snapshot of the reference files (tree,
SNP databases, liftover chains, ISOGG lists) with the sha256 and size of
each, plus the URLs of mirrors that serve them. 'yallhap bundle create'
writes one from a data directory; 'yallhap download --bundle' fetches and
verifies one. Either way the manifest is kept as BUNDLE.json in the data
directory, and every result made from those files names the bundle.

Files are only accepted together: a file in a bundle directory that no
longer matches the manifest, or a tree and SNP database from two different
bundles, are refused.

YBrowse states no licence, so its SNP file and the files lifted from it are
listed by checksum but marked "mirrored": false and not uploaded. 'download
--bundle' takes them from upstream; when YBrowse has changed since, they
no longer match and results made with them name no bundle.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from datetime import date
from pathlib import Path

from yallhap.checksum import file_sha256
from yallhap.errors import InputError
from yallhap.liftover import CHAIN_SHA256

BUNDLE_FILE = "BUNDLE.json"
BUNDLE_FORMAT = 1
BUNDLE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")

# Every file a bundle may hold, relative to the data directory. Mirrors serve
# each under its base name, which is unique (Zenodo records have no folders).
MEMBERS = (
    "yfull_tree.json",
    "yfull_tree.version",
    "ybrowse_snps_grch38.csv",
    "ybrowse_snps_grch37.csv",
    "ybrowse_snps_t2t.csv",
    "isogg_snps_grch37.txt",
    "isogg_snps_grch38.txt",
    "liftover/hg38ToHg19.over.chain.gz",
    "liftover/grch38-chm13v2.chain",
    "liftover/hg19-chm13v2.chain",
)
_DOWNLOAD_MANIFEST = "MANIFEST.json"

# Published bundles: name -> manifest URL (Zenodo concept DOI 10.5281/zenodo.23737213)
PUBLISHED = {
    "2026.10": "https://zenodo.org/records/23737214/files/yallhap-reference-2026.10.json",
}
# sha256 of each published manifest, so a replaced Zenodo file is refused
PUBLISHED_SHA256 = {
    "2026.10": "f61c00e3d6717f85961abf4b053c8092b48873ad860b7ebd090e8287c8c5008c",
}

# Listed by checksum only: YBrowse data and files derived from it
NOT_MIRRORED = ("ybrowse_snps_grch38.csv", "ybrowse_snps_grch37.csv", "ybrowse_snps_t2t.csv")


def create_bundle(data_dir: Path, name: str, base_urls: Iterable[str]) -> Path:
    """
    Write a bundle manifest for the reference files in `data_dir`.

    Args:
        data_dir: Directory written by 'yallhap download'
        name: Bundle name, e.g. "2026.10"
        base_urls: Mirrors that will serve the files (each ending in "/")

    Returns:
        Path of the manifest, yallhap-reference-<name>.json in `data_dir`

    Raises:
        ValueError: If the name is not a plain word, there are no reference
            files, a file changed since it was downloaded, or a derived file
            was built from a different input than the one beside it
    """
    if not BUNDLE_NAME.fullmatch(name):
        raise InputError(f"bundle name {name!r} must be letters, digits, '.', '_' or '-'")
    downloaded = _read_json(data_dir / _DOWNLOAD_MANIFEST) or {}
    files = {
        rel: _member_entry(data_dir, rel, downloaded.get(rel, {})) for rel in _present(data_dir)
    }
    if not files:
        raise InputError(f"no reference files in {data_dir}; run 'yallhap download' first")
    _check_chains(files)
    _check_derived(files, data_dir)

    manifest = {
        "format": BUNDLE_FORMAT,
        "bundle": name,
        "created": date.today().isoformat(),
        "base_urls": list(base_urls),
        "files": files,
    }
    text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    path = data_dir / f"yallhap-reference-{name}.json"
    path.write_text(text)
    (data_dir / BUNDLE_FILE).write_text(text)
    return path


def _check_chains(files: dict[str, dict[str, object]]) -> None:
    """Raise ValueError for a liftover chain that isn't the published one."""
    for rel, entry in files.items():
        pin = CHAIN_SHA256.get(Path(rel).name)
        if pin is not None and entry["sha256"] != pin:
            raise InputError(
                f"{rel} is not the published chain (expected sha256 {pin[:12]}...); "
                "run 'yallhap download' to replace it"
            )


def _present(data_dir: Path) -> list[str]:
    return [rel for rel in MEMBERS if (data_dir / rel).is_file()]


def _member_entry(data_dir: Path, rel: str, recorded: dict[str, object]) -> dict[str, object]:
    """Manifest entry for one file: its checksum and size plus what the download recorded."""
    path = data_dir / rel
    sha256 = file_sha256(path)
    if recorded.get("sha256") not in (None, sha256):
        raise InputError(
            f"{rel} has changed since it was downloaded (sha256 {sha256[:12]}..., "
            f"{_DOWNLOAD_MANIFEST} has {str(recorded['sha256'])[:12]}...); "
            "re-run 'yallhap download --force'"
        )
    entry = {k: v for k, v in recorded.items() if k not in ("sha256", "size")}
    return {
        **entry,
        "sha256": sha256,
        "size": path.stat().st_size,
        "mirrored": rel not in NOT_MIRRORED,
    }


def _check_derived(files: dict[str, dict[str, object]], data_dir: Path) -> None:
    """A file built from others (the lifted GRCh37 file) must come from the ones bundled."""
    for rel, entry in files.items():
        derived_from = entry.get("derived_from")
        if not isinstance(derived_from, dict):
            continue
        for source, sha256 in derived_from.items():
            if source in files and files[source]["sha256"] != sha256:
                raise InputError(
                    f"{rel} was lifted from a different {source} than the one in {data_dir}; "
                    "re-run 'yallhap download' to rebuild it"
                )


def resolve_source(source: str) -> str:
    """
    Manifest location for 'download --bundle': a published bundle's name, a URL or a path.

    Raises:
        ValueError: If `source` looks like a bundle name but none is published by it
    """
    if source in PUBLISHED:
        return PUBLISHED[source]
    if "://" in source or Path(source).exists() or not BUNDLE_NAME.fullmatch(source):
        return source
    if source.endswith(".json"):
        return source  # a manifest path; the read reports it missing
    raise InputError(
        f"no published bundle is called {source!r}; published: {', '.join(PUBLISHED)}. "
        "Give a manifest file or https:// URL for others."
    )


def retire_stale_bundle(data_dir: Path, replaced: dict[str, str]) -> list[str]:
    """
    Rename BUNDLE.json to BUNDLE.json.stale if a download replaced one of its mirrored files.

    Args:
        data_dir: The data directory
        replaced: sha256 of each file just downloaded, by path relative to `data_dir`

    Returns:
        The replaced files that no longer match the bundle; BUNDLE.json is renamed
        only when there are some

    Raises:
        OSError: If the rename fails
    """
    try:
        listed = (read_bundle(data_dir) or {}).get("files", {})
    except ValueError:
        return []  # an unreadable BUNDLE.json is reported when it is read
    changed = [
        rel
        for rel, sha256 in replaced.items()
        if rel in listed
        and listed[rel].get("mirrored") is not False
        and listed[rel]["sha256"] != sha256
    ]
    if changed:
        (data_dir / BUNDLE_FILE).replace(data_dir / (BUNDLE_FILE + ".stale"))
    return changed


def read_bundle(directory: Path) -> dict | None:
    """The bundle manifest kept in `directory`, or None if there is none."""
    return _read_json(directory / BUNDLE_FILE)


def validate_manifest(manifest: object) -> dict:
    """
    Check a manifest from outside before using it.

    Raises:
        ValueError: If it is not a bundle manifest, names a file outside
            MEMBERS, or lacks a checksum, size or mirror
    """
    if not isinstance(manifest, dict) or manifest.get("format") != BUNDLE_FORMAT:
        raise InputError("not a yallhap reference bundle manifest (format 1)")
    name = manifest.get("bundle")
    if not isinstance(name, str) or not BUNDLE_NAME.fullmatch(name):
        raise InputError(f"bundle name {name!r} is not valid")
    base_urls = manifest.get("base_urls")
    if not base_urls or not all(isinstance(u, str) and u.startswith("https://") for u in base_urls):
        raise InputError("bundle manifest needs https:// base_urls")
    files = manifest.get("files")
    if not isinstance(files, dict) or not files:
        raise InputError("bundle manifest lists no files")
    for rel, entry in files.items():
        if rel not in MEMBERS:
            raise InputError(f"bundle manifest names {rel!r}, which is not a reference file")
        if not isinstance(entry, dict) or not re.fullmatch(
            r"[0-9a-f]{64}", str(entry.get("sha256"))
        ):
            raise InputError(f"bundle manifest has no sha256 for {rel}")
        if not isinstance(entry.get("size"), int):
            raise InputError(f"bundle manifest has no size for {rel}")
    return manifest


def bundle_of(files: Iterable[tuple[Path | None, str | None]]) -> str | None:
    """
    The bundle a set of loaded files comes from, or None.

    Args:
        files: (path the file was loaded from, its sha256) for each file

    Returns:
        The bundle name when every file is a member of the same bundle,
        otherwise None (files outside any bundle are allowed)

    Raises:
        ValueError: If a file in a bundle directory doesn't match the bundle,
            or the files belong to different bundles
    """
    names: set[str] = set()
    outside = False
    for path, sha256 in files:
        if path is None or sha256 is None:
            outside = True
            continue
        manifest = read_bundle(path.parent)
        entry = (manifest or {}).get("files", {}).get(path.name)
        if manifest is None or entry is None:
            outside = True
            continue
        if entry.get("sha256") != sha256 and entry.get("mirrored") is False:
            # Upstream (YBrowse) has changed since the bundle: usable, but not the bundle's
            outside = True
            continue
        if entry.get("sha256") != sha256:
            raise InputError(
                f"{path} does not match bundle {manifest['bundle']} (sha256 "
                f"{sha256[:12]}..., bundle has {str(entry.get('sha256'))[:12]}...). Re-run "
                f"'yallhap download --bundle' or remove {path.parent / BUNDLE_FILE}"
            )
        names.add(str(manifest["bundle"]))
    if len(names) > 1:
        raise InputError(
            f"reference files come from different reference bundles: {', '.join(sorted(names))}"
        )
    return None if outside or not names else names.pop()


def _read_json(path: Path) -> dict | None:
    try:
        data = json.loads(path.read_text())
    except FileNotFoundError:
        return None
    except (OSError, json.JSONDecodeError) as e:
        raise InputError(f"cannot read {path}: {e}") from e
    return data if isinstance(data, dict) else None
