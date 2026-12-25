"""
Command-line interface for yallhap.

Provides pipeline-friendly CLI with proper exit codes and output formats.
"""

from __future__ import annotations

import sys
import traceback
from dataclasses import asdict
from pathlib import Path
from typing import Any, TypedDict

import click
import requests

from yallhap import __version__, snp_table
from yallhap.bundle import BUNDLE_FILE, create_bundle, retire_stale_bundle
from yallhap.bundle import MEMBERS as BUNDLE_MEMBERS

# The commands live in their own modules; yallhap.cli keeps the group, download and
# bundle, and the names other code and the tests import from it
from yallhap.cli_batch import BATCH_COLUMNS as BATCH_COLUMNS
from yallhap.cli_batch import _classify_file as _classify_file
from yallhap.cli_batch import _init_worker as _init_worker
from yallhap.cli_batch import batch as batch
from yallhap.cli_classify import _na_note as _na_note
from yallhap.cli_classify import classify as classify
from yallhap.cli_common import EXIT_CODES_HELP as EXIT_CODES_HELP
from yallhap.cli_common import EXIT_FILE_NOT_FOUND as EXIT_FILE_NOT_FOUND
from yallhap.cli_common import EXIT_FILES_FAILED as EXIT_FILES_FAILED
from yallhap.cli_common import EXIT_INTERNAL as EXIT_INTERNAL
from yallhap.cli_common import EXIT_INTERRUPTED as EXIT_INTERRUPTED
from yallhap.cli_common import EXIT_INVALID_INPUT as EXIT_INVALID_INPUT
from yallhap.cli_common import EXIT_NO_CALL as EXIT_NO_CALL
from yallhap.cli_common import T2T_CHAINS as T2T_CHAINS
from yallhap.cli_common import _ancient_filter_defaults as _ancient_filter_defaults
from yallhap.cli_common import _atomic_write as _atomic_write
from yallhap.cli_common import _exit_on_error, _load_tree
from yallhap.cli_common import _is_bam_file as _is_bam_file
from yallhap.cli_common import _load_snp_database as _load_snp_database
from yallhap.cli_common import _prepare_t2t_database as _prepare_t2t_database
from yallhap.cli_common import data_dir_option as data_dir_option
from yallhap.download import (
    YFULL_RELEASE,
    FetchResult,
    discard_partial,
    fetch,
    fetch_bundle,
    fetch_yfull_tree,
    file_sha256,
    is_present,
    latest_yfull_release,
    record,
)
from yallhap.errors import InputError
from yallhap.liftover import (
    CHAIN_SHA256,
    HG38_TO_HG19_CHAIN,
    LIFTED_PREFIX,
    TARGETS,
    LiftSummary,
    is_lifted_file,
    lift_ybrowse,
    unpublished_chain,
)
from yallhap.skill_install import install_skill
from yallhap.tree import Tree as Tree
from yallhap.tree import read_release


class _DownloadFile(TypedDict):
    """Type definition for download file entries."""

    url: str
    path: Path
    label: str


YBROWSE_GRCH38_URL = "https://ybrowse.org/gbrowse2/gff/snps_hg38.csv"


class _Main(click.Group):
    """
    The command group. Ctrl-C in any command exits 130, not click's 1 ("Aborted!"), with
    the traceback first under --debug.
    """

    def invoke(self, ctx: click.Context) -> Any:
        try:
            return super().invoke(ctx)
        except KeyboardInterrupt as interrupt:
            if ctx.params.get("debug"):
                # Through click, so the stream is click's stderr (a test can tell)
                click.echo("".join(traceback.format_exception(interrupt)), err=True)
            click.echo("Interrupted", err=True)
            ctx.exit(EXIT_INTERRUPTED)


@click.group(cls=_Main, context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(version=__version__, prog_name="yallhap")
@click.option("--debug", is_flag=True, help="Print the full traceback when a command fails")
def main(debug: bool) -> None:
    """
    yallHap: Modern Y-chromosome haplogroup inference.

    A pipeline-friendly tool for Y-chromosome haplogroup classification
    supporting modern and ancient DNA with probabilistic confidence scoring.
    """
    pass


main.add_command(classify)
main.add_command(batch)


def _download_bundle(source: str, output_dir: Path) -> None:
    try:
        manifest = fetch_bundle(source, output_dir)
        changed = _fetch_unmirrored(manifest, output_dir)
    except (OSError, ValueError, requests.RequestException) as e:
        click.echo(f"Bundle download failed: {e}", err=True)
        sys.exit(EXIT_FILES_FAILED)
    _build_snp_tables(output_dir)
    name = manifest["bundle"]
    click.echo(f"\nReference bundle {name}: files in {output_dir}/", err=True)
    for rel in changed:
        click.echo(
            f"Note: {rel} has changed since bundle {name} (YBrowse updates daily and isn't "
            f"mirrored), so results made with it won't name bundle {name}.",
            err=True,
        )


def _build_snp_tables(output_dir: Path) -> None:
    """Cut each SNP file to the tree's SNPs (yallhap.snp_table); classify does it otherwise."""
    click.echo("Writing each SNP database's table of the tree's SNPs...", err=True)
    try:
        built = snp_table.build_tables(output_dir)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as e:
        click.echo(f"  Not written ({e}); classify writes them on its first run.", err=True)
        return
    for path in built:
        click.echo(f"  {path.name}", err=True)


def _retire_bundle(output_dir: Path, completed: list[FetchResult]) -> None:
    """Set BUNDLE.json aside if the download replaced files it vouches for."""
    replaced = {r.path.relative_to(output_dir).as_posix(): r.sha256 for r in completed}
    try:
        changed = retire_stale_bundle(output_dir, replaced)
    except OSError as e:
        click.echo(f"Could not rename {BUNDLE_FILE}: {e}", err=True)
        return
    if changed:
        click.echo(
            f"Renamed {BUNDLE_FILE} to {BUNDLE_FILE}.stale: {', '.join(changed)} no longer "
            "match it, and classify refuses files that differ from their bundle. Re-create "
            "it with 'yallhap bundle create' if you want one for these files.",
            err=True,
        )


def _fetch_unmirrored(manifest: dict, output_dir: Path) -> list[str]:
    """Get the bundle's YBrowse files from upstream; return those that differ from it."""
    files = manifest["files"]
    unmirrored = [rel for rel in BUNDLE_MEMBERS if files.get(rel, {}).get("mirrored") is False]
    results: list[FetchResult] = []
    changed: list[str] = []
    for rel in unmirrored:  # GRCh38 comes first: the lifted files are built from it
        dest = output_dir / rel
        if is_present(dest) and file_sha256(dest) == files[rel]["sha256"]:
            click.echo(f"Skipping {rel} (matches the bundle)", err=True)
            continue
        if rel == "ybrowse_snps_grch38.csv":
            result = fetch(YBROWSE_GRCH38_URL, dest, "YBrowse SNPs (GRCh38)")
        else:
            target = next(t for t, (_, _, name) in TARGETS.items() if name == rel)
            result = _build_lifted(output_dir, target)
        results.append(result)
        if result.sha256 != files[rel]["sha256"]:
            changed.append(rel)
    if results:
        record(output_dir, results)
    return changed


def _needs_fetch(path: Path) -> bool:
    """Whether a file must be downloaded: missing, or a chain that isn't the published one."""
    if not is_present(path):
        return True
    pin = CHAIN_SHA256.get(path.name)
    if pin is None:
        return False
    sha256 = file_sha256(path)
    if sha256 == pin:
        return False
    click.echo(
        f"Replacing {path.name}: it is not the published chain "
        f"(sha256 {sha256[:12]}..., expected {pin[:12]}...)",
        err=True,
    )
    return True


def _check_pin(result: FetchResult) -> None:
    """Delete a downloaded chain that isn't the published one and raise OSError."""
    pin = CHAIN_SHA256.get(result.path.name)
    if pin is None or result.sha256 == pin:
        return
    result.path.unlink()
    raise OSError(
        f"{result.path.name} from {result.url} has sha256 {result.sha256[:12]}..., but the "
        f"published chain has {pin[:12]}...; it was not kept"
    )


def _build_lifted(output_dir: Path, target: str) -> FetchResult:
    """Lift the downloaded GRCh38 SNP file to `target` (see yallhap.liftover)."""
    chain_name, _, filename = TARGETS[target]
    chain_file = HG38_TO_HG19_CHAIN[1] if target == "grch37" else T2T_CHAINS["grch38"][1]
    hg38 = output_dir / "ybrowse_snps_grch38.csv"
    chain = output_dir / "liftover" / chain_file
    dest = output_dir / filename
    sources = {"ybrowse_snps_grch38.csv": hg38, f"liftover/{chain_file}": chain}
    missing = [name for name, path in sources.items() if not is_present(path)]
    if missing:
        raise FileNotFoundError(f"needs {', '.join(missing)}")
    pin = CHAIN_SHA256[chain_file]
    if file_sha256(chain) != pin:
        raise InputError(
            f"liftover/{chain_file} is not the published chain (expected sha256 {pin[:12]}...); "
            "not lifting from it"
        )

    click.echo(f"Building {target} SNP positions by liftover from GRCh38...", err=True)
    summary: LiftSummary = lift_ybrowse(hg38, chain, dest, target)
    click.echo(
        f"  {summary.lifted:,} of {summary.rows:,} GRCh38 SNPs lifted to {dest}; not lifted: "
        f"{summary.unmapped:,} outside the chain, {summary.other_strand:,} minus strand, "
        f"{summary.multiple:,} several places, {summary.other_contig:,} other contigs",
        err=True,
    )
    notes: dict[str, object] = {
        "derived_from": {name: file_sha256(path) for name, path in sources.items()},
        **asdict(summary),
    }
    source = LIFTED_PREFIX + chain_name
    return FetchResult(source, dest, dest.stat().st_size, file_sha256(dest), notes)


def _check_yfull_release(
    _ctx: click.Context, _param: click.Parameter, value: str | None
) -> str | None:
    if value is not None and not YFULL_RELEASE.fullmatch(value):
        raise click.BadParameter(f"{value!r} is not a YFull release number such as 14.06.0")
    return value


@main.command()
@click.option(
    "--data-dir",
    "--output-dir",
    "-o",
    "output_dir",
    type=click.Path(file_okay=False, path_type=Path),
    envvar="YALLHAP_DATA",
    default=Path("data"),
    help="Directory to download into [env: YALLHAP_DATA; default: ./data]",
)
@click.option(
    "--t2t",
    is_flag=True,
    help="Also download the GRCh38/hg19 to T2T-CHM13v2 liftover chains (for -r t2t)",
)
@click.option(
    "--yfull-release",
    callback=_check_yfull_release,
    help="YFull tree release to fetch, e.g. 14.06.0 [default: the current release]",
)
@click.option(
    "--bundle",
    "bundle_source",
    metavar="BUNDLE",
    help="Fetch and verify a reference bundle instead of the current upstream files: a "
    "published name such as 2026.10, or a manifest file or https:// URL",
)
@click.option(
    "--force",
    "-f",
    is_flag=True,
    help="Force re-download even if files exist; discards partial downloads. "
    "Not used with --bundle",
)
def download(
    output_dir: Path,
    t2t: bool,
    yfull_release: str | None,
    bundle_source: str | None,
    force: bool,
) -> None:
    """
    Download YFull tree and SNP databases for all reference genomes.

    \b
    Writes:
      yfull_tree.json            YFull tree (a numbered release, recorded in
                                 yfull_tree.version)
      ybrowse_snps_grch38.csv    YBrowse SNP database, GRCh38 positions
      ybrowse_snps_grch37.csv    the same SNPs lifted to GRCh37 (YBrowse's own
                                 hg19 export stopped in 2017)
      liftover/hg38ToHg19.over.chain.gz
                                 UCSC chain used for that lift
      isogg_snps_grch37.txt      ISOGG SNP lists, for --isogg
      isogg_snps_grch38.txt
      MANIFEST.json              source, size and sha256 of each file
      ybrowse_snps_*.tree-<sha>.csv
                                 each SNP database cut to the tree's SNPs,
                                 which classify and batch read in its place
    With --t2t, also the T2T-CHM13v2 chains and ybrowse_snps_t2t.csv.

    \b
    Use the SNP database that matches your input's reference:
      GRCh37/hg19:  -s ybrowse_snps_grch37.csv -r grch37
      GRCh38/hg38:  -s ybrowse_snps_grch38.csv -r grch38
      T2T-CHM13v2:  -s ybrowse_snps_t2t.csv -r t2t

    For ISOGG names, add --isogg; the list is found in the data directory.

    Skips files that already exist unless --force is specified.

    With --bundle, fetches the tree, ISOGG lists and chains a reference bundle
    pins and checks each one's sha256. The bundle lists YBrowse's SNP files by
    checksum only, so they are whatever YBrowse serves that day; when they no
    longer match, results name no bundle.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    if bundle_source is not None:
        _download_bundle(bundle_source, output_dir)
        return

    # A lifted file built from a chain that isn't the published one (yallHap
    # 2.1.0 lifted T2T with whatever chain was on disk) is removed and rebuilt
    for target, (_, _, name) in TARGETS.items():
        chain = unpublished_chain(output_dir / name)
        if chain is not None and (output_dir / name).exists():
            click.echo(
                f"Removing {name}: it was lifted with a {chain} that is not the published one. "
                "Rebuilding it.",
                err=True,
            )
            (output_dir / name).unlink()
            t2t = t2t or target == "t2t"

    # Define files to download
    tree_path = output_dir / "yfull_tree.json"
    tree_pending = (
        force
        or not is_present(tree_path)
        or (yfull_release is not None and read_release(tree_path) != yfull_release)
    )
    files_to_download: list[_DownloadFile] = [
        {
            "url": YBROWSE_GRCH38_URL,
            "path": output_dir / "ybrowse_snps_grch38.csv",
            "label": "YBrowse SNPs (GRCh38)",
        },
        {
            "url": HG38_TO_HG19_CHAIN[0],
            "path": output_dir / "liftover" / HG38_TO_HG19_CHAIN[1],
            "label": "GRCh38 to GRCh37 liftover chain",
        },
        # ISOGG SNP databases from pathPhynder (for --isogg mode)
        {
            "url": "https://raw.githubusercontent.com/ruidlpm/pathPhynder/master/data/211108.snps_isogg_curated.txt",
            "path": output_dir / "isogg_snps_grch37.txt",
            "label": "ISOGG SNPs (GRCh37)",
        },
        {
            "url": "https://raw.githubusercontent.com/ruidlpm/pathPhynder/master/data/211108.snps_isogg_curated.b38.txt",
            "path": output_dir / "isogg_snps_grch38.txt",
            "label": "ISOGG SNPs (GRCh38)",
        },
    ]

    (output_dir / "liftover").mkdir(exist_ok=True)
    if t2t:
        for build, (url, filename) in T2T_CHAINS.items():
            files_to_download.append(
                {
                    "url": url,
                    "path": output_dir / "liftover" / filename,
                    "label": f"T2T liftover chain ({build})",
                }
            )

    if force:
        # --force starts every file over, so no stale .part may be resumed
        for f in files_to_download:
            discard_partial(f["path"])
        for pattern in ("tree_*.zip.part", "tree_*.zip.part.meta"):
            for stale in output_dir.glob(pattern):
                stale.unlink()
        discard_partial(tree_path)

    # An empty leftover from an older interrupted download doesn't count
    pending = [f for f in files_to_download if force or _needs_fetch(f["path"])]
    # Lifted files are rebuilt when an input changed; a GRCh37 file that
    # YBrowse exported (frozen in 2017) is replaced too
    lift_targets = ["grch37", "t2t"] if t2t else ["grch37"]
    lift_pending = [
        target
        for target in lift_targets
        if force or pending or not is_lifted_file(output_dir / TARGETS[target][2])
    ]
    if not pending and not tree_pending and not lift_pending:
        click.echo(f"All files already exist in {output_dir}/", err=True)
        release = read_release(tree_path) or "unknown"
        click.echo(f"  - {tree_path.name} (YFull release {release})", err=True)
        for f in files_to_download:
            click.echo(f"  - {f['path'].relative_to(output_dir)}", err=True)
        for target in lift_targets:
            click.echo(f"  - {TARGETS[target][2]} (lifted from GRCh38)", err=True)
        click.echo("Use --force to re-download.", err=True)
        _build_snp_tables(output_dir)
        sys.exit(0)

    for f in files_to_download:
        if f not in pending:
            click.echo(f"Skipping {f['path'].name} (exists)", err=True)

    completed: list[FetchResult] = []
    failed: list[str] = []
    if tree_pending:
        try:
            release = yfull_release or latest_yfull_release()
            completed.append(fetch_yfull_tree(release, tree_path))
            click.echo(f"  Saved YFull tree release {release} to {tree_path}", err=True)
        except (OSError, requests.RequestException) as e:
            click.echo(f"  Failed: {e}", err=True)
            failed.append("YFull tree")
    else:
        click.echo(
            f"Skipping {tree_path.name} (exists; release {read_release(tree_path) or 'unknown'})",
            err=True,
        )

    for f in pending:
        try:
            result = fetch(f["url"], f["path"], f["label"])
            _check_pin(result)
            completed.append(result)
            click.echo(f"  Saved to {f['path']}", err=True)
        except OSError as e:
            click.echo(f"  Failed: {e}", err=True)
            failed.append(f["label"])

    for target in lift_pending:
        try:
            completed.append(_build_lifted(output_dir, target))
        except (OSError, ValueError) as e:
            click.echo(f"  Failed to build {TARGETS[target][2]}: {e}", err=True)
            failed.append(f"{target} SNPs (liftover)")

    if completed:
        click.echo(f"Recorded checksums in {record(output_dir, completed)}", err=True)
        _retire_bundle(output_dir, completed)
    if failed:
        click.echo(
            f"\n{len(failed)} download(s) failed: {', '.join(failed)}. Re-run "
            "'yallhap download' to fetch just those; partial files resume.",
            err=True,
        )
        sys.exit(1)

    _build_snp_tables(output_dir)
    click.echo("\nDownload complete!", err=True)
    click.echo("\nUsage:", err=True)
    click.echo("  GRCh37/hg19 VCFs: -s ybrowse_snps_grch37.csv -r grch37", err=True)
    click.echo("  GRCh38/hg38 VCFs: -s ybrowse_snps_grch38.csv -r grch38", err=True)
    if t2t:
        click.echo("  T2T VCFs:         -s ybrowse_snps_t2t.csv -r t2t", err=True)
    click.echo("\nISOGG mode (for standardized haplogroup nomenclature):", err=True)
    click.echo("  Add --isogg to classification commands", err=True)
    click.echo("  ISOGG databases: isogg_snps_grch37.txt, isogg_snps_grch38.txt", err=True)


@main.group(name="bundle")
def bundle_group() -> None:
    """Make versioned, checksummed reference bundles."""


@bundle_group.command(name="create")
@data_dir_option
@click.option("--name", required=True, help="Bundle name, e.g. 2026.10")
@click.option(
    "--base-url",
    "base_urls",
    multiple=True,
    required=True,
    help="https:// URL of a mirror that will serve the files (repeatable), e.g. a Zenodo record",
)
def bundle_create(data_dir: Path, name: str, base_urls: tuple[str, ...]) -> None:
    """
    Write a manifest for the reference files in the data directory.

    The manifest lists each file with its sha256, size and source. Upload the
    mirrored files and the manifest to each mirror; 'yallhap download --bundle
    <manifest>' then fetches and verifies the tree, ISOGG lists and chains
    anywhere. YBrowse's SNP files are listed by checksum only and fetched from
    YBrowse, which serves only its current file.
    """
    if not all(url.startswith("https://") for url in base_urls):
        raise click.BadParameter("mirrors must be https:// URLs", param_hint="--base-url")
    try:
        path = create_bundle(data_dir, name, base_urls)
    except ValueError as e:
        raise click.ClickException(str(e)) from e
    click.echo(f"Wrote {path}", err=True)
    click.echo(
        "Upload the files it lists, under their base names, and the manifest itself to: "
        + ", ".join(base_urls),
        err=True,
    )


@main.command(name="snp-table", epilog=EXIT_CODES_HELP)
@click.option(
    "--tree",
    "-t",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to YFull tree JSON file",
)
@click.option(
    "--snp-db",
    "-s",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Path to the YBrowse SNP database CSV",
)
@click.option(
    "--output",
    "-o",
    type=click.Path(dir_okay=False, path_type=Path),
    required=True,
    help="Where to write the table",
)
def snp_table_command(tree: Path, snp_db: Path, output: Path) -> None:
    """
    Write the table of the tree's SNPs from a SNP database.

    classify and batch read only the rows of --snp-db for the SNPs the tree names,
    from this table. They keep one beside --snp-db by themselves; this writes one
    where a pipeline wants it, to pass with --snp-table (and the same -t and -s).
    A table is used only with the tree, SNP database and yallHap version that made it.
    """
    try:
        meta = snp_table.build_table(snp_db, _load_tree(tree), output)
    except (Exception, KeyboardInterrupt) as e:
        _exit_on_error(e)
    click.echo(f"Wrote {output}")
    click.echo(f"  rows:          {meta['rows']:,}")
    click.echo(f"  rows sha256:   {meta['body_sha256']}")
    click.echo(f"  SNP database:  {meta['source']} (sha256 {meta['source_sha256']})")
    click.echo(f"  tree sha256:   {meta['tree_sha256']}")
    click.echo(f"  yallhap:       {meta['yallhap']}")


main.add_command(install_skill)


if __name__ == "__main__":
    main()
