#!/usr/bin/env python3
"""
Download liftover chain files for T2T coordinate conversion.

Downloads official T2T consortium chain files from their public S3 bucket, with
the same resumable, checksummed fetch as 'yallhap download --t2t'. These are used
to convert GRCh37/GRCh38 coordinates to T2T-CHM13v2.0.
"""

from __future__ import annotations

import sys
from pathlib import Path

import click

from yallhap.cli import T2T_CHAINS
from yallhap.download import discard_partial, fetch, is_present
from yallhap.liftover import CHAIN_SHA256


def download_chain(url: str, output_path: Path, force: bool) -> None:
    """
    Fetch one chain the way 'yallhap download --t2t' does, and keep it only if it is the published one.

    Raises:
        OSError: If the download failed or the chain is not the one yallhap pins
    """
    if force:
        discard_partial(output_path)
    result = fetch(url, output_path, output_path.name)
    pin = CHAIN_SHA256.get(output_path.name)
    if pin is not None and result.sha256 != pin:
        output_path.unlink()
        raise OSError(
            f"{output_path.name} from {url} has sha256 {result.sha256[:12]}..., but the "
            f"published chain has {pin[:12]}...; it was not kept"
        )
    click.echo(f"  Saved to {output_path}", err=True)


@click.command()
@click.option(
    "--output-dir",
    "-o",
    type=click.Path(path_type=Path),
    default=Path("data/liftover"),
    help="Output directory for chain files [default: ./data/liftover]",
)
@click.option(
    "--force",
    "-f",
    is_flag=True,
    help="Force re-download even if files exist",
)
def main(output_dir: Path, force: bool) -> None:
    """
    Download T2T liftover chain files.

    Downloads official T2T consortium chain files for coordinate conversion:
    - grch38-chm13v2.chain: GRCh38 to T2T-CHM13v2.0
    - hg19-chm13v2.chain: hg19/GRCh37 to T2T-CHM13v2.0
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    for chain_type, (url, filename) in T2T_CHAINS.items():
        output_path = output_dir / filename

        if is_present(output_path) and not force:
            click.echo(f"Skipping {filename} (exists)", err=True)
            continue

        try:
            download_chain(url, output_path, force)
        except OSError as e:
            click.echo(f"Error downloading {chain_type}: {e}", err=True)
            sys.exit(1)

    click.echo("Download complete!", err=True)


if __name__ == "__main__":
    main()
