#!/usr/bin/env python3
"""
Download the current YFull tree from GitHub.

Fetches the current numbered release from the official YFullTeam YTree
repository the way 'yallhap download' does, and records the release number
beside the tree (<output>.version).
"""

import argparse
import sys
from pathlib import Path

import requests

from yallhap.download import fetch_yfull_tree, latest_yfull_release


def main() -> int:
    parser = argparse.ArgumentParser(description="Download the current YFull tree from GitHub")
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("data/yfull_tree.json"),
        help="Output file path [default: data/yfull_tree.json]",
    )
    parser.add_argument(
        "--timeout", type=int, default=60, help="Request timeout in seconds [default: 60]"
    )

    args = parser.parse_args()

    args.output.parent.mkdir(parents=True, exist_ok=True)

    try:
        release = latest_yfull_release(timeout=args.timeout)
        print(f"Downloading YFull tree release {release}...")
        result = fetch_yfull_tree(release, args.output)
    except (OSError, requests.RequestException) as e:
        print(f"Error downloading tree: {e}", file=sys.stderr)
        return 1

    print(f"Saved to {result.path} (sha256 {result.sha256})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
