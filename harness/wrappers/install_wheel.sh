#!/bin/bash
# Install one release file of a Python tool (a wheel or a source archive) into a new
# virtual environment, for a tool's `prepare` in harness/bench.toml.
#
#   install_wheel.sh <release file> <directory> [<extra>]
#
# <extra> names an optional dependency group of the package, such as yhaplo's `vcf`.
# pip fetches the tool's dependencies from PyPI, so the tool declares
# `prepare_network = true`. The dependencies are not pinned: `hk` hashes the directory
# after it is made, and the Python version and `pip freeze` printed here go to the log.
set -euo pipefail

if [ $# -lt 2 ] || [ $# -gt 3 ]; then
    echo "usage: install_wheel.sh <release file> <directory> [<extra>]" >&2
    exit 2
fi
release=$1
directory=$2
extra=${3:-}

if [ ! -f "$release" ]; then
    echo "install_wheel.sh: no such file: $release" >&2
    exit 2
fi

target=$release
if [ -n "$extra" ]; then
    target="${release}[${extra}]"
fi

python3 -m venv "$directory"
"$directory/bin/python" -m pip install --no-input --disable-pip-version-check "$target"
"$directory/bin/python" --version
"$directory/bin/python" -m pip freeze --disable-pip-version-check
