#!/bin/bash
# Make a virtual environment that holds pinned packages from PyPI, for the `prepare` of
# a tool in harness/bench.toml that is a script and not a package, such as HaploGrouper.
#
#   install_packages.sh <directory> <name>==<version> [<name>==<version> ...]
#
# Every package must be pinned with `==`; anything else is refused before a file is
# made. pip fetches from PyPI, so the tool declares `prepare_network = true`. What a
# pinned package itself depends on is not pinned: `hk` hashes the directory after it is
# made, and the Python version and `pip freeze` printed here go to the log.
set -euo pipefail

usage() {
    echo "usage: install_packages.sh <directory> <name>==<version> [<name>==<version> ...]" >&2
    exit 2
}

[ $# -ge 2 ] || usage
directory=$1
shift

pinned='^[A-Za-z0-9][A-Za-z0-9._-]*==[A-Za-z0-9][A-Za-z0-9.!+_-]*$'
for package in "$@"; do
    if [[ ! $package =~ $pinned ]]; then
        echo "install_packages.sh: not a pinned package (<name>==<version>): $package" >&2
        exit 2
    fi
done

python3 -m venv "$directory"
"$directory/bin/python" -m pip install --no-input --disable-pip-version-check "$@"
"$directory/bin/python" --version
"$directory/bin/python" -m pip freeze --disable-pip-version-check
