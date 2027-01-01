#!/bin/bash
# Install Yleaf from bioconda into an environment of its own, for the yleaf tool's
# `prepare` in harness/bench.toml, as the preprint's comparison installed it.
#
#   install_yleaf.sh <micromamba> <Yleaf package file> <GRCh38 chrY FASTA> <GRCh38 FASTA> <directory> <version>
#
# `micromamba create -c conda-forge -c bioconda --strict-channel-priority -n yleaf
# yleaf=<version>` fetches Yleaf and what it depends on, so the tool declares
# `prepare_network = true`. Only Yleaf's version is pinned: `hk` hashes the directory
# after it is made, and the list of packages printed here goes to the log.
#
# <Yleaf package file> is the file bioconda serves for that version, named in
# harness/bench.toml by its sha256. The copy micromamba fetched is compared with it byte
# for byte, so the environment holds the declared Yleaf or the install fails.
#
# Yleaf looks for the reference of a build in its own data folder and otherwise fetches
# it, which a run has no network for. <GRCh38 chrY FASTA> is copied there as
# hg38/chrY.fa, as the preprint's runs had it. Yleaf also wants the whole reference
# there as hg38/full_reference.fa, for VCF input too, and on its first run fetches
# hg38.fa.gz from UCSC and unpacks it. <GRCh38 FASTA> is that unpacked file, named in
# harness/bench.toml by its sha256, so a run finds what the preprint's runs fetched.
set -euo pipefail

usage() {
    echo "usage: install_yleaf.sh <micromamba> <Yleaf package file> <GRCh38 chrY FASTA> <GRCh38 FASTA> <directory> <version>" >&2
    exit 2
}

[ $# -eq 6 ] || usage
micromamba=$1
package=$2
fasta=$3
whole=$4
directory=$5
version=$6
[[ $version =~ ^[0-9]+(\.[0-9]+)+$ ]] || usage

for file in "$micromamba" "$package" "$fasta" "$whole"; do
    if [ ! -f "$file" ]; then
        echo "install_yleaf.sh: no such file: $file" >&2
        exit 2
    fi
done

export MAMBA_ROOT_PREFIX=$directory/mm
if [ -e "$MAMBA_ROOT_PREFIX" ]; then
    echo "install_yleaf.sh: $MAMBA_ROOT_PREFIX exists" >&2
    exit 1
fi
mkdir -p "$MAMBA_ROOT_PREFIX"

"$micromamba" create -c conda-forge -c bioconda --strict-channel-priority -y -q -n yleaf "yleaf=$version"

# micromamba 2 keeps a fetched package under pkgs/<channel address>/, not in pkgs/ itself.
kept=$(find "$MAMBA_ROOT_PREFIX/pkgs" -type f -name "$(basename "$package")")
if [ "$(printf '%s\n' "$kept" | grep -c .)" -ne 1 ] || ! cmp -s "$kept" "$package"; then
    echo "install_yleaf.sh: the Yleaf package micromamba fetched is not the declared file $(basename "$package")" >&2
    exit 1
fi

shopt -s nullglob
found=("$MAMBA_ROOT_PREFIX"/envs/yleaf/lib/python*/site-packages/yleaf/data/hg38/new_positions.bed)
if [ ${#found[@]} -ne 1 ]; then
    echo "install_yleaf.sh: ${#found[@]} Yleaf data folders for hg38 in the environment, not 1" >&2
    exit 1
fi
cp "$fasta" "$(dirname "${found[0]}")/chrY.fa"
cp "$whole" "$(dirname "${found[0]}")/full_reference.fa"

"$micromamba" --version
"$micromamba" list -n yleaf
"$micromamba" run -n yleaf Yleaf --version || true
