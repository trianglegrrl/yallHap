#!/bin/bash
# Install Yleaf from bioconda into an environment of its own, with the reference sequences
# of both builds in place, for the yleaf-modern tool's `prepare` in harness/bench.toml.
#
#   install_yleaf_builds.sh <micromamba> <Yleaf package file> <GRCh37 chrY FASTA> \
#       <hg19 FASTA> <GRCh38 chrY FASTA> <hg38 FASTA> <directory> <version>
#
# This is harness/wrappers/install_yleaf.sh with the files of hg19 beside those of hg38;
# that script is held by the lock of `pairs` and is not changed. `modern` runs Yleaf on a
# GRCh37 file and on GRCh38 files, and a tool has one install.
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
# it, which a run has no network for. For each build the chrY sequence is copied there as
# <build>/chrY.fa, as the preprint's runs had it, and the whole reference as
# <build>/full_reference.fa: Yleaf wants that file for VCF input too, unless it is run
# with --no-ref-inference, and on its first run fetches <build>.fa.gz from UCSC and
# unpacks it. The two whole references are those unpacked files, named in
# harness/bench.toml by their sha256, so a run finds what the preprint's runs fetched.
set -euo pipefail

usage() {
    echo "usage: install_yleaf_builds.sh <micromamba> <Yleaf package file> <GRCh37 chrY FASTA> <hg19 FASTA> <GRCh38 chrY FASTA> <hg38 FASTA> <directory> <version>" >&2
    exit 2
}

[ $# -eq 8 ] || usage
micromamba=$1
package=$2
hg19_chry=$3
hg19_whole=$4
hg38_chry=$5
hg38_whole=$6
directory=$7
version=$8
[[ $version =~ ^[0-9]+(\.[0-9]+)+$ ]] || usage

for file in "$micromamba" "$package" "$hg19_chry" "$hg19_whole" "$hg38_chry" "$hg38_whole"; do
    if [ ! -f "$file" ]; then
        echo "install_yleaf_builds.sh: no such file: $file" >&2
        exit 2
    fi
done

export MAMBA_ROOT_PREFIX=$directory/mm
if [ -e "$MAMBA_ROOT_PREFIX" ]; then
    echo "install_yleaf_builds.sh: $MAMBA_ROOT_PREFIX exists" >&2
    exit 1
fi
mkdir -p "$MAMBA_ROOT_PREFIX"

"$micromamba" create -c conda-forge -c bioconda --strict-channel-priority -y -q -n yleaf "yleaf=$version"

# micromamba 2 keeps a fetched package under pkgs/<channel address>/, not in pkgs/ itself.
kept=$(find "$MAMBA_ROOT_PREFIX/pkgs" -type f -name "$(basename "$package")")
if [ "$(printf '%s\n' "$kept" | grep -c .)" -ne 1 ] || ! cmp -s "$kept" "$package"; then
    echo "install_yleaf_builds.sh: the Yleaf package micromamba fetched is not the declared file $(basename "$package")" >&2
    exit 1
fi

# place <build> <chrY FASTA> <whole FASTA>: into the one data folder Yleaf has for the build
place() {
    local found
    shopt -s nullglob
    found=("$MAMBA_ROOT_PREFIX"/envs/yleaf/lib/python*/site-packages/yleaf/data/"$1"/new_positions.bed)
    shopt -u nullglob
    if [ ${#found[@]} -ne 1 ]; then
        echo "install_yleaf_builds.sh: ${#found[@]} Yleaf data folders for $1 in the environment, not 1" >&2
        exit 1
    fi
    cp "$2" "$(dirname "${found[0]}")/chrY.fa"
    cp "$3" "$(dirname "${found[0]}")/full_reference.fa"
}
place hg19 "$hg19_chry" "$hg19_whole"
place hg38 "$hg38_chry" "$hg38_whole"

"$micromamba" --version
"$micromamba" list -n yleaf
"$micromamba" run -n yleaf Yleaf --version || true
