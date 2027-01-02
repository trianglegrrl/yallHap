#!/bin/bash
# Run Yleaf on one VCF of either build, with or without its inference of reference calls,
# and place its calls on the YFull tree, for the yleaf-modern tool's `run` in
# harness/bench.toml.
#
#   yleaf_placed_build.sh <micromamba> <install directory> <vcf> <output directory> \
#       <threads> <hg19|hg38> <inferred|not-inferred> <place_calls.py> <YFull tree> \
#       <sample list>
#
# Yleaf is run as the preprint ran it, in the environment
# harness/wrappers/install_yleaf_builds.sh made:
# `Yleaf -vcf <vcf> -o <directory> -rg <build> -t <threads> -force --no-update-check`,
# and with `--no-ref-inference` after it for `not-inferred`. By default Yleaf reads a
# marker position that is absent from the VCF as the reference allele; the option turns
# that off. For hg38 and `inferred` this is the command of
# harness/wrappers/yleaf_placed.sh, which is held by the lock of `pairs` and is not
# changed.
#
# Yleaf is given a link to the file in a new directory, and that link is indexed there
# (`bcftools index -t`, from Yleaf's own environment): the input is pinned by a manifest
# and nothing may be written beside it. Yleaf's working files (one folder a man) stay in
# that directory, which `hk` discards with the rest of the run's working directory. Only
# hg_prediction.hg is kept, in <output directory>, and harness/place_calls.py writes
# placed.tsv beside it.
#
# Yleaf opens one file a man. Where the limit on open files is too low it stops, calls
# nobody and still exits 0 (the preprint's DEVIATIONS.md, entry 10); the 1,233 men of the
# Phase 3 file and the 1,199 of the gnomAD file are both more than a limit of 1,024
# allows. The limit is raised where the machine allows and printed. Whatever the cause, a
# table that is missing, or that lacks a man of the sample list, is an error: the
# placement refuses it.
#
# The placement is part of this command, so the time and memory `hk` measures are those
# of Yleaf, the index and the placement together. The placement prints its own seconds.
set -euo pipefail

usage() {
    echo "usage: yleaf_placed_build.sh <micromamba> <install directory> <vcf> <output directory> <threads> <hg19|hg38> <inferred|not-inferred> <place_calls.py> <YFull tree> <sample list>" >&2
    exit 2
}

[ $# -eq 10 ] || usage
micromamba=$1
install=$2
vcf=$3
out=$4
threads=$5
build=$6
inference=$7
place=$8
tree=$9
samples=${10}
[[ $threads =~ ^[1-9][0-9]*$ ]] || usage
case $build in
    hg19 | hg38) ;;
    *) usage ;;
esac

export MAMBA_ROOT_PREFIX=$install/mm

run=$PWD/yleaf-run
copy=$run/$(basename "$vcf")
set -- run -n yleaf Yleaf -vcf "$copy" -o "$run/out" -rg "$build" -t "$threads" -force --no-update-check
case $inference in
    inferred) ;;
    not-inferred) set -- "$@" --no-ref-inference ;;
    *) usage ;;
esac

# as many as the machine allows, up to 65536: Yleaf opens a file for each man
ulimit -n 65536 2>/dev/null || ulimit -n "$(ulimit -Hn)" 2>/dev/null || true
echo "yleaf_placed_build.sh: limit on open files: $(ulimit -n)" >&2

mkdir "$run"
ln -s "$vcf" "$copy"
"$micromamba" run -n yleaf bcftools index -t "$copy"

"$micromamba" "$@"

if [ ! -s "$run/out/hg_prediction.hg" ]; then
    echo "yleaf_placed_build.sh: Yleaf exited 0 and wrote no hg_prediction.hg" >&2
    exit 1
fi
cp "$run/out/hg_prediction.hg" "$out/hg_prediction.hg"

python3 --version >&2
if ! python3 -I "$place" yleaf --tree "$tree" --samples "$samples" \
    --out "$out/placed.tsv" --yleaf-table "$out/hg_prediction.hg"; then
    echo "yleaf_placed_build.sh: hg_prediction.hg is not a whole table of the sample list" >&2
    exit 1
fi
