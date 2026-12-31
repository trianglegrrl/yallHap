#!/bin/bash
# Make thinned copies of BAM files, for the `thin-bams` converters in harness/bench.toml
# and for counting coverage before a lock.
#
#   thin_bams.sh <table> <directory of the full files> <output directory> [<jobs>]
#
# <table> has four tab-separated columns and no header: the copy's name, the full
# file's name, the share of reads to keep, and the seed. A line makes
# <output directory>/<name>.chrY.bam and its index from <directory>/<full>.chrY.bam.
#
# `samtools view --subsample` keeps or drops a read by a hash of its name and the seed,
# so both mates of a pair go together and the same line gives the same reads. The header
# is copied, so a copy keeps its man's sample name; harness/parsers.py names a row by its
# file. The compressed bytes depend on the htslib build, so the manifests are written on
# the machine that runs the analysis.
set -euo pipefail

if [ $# -lt 3 ] || [ $# -gt 4 ]; then
    echo "usage: thin_bams.sh <table> <directory of the full files> <output directory> [<jobs>]" >&2
    exit 2
fi
table=$1
full=$2
out=$3
jobs=${4:-1}

mkdir -p "$out"
thin_one() {
    name=$1; source=$2; share=$3; seed=$4
    case $name$source in *[!A-Za-z0-9_-]*) echo "thin_bams.sh: a name may hold letters, digits, underscore and hyphen" >&2; return 2 ;; esac
    samtools view -b --no-PG --subsample "$share" --subsample-seed "$seed" \
        -o "$out/$name.chrY.bam" "$full/$source.chrY.bam"
    samtools quickcheck "$out/$name.chrY.bam"
    samtools index "$out/$name.chrY.bam"
}
export -f thin_one
export full out

awk -F'\t' 'NF != 4 { print "thin_bams.sh: line " NR " does not have four columns" > "/dev/stderr"; exit 2 }' "$table"
tr '\t' ' ' < "$table" | xargs -P "$jobs" -L 1 bash -c 'set -euo pipefail; thin_one "$0" "$1" "$2" "$3"'
