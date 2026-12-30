#!/bin/bash
# Make one of the pilot's input files from the published 1000 Genomes Phase 3 chrY VCF,
# for the converters in harness/bench.toml.
#
#   make_vcf.sh <thin.py> <out.vcf.gz> <published.vcf.gz> <sample list> [--sites N --seed S]
#
# harness/thin.py chooses the samples and, with --sites, the records, and writes plain
# text. bgzip and tabix (htslib) then compress and index it, because yallhap reads only
# an indexed VCF. The compressed bytes depend on the htslib build, so the checksums in
# the input's manifest hold for the htslib whose version is printed here.
set -euo pipefail

if [ $# -ne 4 ] && [ $# -ne 8 ]; then
    echo "usage: make_vcf.sh <thin.py> <out.vcf.gz> <published.vcf.gz> <sample list> [--sites N --seed S]" >&2
    exit 2
fi
thin=$1
out=$2
published=$3
samples=$4
shift 4

case $out in
    *.vcf.gz) ;;
    *)
        echo "make_vcf.sh: the output must be named *.vcf.gz: $out" >&2
        exit 2
        ;;
esac
plain=${out%.gz}

python3 -I "$thin" "$published" "$plain" --samples "$samples" "$@"
bgzip --version | head -n 1
bgzip "$plain"
tabix -p vcf "$out"
