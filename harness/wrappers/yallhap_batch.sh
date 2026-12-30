#!/bin/bash
# Run `yallhap batch --all-samples` on one VCF with one of the two engines, for the
# yallhap tool's `run` in harness/bench.toml. The engine is a value of the config; the
# heuristic engine is yallhap's default and takes no option.
#
#   yallhap_batch.sh <yallhap> <heuristic|bayesian> <tree> <snp db> <vcf> <output> <threads>
#
# Every other setting is yallhap's default. The reference is GRCh37, the build of the
# 1000 Genomes Phase 3 calls.
set -euo pipefail

usage() {
    echo "usage: yallhap_batch.sh <yallhap> <heuristic|bayesian> <tree> <snp db> <vcf> <output> <threads>" >&2
    exit 2
}

[ $# -eq 7 ] || usage
yallhap=$1
engine=$2
tree=$3
snp_db=$4
vcf=$5
output=$6
threads=$7

set -- batch --all-samples -t "$tree" -s "$snp_db" -r grch37 -o "$output" --threads "$threads"
case $engine in
    heuristic) ;;
    bayesian) set -- "$@" --bayesian ;;
    *) usage ;;
esac

exec "$yallhap" "$@" "$vcf"
