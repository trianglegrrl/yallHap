#!/bin/bash
# Run `yallhap batch --all-samples` on one GRCh38 VCF with one of the two engines, for the
# yallhap-pairs tool's `run` in harness/bench.toml. The engine is a value of the config;
# the heuristic engine is yallhap's default and takes no option.
#
#   yallhap_vcf38_batch.sh <yallhap> <heuristic|bayesian> <tree> <snp db> <vcf> <output> <threads>
#
# Every other setting is yallhap's default. The reference is GRCh38, the build of gnomAD
# v3.1.2. harness/wrappers/yallhap_batch.sh is the same for a GRCh37 file; it is held by
# the locks of other analyses and is not changed.
set -euo pipefail

usage() {
    echo "usage: yallhap_vcf38_batch.sh <yallhap> <heuristic|bayesian> <tree> <snp db> <vcf> <output> <threads>" >&2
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

set -- batch --all-samples -t "$tree" -s "$snp_db" -r grch38 -o "$output" --threads "$threads"
case $engine in
    heuristic) ;;
    bayesian) set -- "$@" --bayesian ;;
    *) usage ;;
esac

exec "$yallhap" "$@" "$vcf"
