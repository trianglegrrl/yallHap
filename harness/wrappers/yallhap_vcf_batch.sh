#!/bin/bash
# Run `yallhap batch --all-samples` on one VCF of either build with one of the two engines,
# for the yallhap-modern tool's `run` in harness/bench.toml. The engine and the build are
# values of the config; the heuristic engine is yallhap's default and takes no option.
#
#   yallhap_vcf_batch.sh <yallhap> <heuristic|bayesian> <grch37|grch38> <tree> \
#       <GRCh37 snp db> <GRCh38 snp db> <vcf> <output> <threads>
#
# A tool has one `run`, and `modern` runs yallHap on a GRCh37 file and on GRCh38 files, so
# both SNP tables are named and the one of the file's build is given to yallhap. Every
# other setting is yallhap's default. The command is the one
# harness/wrappers/yallhap_batch.sh gives for GRCh37 and yallhap_vcf38_batch.sh for
# GRCh38; those two are held by the locks of other analyses and are not changed.
set -euo pipefail

usage() {
    echo "usage: yallhap_vcf_batch.sh <yallhap> <heuristic|bayesian> <grch37|grch38> <tree> <GRCh37 snp db> <GRCh38 snp db> <vcf> <output> <threads>" >&2
    exit 2
}

[ $# -eq 9 ] || usage
yallhap=$1
engine=$2
build=$3
tree=$4
snp_db_grch37=$5
snp_db_grch38=$6
vcf=$7
output=$8
threads=$9

case $build in
    grch37) snp_db=$snp_db_grch37 ;;
    grch38) snp_db=$snp_db_grch38 ;;
    *) usage ;;
esac

set -- batch --all-samples -t "$tree" -s "$snp_db" -r "$build" -o "$output" --threads "$threads"
case $engine in
    heuristic) ;;
    bayesian) set -- "$@" --bayesian ;;
    *) usage ;;
esac

exec "$yallhap" "$@" "$vcf"
