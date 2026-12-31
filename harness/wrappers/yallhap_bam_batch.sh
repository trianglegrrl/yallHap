#!/bin/bash
# Run `yallhap batch` on every BAM of a directory with one minimum read depth, for the
# yallhap-bam tool's `run` in harness/bench.toml.
#
#   yallhap_bam_batch.sh <yallhap> <default|1|2|3> <tree> <snp db> <input> <folder> <output> <threads>
#
# `default` gives no --min-depth, which is yallhap's rule as released: 10 reads for a
# BAM. A number is passed as --min-depth. Every other setting is yallhap's default. The
# reference is GRCh38, the build of the 1000 Genomes 30x and HGDP alignments. The files
# are given in the order the shell sorts their names, and yallhap writes one row a file.
# The files are those of <input>/<folder>; <folder> is `.` when they are in <input> itself.
set -euo pipefail

usage() {
    echo "usage: yallhap_bam_batch.sh <yallhap> <default|1|2|3> <tree> <snp db> <input> <folder> <output> <threads>" >&2
    exit 2
}

[ $# -eq 8 ] || usage
yallhap=$1
depth=$2
tree=$3
snp_db=$4
directory=$5/$6
output=$7
threads=$8

set -- batch -t "$tree" -s "$snp_db" -r grch38 -o "$output" --threads "$threads"
case $depth in
    default) ;;
    1 | 2 | 3) set -- "$@" --min-depth "$depth" ;;
    *) usage ;;
esac

shopt -s nullglob
bams=("$directory"/*.bam)
if [ ${#bams[@]} -eq 0 ]; then
    echo "yallhap_bam_batch.sh: no .bam file in $directory" >&2
    exit 2
fi

exec "$yallhap" "$@" "${bams[@]}"
