#!/bin/bash
# Run HaploGrouper on one VCF of either build and place its calls on the YFull tree, for the
# haplogrouper-modern tool's `run` in harness/bench.toml.
#
#   haplogrouper_placed_build.sh <python> <haploGrouper.py> <vcf> <HaploGrouper tree> \
#       <b37|b38> <loci b37> <loci b38> <output directory> <place_calls.py> <YFull tree> \
#       <GRCh37 SNP table> <sample list>
#
# HaploGrouper is run as the preprint ran it: its tree, the locus file of the input's
# build, and -m, which adds the columns that list the markers a man does not carry as
# derived. Its table is <output directory>/out.txt. harness/place_calls.py then writes
# <output directory>/placed.tsv: a call is placed by the markers of the called haplogroup
# that are in the input file, at their positions on the input's build, and that
# HaploGrouper does not list as a mismatch, a back mutation or a third allele. The b37
# locus file gives those markers' GRCh37 positions whatever the build.
#
# For b38 this is the command of harness/wrappers/haplogrouper_placed.sh, which is held by
# the lock of `pairs` and is not changed; here the build is an argument, because `modern`
# also runs HaploGrouper on the GRCh37 file of 1000 Genomes Phase 3.
#
# The placement is part of this command, so the time and memory `hk` measures are those
# of HaploGrouper and the placement together. The placement prints its own seconds. It
# is run by the `python3` on PATH, whose version is printed, and uses the standard
# library only; <python> is the environment HaploGrouper itself runs in.
set -euo pipefail

usage() {
    echo "usage: haplogrouper_placed_build.sh <python> <haploGrouper.py> <vcf> <HaploGrouper tree> <b37|b38> <loci b37> <loci b38> <output directory> <place_calls.py> <YFull tree> <GRCh37 SNP table> <sample list>" >&2
    exit 2
}

[ $# -eq 12 ] || usage
python=$1
script=$2
vcf=$3
hg_tree=$4
build=$5
loci_b37=$6
loci_b38=$7
out=$8
place=$9
tree=${10}
snps=${11}
samples=${12}

case $build in
    b37) loci=$loci_b37 ;;
    b38) loci=$loci_b38 ;;
    *) usage ;;
esac

"$python" "$script" -v "$vcf" -t "$hg_tree" -l "$loci" -m -o "$out/out.txt"

python3 --version >&2
python3 -I "$place" haplogrouper --tree "$tree" --snps-grch37 "$snps" --samples "$samples" \
    --out "$out/placed.tsv" --haplogrouper-table "$out/out.txt" --vcf "$vcf" --build "$build" \
    --haplogrouper-tree "$hg_tree" --loci-b37 "$loci_b37" --loci-b38 "$loci_b38"
