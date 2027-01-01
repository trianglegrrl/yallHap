#!/bin/bash
# Run HaploGrouper on one GRCh38 VCF and place its calls on the YFull tree, for the
# haplogrouper-pairs tool's `run` in harness/bench.toml.
#
#   haplogrouper_placed.sh <python> <haploGrouper.py> <vcf> <HaploGrouper tree> \
#       <loci b38> <loci b37> <output directory> <place_calls.py> <YFull tree> \
#       <GRCh37 SNP table> <sample list>
#
# HaploGrouper is run as the preprint ran it: its tree, the locus file of the input's
# build (b38), and -m, which adds the columns that list the markers a man does not carry
# as derived. Its table is <output directory>/out.txt. harness/place_calls.py then writes
# <output directory>/placed.tsv: a call is placed by the markers of the called haplogroup
# that are in the input file and that HaploGrouper does not list as a mismatch, a back
# mutation or a third allele. The b37 locus file gives those markers' GRCh37 positions.
#
# The placement is part of this command, so the time and memory `hk` measures are those
# of HaploGrouper and the placement together. The placement prints its own seconds. It
# is run by the `python3` on PATH, whose version is printed, and uses the standard
# library only; <python> is the environment HaploGrouper itself runs in.
set -euo pipefail

if [ $# -ne 11 ]; then
    echo "usage: haplogrouper_placed.sh <python> <haploGrouper.py> <vcf> <HaploGrouper tree> <loci b38> <loci b37> <output directory> <place_calls.py> <YFull tree> <GRCh37 SNP table> <sample list>" >&2
    exit 2
fi
python=$1
script=$2
vcf=$3
hg_tree=$4
loci_b38=$5
loci_b37=$6
out=$7
place=$8
tree=$9
snps=${10}
samples=${11}

"$python" "$script" -v "$vcf" -t "$hg_tree" -l "$loci_b38" -m -o "$out/out.txt"

python3 --version >&2
python3 -I "$place" haplogrouper --tree "$tree" --snps-grch37 "$snps" --samples "$samples" \
    --out "$out/placed.tsv" --haplogrouper-table "$out/out.txt" --vcf "$vcf" --build b38 \
    --haplogrouper-tree "$hg_tree" --loci-b37 "$loci_b37" --loci-b38 "$loci_b38"
