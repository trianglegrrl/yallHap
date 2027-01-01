#!/bin/bash
# Run yhaplo on one VCF and place its calls on the YFull tree, for the yhaplo-pairs tool's
# `run` in harness/bench.toml.
#
#   yhaplo_placed.sh <yhaplo> <vcf> <output directory> <place_calls.py> <YFull tree> \
#       <GRCh37 SNP table> <sample list> <sha256 of yhaplo's SNP list>
#
# yhaplo is run as the preprint ran it, `yhaplo -i <vcf> -o <directory>`, at every
# default. harness/place_calls.py then writes <output directory>/placed.tsv from
# yhaplo's haplogroups file, with the marker positions of the isogg.snps.unique file
# yhaplo writes beside it. That file must have the checksum given: it is the one the
# placement was checked with against the preprint's calls.
#
# The placement is part of this command, so the time and memory `hk` measures are those
# of yhaplo and the placement together, not yhaplo's. The placement prints its own
# seconds. It is run by the `python3` on PATH, whose version is printed, and uses the
# standard library only.
set -euo pipefail

if [ $# -ne 8 ]; then
    echo "usage: yhaplo_placed.sh <yhaplo> <vcf> <output directory> <place_calls.py> <YFull tree> <GRCh37 SNP table> <sample list> <sha256 of yhaplo's SNP list>" >&2
    exit 2
fi
yhaplo=$1
vcf=$2
out=$3
place=$4
tree=$5
snps=$6
samples=$7
snp_list_sha256=$8

"$yhaplo" -i "$vcf" -o "$out"

python3 --version >&2
python3 -I "$place" yhaplo --tree "$tree" --snps-grch37 "$snps" --samples "$samples" \
    --out "$out/placed.tsv" --yhaplo-out "$out" --yhaplo-snps-sha256 "$snp_list_sha256"
