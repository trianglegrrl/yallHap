#!/bin/bash
# Fetch chrY of ranked men from their public CRAM files, as indexed BAM (issue 12).
#
#   fetch_bam_men.sh <rank.tsv> <urls.tsv> <reference.fa> <out dir> <count> <jobs>
#
# <rank.tsv> is from scripts/draw_bam_men.py. <urls.tsv> has two columns, sample and the
# https URL of its CRAM. The men are taken in rank order until <count> of them have a BAM
# that passes `samtools quickcheck`. A fetch is tried up to three times, a minute apart; a
# man whose fetch fails all three is left out and the next in rank takes his place. <jobs> fetches run at once, so a failure is only made up for after
# the first <count> have been tried.
#
# Writes <out dir>/<sample>.chrY.bam and .bai, <out dir>/fetch.tsv (one line a man tried:
# rank, sample, ok or failed, seconds, bytes, UTC start) and <out dir>/SHA256SUMS.
set -uo pipefail
rank=$1; urls=$2; ref=$3; out=$4; count=$5; jobs=$6
mkdir -p "$out/log"; chmod 700 "$out"
: > "$out/fetch.tsv"

fetch_one() {
  n=$1; s=$2
  u=$(awk -F'\t' -v s="$s" '$1==s{print $2}' "$urls")
  start=$(date -u +%Y-%m-%dT%H:%M:%SZ); t0=$(date +%s.%N); state=failed; bytes=0
  work=$(mktemp -d "$out/log/$s.XXXX")   # samtools writes the .crai it fetches to the cwd
  : > "$out/log/$s.err"
  for try in 1 2 3; do
    if [ -n "$u" ] && (cd "$work" && samtools view -b --no-PG -T "$ref" -o "$out/$s.chrY.bam" "$u" chrY) 2>> "$out/log/$s.err" \
       && samtools quickcheck "$out/$s.chrY.bam" && samtools index "$out/$s.chrY.bam"; then
      state=ok; bytes=$(stat -c %s "$out/$s.chrY.bam"); break
    fi
    rm -f "$out/$s.chrY.bam" "$out/$s.chrY.bam.bai"
    echo "try $try failed" >> "$out/log/$s.err"
    [ -z "$u" ] && break
    [ "$try" -lt 3 ] && sleep 60
  done
  rm -rf "$work"
  printf '%s\t%s\t%s\t%.1f\t%s\t%s\n' "$n" "$s" "$state" "$(echo "$(date +%s.%N) - $t0" | bc)" "$bytes" "$start" >> "$out/fetch.tsv"
}
export -f fetch_one; export urls ref out

next=1
while :; do
  have=$(awk -F'\t' '$3=="ok"' "$out/fetch.tsv" | wc -l)
  need=$((count - have)); [ "$need" -le 0 ] && break
  batch=$(awk -F'\t' -v a="$next" -v b=$((next + need - 1)) 'NR>1 && $1>=a && $1<=b {print $1" "$2}' "$rank")
  [ -z "$batch" ] && { echo "the ranking ran out with $have of $count men" >&2; exit 1; }
  echo "$batch" | xargs -P "$jobs" -L 1 bash -c 'fetch_one "$0" "$1"'
  next=$((next + need))
done
sort -n -o "$out/fetch.tsv" "$out/fetch.tsv"
(cd "$out" && sha256sum *.chrY.bam > SHA256SUMS)
echo "$(awk -F'\t' '$3=="ok"' "$out/fetch.tsv" | wc -l) ok, $(awk -F'\t' '$3!="ok"' "$out/fetch.tsv" | wc -l) failed; samtools $(samtools --version | head -1 | cut -d' ' -f2)"
