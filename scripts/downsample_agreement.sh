#!/usr/bin/env bash
# Task C5's full job on the VM: agreement of down-sampled calls with each man's own
# full-coverage call, on the gnomAD v3.1.2 HGDP+1kG men. Run from a git archive of
# the commit, with the downloads in $DOWNLOAD (chrY.vcf.bgz, its .tbi and
# hg19ToHg38.over.chain.gz, checked in download.json) and the AADR 1240K .snp at $SNP:
#
#   DOWNLOAD=~/c5/download SNP=/references/aadr/v66.p1/v66.p1_1240K.aadr.patch.PUB.snp \
#     SEED=20261213 WORKERS=40 YALLHAP_COMMIT=<sha> setsid nohup bash scripts/downsample_agreement.sh &
#
# DATA=<dir> uses that data directory (yfull_tree.json, ybrowse_snps_grch38.csv) instead of
# downloading bundle $BUNDLE (2026.10 by default).
#
# Writes results/downsample_agreement/ (summary.json, calls.tsv). The working
# files in work/ hold genotypes: delete them, and the download, when it ends.
set -euo pipefail
: "${DOWNLOAD:?}" "${SNP:?}" "${SEED:?}" "${WORKERS:?}" "${YALLHAP_COMMIT:?}"
export YALLHAP_COMMIT
THRESHOLD=${THRESHOLD:-0.5}
PY=.venv/bin/python
DA="$PY scripts/downsample_agreement.py"
OUT=results/downsample_agreement
mkdir -p work "$OUT"
stamp() { echo "$(date -u +%FT%TZ) $*"; }

stamp setup
test -x "$PY" || python3.12 -m venv .venv
.venv/bin/pip install -q --upgrade pip
.venv/bin/pip install -q -c constraints-dev.txt -e ".[analysis]"
# A published bundle, so the tree is fixed: YFull 14.06.0 in 2026.10. YBrowse isn't
# mirrored, so the SNP file can still differ; run records its sha256 and fetch date.
# DATA=<dir> uses an existing data directory instead, such as a kept copy of the
# YBrowse files another run used (YBrowse serves only its current file).
if [ -n "${DATA:-}" ]; then
  DATA=$(cd "$DATA" && pwd)
  if [ ! -f "$DATA/yfull_tree.json" ]; then
    echo "DATA=$DATA has no yfull_tree.json" >&2
    exit 2
  fi
  mkdir -p data  # the checkout has data/ already (data/.gitkeep): link each file into it
  ln -sfn "$DATA"/* data/
else
  BUNDLE=${BUNDLE:-2026.10}
  .venv/bin/yallhap download --bundle "$BUNDLE" --data-dir data
fi
bundle=data/BUNDLE.json; [ -f "$bundle" ] || bundle=
TREE=data/yfull_tree.json
SNPS=data/ybrowse_snps_grch38.csv

stamp tree sites
$DA tree-sites --tree "$TREE" --snps "$SNPS" --out work/tree_sites.tsv

stamp extract the tree sites, genotype fields only
bcftools view -R work/tree_sites.tsv "$DOWNLOAD/chrY.vcf.bgz" -Ou \
  | bcftools annotate -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ -Oz -o work/all.vcf.gz
bcftools index -t work/all.vcf.gz

stamp select men
$DA select-men --vcf work/all.vcf.gz --threshold "$THRESHOLD" \
  --out work/men.txt --summary work/men.json
bcftools view -S work/men.txt work/all.vcf.gz -Oz -o work/men.vcf.gz
bcftools index -t work/men.vcf.gz

stamp lift 1240K
$DA lift-1240k --snp "$SNP" --chain "$DOWNLOAD/hg19ToHg38.over.chain.gz" \
  --sites work/tree_sites.tsv --out work/1240k_grch38.txt --summary work/lift_1240k.json

stamp run
$DA run --vcf work/men.vcf.gz --tree "$TREE" --snps "$SNPS" \
  --sites-1240k work/1240k_grch38.txt --seed "$SEED" --workers "$WORKERS" \
  --provenance "$DOWNLOAD/download.json" ${bundle:+--provenance "$bundle"} \
  --provenance work/lift_1240k.json \
  --provenance work/men.json --out "$OUT"
stamp "done"
