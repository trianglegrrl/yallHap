#!/usr/bin/env bash
# Re-run the four published validations at the release commit and diff their
# calls.tsv against the committed ones (C8, Decision 14 in docs/review/2026-12-11/TASKS-2.2.md).
#
# Run from a clean checkout at the release tag (validate_concordance.py refuses
# anything else). Data are arguments; nothing is embedded or downloaded. Results go
# to OUT (default rerun/), never over results/, so the committed numbers stay put
# until the diff has been read and the changed calls listed in CHANGELOG.md.
#
#     scripts/rerun_validation.sh --bundle BUNDLE_DIR \
#         --aadr-vcf VCF --aadr-anno ANNO \
#         --1kg-vcf VCF --1kg-labels TSV \
#         --gnomad-1kg-vcf VCF --gnomad-1kg-labels TSV \
#         --gnomad-hgdp-vcf VCF --gnomad-hgdp-labels TSV \
#         [--workers N] [--out OUT]
set -euo pipefail

usage() {
  sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
}

bundle="" aadr_vcf="" aadr_anno="" kg_vcf="" kg_labels="" g1_vcf="" g1_labels="" gh_vcf="" gh_labels=""
workers=12 out=rerun

while [ $# -gt 0 ]; do
  case $1 in
    -h|--help) usage; exit 0 ;;
    --bundle|--aadr-vcf|--aadr-anno|--1kg-vcf|--1kg-labels|--gnomad-1kg-vcf|--gnomad-1kg-labels|--gnomad-hgdp-vcf|--gnomad-hgdp-labels|--workers|--out)
      [ $# -ge 2 ] || { echo "$1 needs a value" >&2; exit 2; }
      case $1 in
        --bundle) bundle=$2 ;;
        --aadr-vcf) aadr_vcf=$2 ;;
        --aadr-anno) aadr_anno=$2 ;;
        --1kg-vcf) kg_vcf=$2 ;;
        --1kg-labels) kg_labels=$2 ;;
        --gnomad-1kg-vcf) g1_vcf=$2 ;;
        --gnomad-1kg-labels) g1_labels=$2 ;;
        --gnomad-hgdp-vcf) gh_vcf=$2 ;;
        --gnomad-hgdp-labels) gh_labels=$2 ;;
        --workers) workers=$2 ;;
        --out) out=$2 ;;
      esac
      shift 2 ;;
    *) echo "unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for v in bundle aadr_vcf aadr_anno kg_vcf kg_labels g1_vcf g1_labels gh_vcf gh_labels; do
  [ -n "${!v}" ] || { echo "missing --${v//_/-} (see --help)" >&2; usage >&2; exit 2; }
done
[ -f scripts/validate_concordance.py ] || { echo "run from the repository root" >&2; exit 2; }

# The dataset title and reference build as the committed summary.json recorded them
field() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "results/$1/summary.json" "$2"; }

run() { # name, reference, extra validate_concordance.py arguments
  local name=$1 reference=$2
  shift 2
  python scripts/validate_concordance.py "$@" --dataset "$(field "$name" dataset)" \
    --reference "$reference" --bundle "$bundle" --out "$out/$name" --workers "$workers"
  if diff -u "results/$name/calls.tsv" "$out/$name/calls.tsv" >"$out/$name.calls.diff"; then
    echo "$name: calls.tsv identical to the committed one"
  else
    echo "$name: calls.tsv differs: $(grep -c '^+[^+]' "$out/$name.calls.diff") changed rows, see $out/$name.calls.diff"
  fi
}

mkdir -p "$out"
run aadr_v66p1 grch37 --vcf "$aadr_vcf" --anno "$aadr_anno"
run 1kg_phase3 grch37 --vcf "$kg_vcf" --labels "$kg_labels"
run gnomad_v312_1kg grch38 --vcf "$g1_vcf" --labels "$g1_labels"
run gnomad_v312_hgdp grch38 --vcf "$gh_vcf" --labels "$gh_labels"
echo "Next: read the diffs, list the changed calls in CHANGELOG.md, then copy $out/<name>/ over results/<name>/."
