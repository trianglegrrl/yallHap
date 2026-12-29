#!/usr/bin/env bash
# Re-run the four published validations at the release commit and diff their
# calls.tsv against the committed ones (C8, Decision 14 in docs/review/2026-12-11/TASKS-2.2.md).
#
# Run from a clean checkout at the release tag (validate_concordance.py refuses
# anything else). Data are arguments; nothing is embedded or downloaded. For each
# dataset it runs validate_concordance.py and score_attainable.py, renders the
# docs/validation table (render_validation.py with --attainable and --calls), and
# lists the calls that changed. The posterior table of a re-run is counted from the
# re-run's own calls.tsv; the committed page of a dataset whose calls.tsv has fewer
# rows than its summary counts is rendered from the counts frozen in
# results/<name>/reliability.json. Results go to OUT (default rerun/), never to or
# inside results/ (refused), so the committed numbers stay put until the lists have
# been read and the changed calls entered in CHANGELOG.md.
#
# The committed results/aadr_v66p1/calls.tsv leaves out rows on purpose
# (VALIDATION_TESTING.md, Reproducing the concordance results). A re-run has them, so
# they are listed as "only in new"; the script says how many after that dataset, and
# that the re-run's calls.tsv is not to be copied over the committed one as it is. The
# steps for such a dataset are in VALIDATION_TESTING.md, "After a re-run of AADR".
#
# Per dataset in OUT: <name>/ (calls.tsv, summary.json, summary_attainable.json),
# <name>.md (the rendered table) and <name>.changed_calls.tsv (sample, config,
# old/new call, old/new relation). The diff compares only the sample and each
# configuration's call and relation, joined on sample, since every row gains
# support_score columns. $PYTHON (default python3) runs every script.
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

PYTHON=${PYTHON:-python3}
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

realpath_of() { "$PYTHON" -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$1"; }
results_dir=$(realpath_of results)
out_dir=$(realpath_of "$out")
case "$out_dir/" in
  "$results_dir"/*) echo "--out $out is results/ or inside it; the committed numbers must stay put" >&2; exit 2 ;;
esac

# The dataset title as the committed summary.json recorded it
field() { "$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "results/$1/summary.json" "$2"; }

# Samples whose call or relation differs from the committed calls.tsv, one row per configuration
changed_calls() { # old calls.tsv, new calls.tsv, output
  "$PYTHON" - "$@" <<'PY'
import csv, sys

old_path, new_path, out_path = sys.argv[1:]


def read(path):
    with open(path, newline="") as f:
        return {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}


old, new = read(old_path), read(new_path)
configs = sorted({c[: -len(".call")] for r in new.values() for c in r if c.endswith(".call")})
rows = []
for sample in sorted(old.keys() | new.keys()):
    if sample not in old or sample not in new:
        rows.append((sample, "-", "only in " + ("new" if sample in new else "old"), "", "", ""))
        continue
    for config in configs:
        before = (old[sample].get(f"{config}.call"), old[sample].get(f"{config}.relation"))
        after = (new[sample][f"{config}.call"], new[sample][f"{config}.relation"])
        if before != after:
            rows.append((sample, config, before[0], after[0], before[1], after[1]))
with open(out_path, "w") as f:
    f.write("sample\tconfig\told_call\tnew_call\told_relation\tnew_relation\n")
    for row in rows:
        f.write("\t".join("" if v is None else v for v in row) + "\n")
print(len(rows))
PY
}

# Men the committed summary.json counts that the committed calls.tsv has no row for
omitted_rows() { # name
  "$PYTHON" - "results/$1" <<'PY'
import json, sys

folder = sys.argv[1]
with open(f"{folder}/calls.tsv") as f:
    rows = sum(1 for _ in f) - 1
print(json.load(open(f"{folder}/summary.json"))["n_samples"] - rows)
PY
}

run() { # name, reference, vcf, extra validate_concordance.py arguments
  local name=$1 reference=$2 vcf=$3
  shift 3
  "$PYTHON" scripts/validate_concordance.py --vcf "$vcf" "$@" --dataset "$(field "$name" dataset)" \
    --reference "$reference" --bundle "$bundle" --out "$out/$name" --workers "$workers"
  "$PYTHON" scripts/score_attainable.py "$out/$name" --vcf "$vcf" --bundle "$bundle" --reference "$reference" \
    --workers "$workers"
  "$PYTHON" scripts/render_validation.py "$out/$name/summary.json" \
    --attainable "$out/$name/summary_attainable.json" --calls "$out/$name/calls.tsv" >"$out/$name.md"
  local changed
  changed=$(changed_calls "results/$name/calls.tsv" "$out/$name/calls.tsv" "$out/$name.changed_calls.tsv")
  echo "$name: $changed changed (sample, configuration) calls or relations, listed in $out/$name.changed_calls.tsv"
  local omitted
  omitted=$(omitted_rows "$name")
  if [ "$omitted" != 0 ]; then
    echo "$name: the committed results/$name/calls.tsv leaves out $omitted of the men its summary counts, on purpose (VALIDATION_TESTING.md, Reproducing the concordance results). The list has them as 'only in new': they are not changed calls and do not go in CHANGELOG.md. Do not copy $out/$name/calls.tsv over results/$name/ as it is, since that puts the rows back; tests/test_doc_numbers.py fails if they are. Follow 'After a re-run of AADR' in VALIDATION_TESTING.md: freeze reliability.json from the full $out/$name/calls.tsv, then copy the results with only the rows the committed file has."
  fi
}

mkdir -p "$out"
run aadr_v66p1 grch37 "$aadr_vcf" --anno "$aadr_anno"
run 1kg_phase3 grch37 "$kg_vcf" --labels "$kg_labels"
run gnomad_v312_1kg grch38 "$g1_vcf" --labels "$g1_labels"
run gnomad_v312_hgdp grch38 "$gh_vcf" --labels "$gh_labels"
echo "Next: read the lists, enter the changed calls in CHANGELOG.md, then copy $out/<name>/ over results/<name>/ and $out/<name>.md over docs/validation/<name>.md (but see any 'leaves out' line above first)."
