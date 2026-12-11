#!/usr/bin/env bash
# Install each file in DIST_DIR (the wheel, then the sdist) into its own clean venv
# and check it: --version agrees with the package (and with $TAG, when set), the
# skill files ship, and `yallhap classify` and `yallhap batch` call the expected
# haplogroups on the minitree fixture. Then run the test suite from the sdist.
# Used by ci.yml (dist job) and release.yml; run from the repository root.
#
#     scripts/smoke_dist.sh dist
set -euo pipefail

dist=$(cd "${1:?usage: smoke_dist.sh DIST_DIR}" && pwd)
root=$(pwd)
work=$(mktemp -d)
fixture=$root/tests/fixtures/minitree

for kind in whl tar.gz; do
  venv=$work/run-$kind
  python -m venv "$venv"
  "$venv/bin/pip" install -q "$dist"/*."$kind"
  # Away from the checkout, so what runs is the installed package
  cd "$work"

  installed=$("$venv/bin/yallhap" --version)
  version=$("$venv/bin/python" -c "import yallhap; print(yallhap.__version__)")
  echo "$kind: $installed"
  case "$installed" in *"$version"*) ;; *) echo "--version says '$installed', not $version"; exit 1;; esac
  if [ -n "${TAG:-}" ] && [ "v$version" != "$TAG" ]; then
    echo "tag $TAG but the $kind installs $version"; exit 1
  fi
  "$venv/bin/yallhap" --help > /dev/null
  "$venv/bin/yallhap" classify --help > /dev/null
  "$venv/bin/yallhap" install-skill --dest "$work/skill-$kind"
  test -s "$work/skill-$kind/SKILL.md" || { echo "the $kind did not carry the skill files"; exit 1; }

  # VCFs written by the helper the pipelines workflow uses, with the installed package
  "$venv/bin/python" "$root/scripts/pipeline_fixture.py" prepare "$work/fixture-$kind"
  vcfs=$work/fixture-$kind/reference
  "$venv/bin/yallhap" classify "$vcfs/S2.vcf.gz" -t "$fixture/tree.json" -s "$fixture/snps_grch38.csv" \
    --format json > "$work/classify-$kind.json"
  "$venv/bin/yallhap" batch "$vcfs"/S?.vcf.gz -t "$fixture/tree.json" -s "$fixture/snps_grch38.csv" \
    -o "$work/batch-$kind.tsv"
  CLASSIFY_JSON=$work/classify-$kind.json BATCH_TSV=$work/batch-$kind.tsv \
    "$venv/bin/python" - "$root/scripts" <<'PY'
import csv
import json
import os
import sys

sys.path.insert(0, sys.argv[1])
from pipeline_fixture import EXPECTED

called = json.load(open(os.environ["CLASSIFY_JSON"]))["haplogroup"]
assert called == EXPECTED["S2"], f"classify: {called} != {EXPECTED['S2']}"
with open(os.environ["BATCH_TSV"], newline="") as handle:
    batch = {row["sample"]: row["haplogroup"] for row in csv.DictReader(handle, delimiter="\t")}
assert batch == EXPECTED, f"batch: {batch} != {EXPECTED}"
print("classify and batch call the expected haplogroups")
PY
  cd "$root"
done

mkdir "$work/sdist"
tar -xzf "$dist"/*.tar.gz -C "$work/sdist" --strip-components=1
cd "$work/sdist"
python -m venv .venv
.venv/bin/pip install -q ".[dev]"
.venv/bin/python -m pytest -q --no-cov
