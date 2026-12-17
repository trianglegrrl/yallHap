"""
`yallhap classify` end to end on whole-chrY inputs (K11, the release tier).

A simulated 30x BAM and gVCF over the span of the real tree's 409,951 sites, built by
scripts/whole_chry_inputs.py from one man of the tree's deepest node (no real person's
data). Run by `scripts/vm_tier.py --release` with YALLHAP_TEST_DATA set; Linux only, for
`/usr/bin/time -v`.

Measured on popmix-fast (c3-highcpu-44, 2026-12-17, 4fcb948, the 2026-12-14 data): the gVCF
classified in 33.7 s at 2.16 GB peak, the BAM in 61.3 s at 2.31 GB. The inputs took 1.4 s
and 43 s to build and are 4.6 MB and 87 MB. The limits are the measured figures with a
margin of 1.25x for the gVCF and 1.17x for the BAM (memory, 2,700 MB) and 1.5x (gVCF time, 50 s) or 2.5x (BAM time).
Startup is 27 s and 2.0 GB of every run, so these limits catch a large regression only;
`scripts/perf_record.py`'s gate catches the smaller ones. Each call must also have read
the man's path: exactly 2,159 derived sites and none ancestral (the data is pinned by sha256).
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest
from conftest import require_data

from yallhap.heuristic import BRANCH_MIN_DERIVED
from yallhap.tree import Tree

pytestmark = [
    pytest.mark.release,
    pytest.mark.skipif(sys.platform != "linux", reason="needs GNU /usr/bin/time -v"),
]

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
TIME = shutil.which("time") or "/usr/bin/time"
YALLHAP = str(Path(sys.executable).parent / "yallhap")
MAX_MB = 2700
GVCF_SECONDS = 50
BAM_SECONDS = 150
# Measured on the plain gVCF and the BAM (2026-12-14 data): 2,169 path sites tested, 2,159
# derived, 0 ancestral, 10 missing. A reader that lost or gained sites changes the count.
PATH_DERIVED = 2159


def expected_call(clf: Any, target: str) -> str:
    """
    The deepest node on the man's path the heuristic may call: one with at least
    BRANCH_MIN_DERIVED SNP positions. His deepest node, R-BY18291, has one position, so the
    single-site floor stops the call at its parent, R-A24487, which has two.
    """
    for node in clf.tree.path_to_root(target):
        if len({pos for pos, _ in clf._node_to_snp_info.get(node, [])}) >= BRANCH_MIN_DERIVED:
            return node
    raise AssertionError(f"no node on the path to {target} has {BRANCH_MIN_DERIVED} positions")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory: pytest.TempPathFactory) -> Iterator[dict[str, Path | str]]:
    sys.path.insert(0, str(SCRIPTS))
    import whole_chry_inputs as sim

    work = tmp_path_factory.mktemp("whole_chry")
    data = require_data("yfull_tree.json").parent
    clf, alleles, derived, target = sim.simulate_man(data, "grch38")
    sim.build_gvcf(work / "plain.g.vcf.gz", alleles, derived, "grch38")
    sim.build_gvcf(work / "non_ref.g.vcf.gz", alleles, derived, "grch38", non_ref=True)
    sim.build_bam(work / "sim30x.bam", alleles, derived, "grch38")
    yield {"work": work, "target": target, "expected": expected_call(clf, target)}
    shutil.rmtree(work, ignore_errors=True)


def classify(path: Path, work: Path) -> tuple[dict[str, Any], float, float]:
    """(the JSON call, seconds, peak MB) of `yallhap classify path`, measured by /usr/bin/time."""
    out = work / f"{path.name}.json"
    argv = [TIME, "-v", YALLHAP, "classify", str(path)]
    argv += ["--tree", str(require_data("yfull_tree.json"))]
    argv += ["--snp-db", str(require_data("ybrowse_snps_grch38.csv"))]
    argv += ["--reference", "grch38", "--format", "json", "--output", str(out)]
    done = subprocess.run(argv, capture_output=True, text=True)
    elapsed = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", done.stderr)
    peak = re.search(r"Maximum resident set size \(kbytes\): (\d+)", done.stderr)
    assert elapsed and peak, done.stderr[-500:]
    seconds = sum(float(p) * 60**i for i, p in enumerate(reversed(elapsed.group(1).split(":"))))
    return json.loads(out.read_text()), seconds, int(peak.group(1)) / 1024


def check(inputs: dict[str, Path | str], name: str, seconds_limit: float) -> None:
    work = Path(inputs["work"])
    result, seconds, mb = classify(work / name, work)
    call, stats = result["haplogroup"], result["snp_stats"]
    tree = Tree.from_json(require_data("yfull_tree.json"))
    assert call in tree.path_to_root(str(inputs["target"])), f"{call} is off the man's lineage"
    assert call == inputs["expected"] == "R-A24487"  # the rule explains it; the literal guards it
    assert stats["path_derived"] == PATH_DERIVED, f"{stats['path_derived']} derived path sites"
    assert stats["path_ancestral"] == 0, stats
    assert seconds < seconds_limit, f"{seconds:.0f} s (limit {seconds_limit} s)"
    assert mb < MAX_MB, f"{mb:.0f} MB (limit {MAX_MB} MB)"


def test_whole_chry_30x_bam_is_called_within_the_limits(inputs: dict[str, Path | str]) -> None:
    check(inputs, "sim30x.bam", BAM_SECONDS)


def test_whole_chry_gvcf_is_called_within_the_limits(inputs: dict[str, Path | str]) -> None:
    check(inputs, "plain.g.vcf.gz", GVCF_SECONDS)


def test_gvcf_with_non_ref_alternates_gets_no_call_until_2_2_1(
    inputs: dict[str, Path | str],
) -> None:
    """
    The known gap (TASKS-2.2.md, Decision 30): GATK writes `<NON_REF>` as an alternate, and
    Variant.is_snp drops such records, so no site is tested and there is no call. 2.2.1 fixes
    it: then flip this to check(inputs, "non_ref.g.vcf.gz", GVCF_SECONDS).
    """
    work = Path(inputs["work"])
    result, _, _ = classify(work / "non_ref.g.vcf.gz", work)
    assert result["haplogroup"] == "NA"
    assert result["snp_stats"]["path_tested"] == 0
    assert result["snp_stats"]["informative_tested"] == 0
