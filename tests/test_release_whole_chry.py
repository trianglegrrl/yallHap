"""
`yallhap classify` end to end on whole-chrY inputs (K11, the release tier).

A simulated 30x BAM and gVCF over the span of the real tree's 409,951 sites, built by
scripts/whole_chry_inputs.py from one man of the tree's deepest node (no real person's
data). Run by `scripts/vm_tier.py --release` with YALLHAP_TEST_DATA set; Linux only, for
`/usr/bin/time -v`.

Measured on popmix-fast (c3-highcpu-44, 2026-12-17, 4fcb948, the 2026-12-14 data): the gVCF
classified in 33.7 s at 2.16 GB peak, the BAM in 61.3 s at 2.31 GB. The inputs took 1.4 s
and 43 s to build and are 4.6 MB and 87 MB. The limits are the measured figures with a
margin of 1.5x (memory) and 2.5x (time).
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import require_data

from yallhap.tree import Tree

pytestmark = [
    pytest.mark.release,
    pytest.mark.skipif(sys.platform != "linux", reason="needs GNU /usr/bin/time -v"),
]

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
TIME = shutil.which("time") or "/usr/bin/time"
YALLHAP = str(Path(sys.executable).parent / "yallhap")
MAX_MB = 3500
GVCF_SECONDS = 90
BAM_SECONDS = 150
# What the pinned 2026-12-14 data gives the simulated man, whose deepest node is R-BY18291
EXPECTED_CALL = "R-A24487"


@pytest.fixture(scope="module")
def inputs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path | str]:
    sys.path.insert(0, str(SCRIPTS))
    import whole_chry_inputs as sim

    work = tmp_path_factory.mktemp("whole_chry")
    data = require_data("yfull_tree.json").parent
    _, alleles, derived, target = sim.simulate_man(data, "grch38")
    sim.build_gvcf(work / "plain.g.vcf.gz", alleles, derived, "grch38")
    sim.build_gvcf(work / "non_ref.g.vcf.gz", alleles, derived, "grch38", non_ref=True)
    sim.build_bam(work / "sim30x.bam", alleles, derived, "grch38")
    return {"work": work, "target": target}


def classify(path: Path, work: Path) -> tuple[str, float, float]:
    """(haplogroup, seconds, peak MB) of `yallhap classify path`, measured by /usr/bin/time."""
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
    return json.loads(out.read_text())["haplogroup"], seconds, int(peak.group(1)) / 1024


def check(inputs: dict[str, Path | str], name: str, seconds_limit: float) -> None:
    work = Path(inputs["work"])
    call, seconds, mb = classify(work / name, work)
    tree = Tree.from_json(require_data("yfull_tree.json"))
    assert call in tree.path_to_root(str(inputs["target"])), f"{call} is off the man's lineage"
    assert call == EXPECTED_CALL
    assert seconds < seconds_limit, f"{seconds:.0f} s (limit {seconds_limit} s)"
    assert mb < MAX_MB, f"{mb:.0f} MB (limit {MAX_MB} MB)"


def test_whole_chry_30x_bam_is_called_within_the_limits(inputs: dict[str, Path | str]) -> None:
    check(inputs, "sim30x.bam", BAM_SECONDS)


def test_whole_chry_gvcf_is_called_within_the_limits(inputs: dict[str, Path | str]) -> None:
    check(inputs, "plain.g.vcf.gz", GVCF_SECONDS)


@pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="a record with a <NON_REF> alternate, as GATK writes every gVCF site, is dropped "
    "as not a SNP (Variant.is_snp), so the man has no call",
)
def test_gatk_style_gvcf_is_called(inputs: dict[str, Path | str]) -> None:
    check(inputs, "non_ref.g.vcf.gz", GVCF_SECONDS)
