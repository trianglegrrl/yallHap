"""
The harness's sample draw and thinning (harness/draw.py, harness/thin.py), and that the
files committed under harness/data are the ones those scripts make.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import subprocess
import sys
import tomllib
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

DATA = HARNESS / "data"
SEED = 20261230


def _load(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(f"harness_{name}", HARNESS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside the harness's code: a scored run refuses stray files there
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


draw = _load("draw")
thin = _load("thin")


# --- the draw ---------------------------------------------------------------------------


def test_draw_takes_the_ids_with_the_smallest_hashes() -> None:
    ids = [f"S{n}" for n in range(50)]
    by_hash = sorted(ids, key=lambda s: hashlib.sha256(f"7\t{s}".encode()).hexdigest())
    assert draw.draw(ids, seed=7, count=5) == tuple(sorted(by_hash[:5]))


def test_draw_does_not_depend_on_the_order_given() -> None:
    ids = [f"S{n}" for n in range(50)]
    assert draw.draw(ids, seed=7, count=5) == draw.draw(reversed(ids), seed=7, count=5)


def test_draw_changes_with_the_seed() -> None:
    ids = [f"S{n}" for n in range(200)]
    assert draw.draw(ids, seed=1, count=20) != draw.draw(ids, seed=2, count=20)


@pytest.mark.parametrize("count", [0, 4])
def test_draw_refuses_a_count_it_cannot_meet(count: int) -> None:
    with pytest.raises(ValueError, match="count"):
        draw.draw(["a", "b", "c"], seed=1, count=count)


def test_draw_refuses_a_repeated_id() -> None:
    with pytest.raises(ValueError, match="more than once"):
        draw.draw(["a", "b", "a"], seed=1, count=2)


def test_read_scored_needs_both_columns(tmp_path: Path) -> None:
    table = tmp_path / "calls.tsv"
    table.write_text("sample\tother\nS1\tx\n")
    with pytest.raises(ValueError, match="label"):
        draw.read_scored(table)


def test_read_scored_refuses_a_man_without_a_label(tmp_path: Path) -> None:
    table = tmp_path / "calls.tsv"
    table.write_text("sample\tlabel\nS1\tR-L21\nS2\t\n")
    with pytest.raises(ValueError, match="S2"):
        draw.read_scored(table)


def test_the_released_results_hold_1201_scored_men() -> None:
    calls = REPO / "results" / "1kg_phase3" / "calls.tsv"
    if not calls.is_file():
        pytest.skip("no results/ (running from the sdist)")
    assert len(draw.read_scored(calls)) == 1201


def test_the_committed_files_are_the_draw_with_the_recorded_seed(tmp_path: Path) -> None:
    """harness/data/pilot.* are what draw.py writes from the released results."""
    calls = REPO / "results" / "1kg_phase3" / "calls.tsv"
    if not calls.is_file():
        pytest.skip("no results/ (running from the sdist)")
    code = draw.main(
        ["--calls", str(calls), "--seed", str(SEED), "--count", "100", "--out", str(tmp_path)]
    )
    assert code == 0
    for name in ("pilot.samples", "pilot.labels.tsv", "pilot.pairs.tsv"):
        assert (tmp_path / name).read_bytes() == (DATA / name).read_bytes(), name
    samples = (DATA / "pilot.samples").read_text().split()
    assert len(samples) == len(set(samples)) == 100


def test_the_declarations_record_the_seed() -> None:
    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    thinned = next(d for d in bench["dataset"] if d["id"] == "pilot-thin")
    assert thinned["seeds"] == [SEED]
    converter = next(c for c in bench["converter"] if c["id"] == "thin")
    assert converter["run"][converter["run"].index("--seed") + 1] == str(SEED)


# --- thinning ---------------------------------------------------------------------------

HEADER = ["##fileformat=VCFv4.1", "##contig=<ID=Y>"]
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD"


def _record(pos: int, genotypes: str = "0\t1\t.\t0") -> str:
    return f"Y\t{pos}\t.\tA\tG\t100\tPASS\tAC=1\tGT\t{genotypes}"


def _vcf(tmp_path: Path, records: list[str], name: str = "in.vcf.gz") -> Path:
    path = tmp_path / name
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join([*HEADER, COLUMNS, *records]) + "\n")
    return path


def _ids(tmp_path: Path, ids: list[str]) -> Path:
    path = tmp_path / "ids.txt"
    path.write_text("".join(f"{name}\n" for name in ids))
    return path


def test_subset_keeps_the_named_columns_in_the_files_order(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10, "0\t1\t.\t1"), _record(20)])
    out = tmp_path / "out.vcf"
    code = thin.main([str(source), str(out), "--samples", str(_ids(tmp_path, ["D", "B"]))])
    assert code == 0
    lines = out.read_text().splitlines()
    assert lines[:2] == HEADER
    assert lines[2] == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tD"
    assert lines[3] == "Y\t10\t.\tA\tG\t100\tPASS\tAC=1\tGT\t1\t1"
    assert len(lines) == 5
    assert out.read_text().endswith("\n")


def test_subset_refuses_a_sample_the_file_lacks(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10)])
    out = tmp_path / "out.vcf"
    with pytest.raises(ValueError, match="Z"):
        thin.main([str(source), str(out), "--samples", str(_ids(tmp_path, ["A", "Z"]))])
    assert not out.exists()


def test_a_record_with_too_few_columns_is_refused(tmp_path: Path) -> None:
    """A file cut inside a record must not become a shorter input."""
    source = _vcf(tmp_path, [_record(10), "Y\t20\t.\tA\tG\t100\tPASS\tAC=1\tGT\t0\t1"])
    out = tmp_path / "out.vcf"
    with pytest.raises(ValueError, match="line 5"):
        thin.main([str(source), str(out), "--samples", str(_ids(tmp_path, ["A"]))])
    assert not out.exists()


def test_a_file_without_a_column_line_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "in.vcf.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("##fileformat=VCFv4.1\n")
    with pytest.raises(ValueError, match="#CHROM"):
        thin.main([str(path), str(tmp_path / "o.vcf"), "--samples", str(_ids(tmp_path, ["A"]))])


def test_an_existing_output_is_not_overwritten(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10)])
    out = tmp_path / "out.vcf"
    out.write_text("kept\n")
    with pytest.raises(FileExistsError):
        thin.main([str(source), str(out), "--samples", str(_ids(tmp_path, ["A"]))])
    assert out.read_text() == "kept\n"


def test_thinning_keeps_the_sites_with_the_smallest_hashes(tmp_path: Path) -> None:
    records = [_record(pos) for pos in range(100, 160)]
    source = _vcf(tmp_path, records)
    out = tmp_path / "out.vcf"
    samples = str(_ids(tmp_path, ["A", "B", "C", "D"]))
    code = thin.main([str(source), str(out), "--samples", samples, "--sites", "7", "--seed", "3"])
    assert code == 0
    kept = [line for line in out.read_text().splitlines() if not line.startswith("#")]

    def rank(pos: int) -> str:
        return hashlib.sha256(f"3\tY\t{pos}\tA\tG\t0".encode()).hexdigest()

    expected = sorted(sorted(range(100, 160), key=rank)[:7])
    assert [int(line.split("\t")[1]) for line in kept] == expected


def test_thinning_is_the_same_draw_whichever_samples_are_kept(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(pos) for pos in range(100, 160)])
    positions = []
    for number, ids in enumerate((["A"], ["B", "C", "D"])):
        out = tmp_path / f"out{number}.vcf"
        folder = tmp_path / f"ids{number}"
        folder.mkdir()
        thin.main(
            [
                str(source),
                str(out),
                "--samples",
                str(_ids(folder, ids)),
                "--sites",
                "9",
                "--seed",
                "1",
            ]
        )
        rows = [line for line in out.read_text().splitlines() if not line.startswith("#")]
        positions.append([row.split("\t")[1] for row in rows])
    assert positions[0] == positions[1]
    assert len(positions[0]) == 9


def test_two_records_at_one_site_are_drawn_separately(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10), _record(10), _record(11)])
    out = tmp_path / "out.vcf"
    samples = str(_ids(tmp_path, ["A"]))
    thin.main([str(source), str(out), "--samples", samples, "--sites", "3", "--seed", "1"])
    assert sum(not line.startswith("#") for line in out.read_text().splitlines()) == 3


def test_thinning_refuses_more_sites_than_the_file_has(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10), _record(20)])
    out = tmp_path / "out.vcf"
    samples = str(_ids(tmp_path, ["A"]))
    with pytest.raises(ValueError, match="2 records"):
        thin.main([str(source), str(out), "--samples", samples, "--sites", "3", "--seed", "1"])
    assert not out.exists()


def test_sites_and_seed_go_together(tmp_path: Path) -> None:
    source = _vcf(tmp_path, [_record(10)])
    with pytest.raises(SystemExit):
        thin.main(
            [
                str(source),
                str(tmp_path / "o.vcf"),
                "--samples",
                str(_ids(tmp_path, ["A"])),
                "--sites",
                "1",
            ]
        )


# --- the declarations -------------------------------------------------------------------


def _declared_files() -> list[tuple[str, str]]:
    """(path, sha256) of every single-file artefact and resource in bench.toml."""
    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    found = []
    for kind in ("tool", "tree", "converter"):
        for owner in bench.get(kind, []):
            for item in (owner.get("artefact", {}), *owner.get("resources", [])):
                if "path" in item and "sha256" in item:
                    found.append((item["path"], item["sha256"]))
    return found


def test_checksums_declared_for_committed_files_are_theirs() -> None:
    """bench.toml gives the sha256 of the converter script, thin.py and the sample list;
    an edit to one of them without the other would make `hk` refuse the run."""
    committed = [(path, sha) for path, sha in _declared_files() if (REPO / path).is_file()]
    assert {path for path, _ in committed} >= {
        "harness/wrappers/make_vcf.sh",
        "harness/thin.py",
        "harness/data/pilot.samples",
    }
    for path, declared in committed:
        assert hashlib.sha256((REPO / path).read_bytes()).hexdigest() == declared, path


def test_every_other_checksum_is_a_digest_or_a_placeholder() -> None:
    for path, declared in _declared_files():
        digest = len(declared) == 64 and set(declared) <= set("0123456789abcdef")
        assert digest or declared.startswith("TODO"), path


def test_the_harnesskit_pin_is_a_full_commit_hash() -> None:
    pin = (HARNESS / "HARNESSKIT_COMMIT").read_text()
    assert pin.endswith("\n") and len(pin.strip()) == 40
    assert set(pin.strip()) <= set("0123456789abcdef")


def _git_ignores(path: str) -> bool | None:
    """Whether git ignores a path of the repository; None when this is not a checkout."""
    try:
        done = subprocess.run(
            ["git", "check-ignore", "-q", path], cwd=REPO, capture_output=True, timeout=60
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    return {0: True, 1: False}.get(done.returncode)


@pytest.mark.parametrize("name", ["x.vcf.gz", "x.vcf.gz.tbi", "x.bam", "x.cram", "x.vcf"])
def test_a_genotype_file_in_harness_data_is_ignored(name: str) -> None:
    """The repository commits no genotype files; harness/data tracks declarations only."""
    ignored = _git_ignores(f"harness/data/{name}")
    if ignored is None:
        pytest.skip("not a git checkout")
    assert ignored


@pytest.mark.parametrize("name", ["pilot.samples", "pilot.labels.tsv", "pilot.pairs.tsv"])
def test_the_pilots_committed_files_are_not_ignored(name: str) -> None:
    """The repository ignores every `data/` folder; these three must be tracked."""
    ignored = _git_ignores(f"harness/data/{name}")
    if ignored is None:
        pytest.skip("not a git checkout")
    assert not ignored


# What each measure of a criterion can be read from (harnesskit's SPEC, section 10):
# conflicts and exact from a truth with labels, pair-conflicts from a consistency truth.
PAIR_KINDS = {"pair-consistency", "self-consistency"}


def _yields(measure: str, kind: str) -> bool:
    if measure == "pair-conflicts":
        return kind in PAIR_KINDS
    if measure in ("conflicts", "exact"):
        return kind not in PAIR_KINDS
    return True


def test_every_primary_configs_dataset_has_a_truth_for_the_criterion() -> None:
    """`subject-vs-each` compares the primaries on every dataset. Where no truth of a
    dataset yields the measure, the verdict can only be "cannot be evaluated"."""
    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    truths = tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
    dataset_of = {item["id"]: item["dataset"] for item in bench["input"]}
    primaries = {dataset_of[c["input"]] for c in bench["config"] if c["primary"]}
    assert primaries == {"pilot", "pilot-thin"}
    for criterion in bench["analysis"]["pilot"]["criterion"]:
        for dataset in primaries:
            kinds = [t["kind"] for t in truths if t.get("dataset") == dataset]
            assert any(_yields(criterion["measure"], kind) for kind in kinds), dataset


def test_the_method_log_names_every_declared_truth() -> None:
    """`hk` scores only the truths an entry's Truth field names."""
    declared = {t["id"] for t in tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]}
    log = (REPO / "METHOD_LOG.md").read_text().splitlines()
    named = [line.removeprefix("**Truth:**") for line in log if line.startswith("**Truth:**")]
    assert {name.strip() for line in named for name in line.split(",")} == declared
