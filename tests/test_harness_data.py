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
    made_by = thinned["made_by"]
    assert made_by[made_by.index("--seed") + 1] == str(SEED)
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


def test_every_other_checksum_is_a_digest() -> None:
    """No placeholder is left: `hk lock add` refuses one."""
    for path, declared in _declared_files():
        assert len(declared) == 64 and set(declared) <= set("0123456789abcdef"), path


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


def _bench() -> dict:
    return tomllib.loads((HARNESS / "bench.toml").read_text())


def _datasets_of(analysis: str, primary_only: bool = False) -> set[str]:
    """The datasets of an analysis's configs."""
    bench = _bench()
    dataset_of = {item["id"]: item["dataset"] for item in bench["input"]}
    return {
        dataset_of[config["input"]]
        for config in bench["config"]
        if analysis in config["analysis"] and (config["primary"] or not primary_only)
    }


PILOTS = ("pilot", "pilot-full")
BAM_ANALYSES = ("bam-choose", "bam-choose-shallow", "bam-check")


def _criteria(analyses: tuple[str, ...] = PILOTS) -> list[tuple[str, dict]]:
    """(analysis, criterion) for every pass mark declared in those analyses."""
    return [
        (name, criterion)
        for name, analysis in _bench()["analysis"].items()
        if name in analyses
        for criterion in analysis.get("criterion", [])
    ]


def test_the_pilot_has_one_pass_mark_and_it_is_on_the_full_file_alone() -> None:
    """The owner allowed the pilot one criterion. It sits in `pilot-full`, which has no config on
    the thinned file: one conflict floor holds for every truth of an analysis, and a
    shortfall on a thinned truth would otherwise refuse the scoring of the full file."""
    criteria = _criteria()
    assert [name for name, _ in criteria] == ["pilot-full"]
    assert _datasets_of("pilot-full") == {"pilot"}
    criterion = criteria[0][1]
    assert criterion["measure"] == "conflicts" and criterion["compare"] == "subject-vs-each"
    assert criterion["guard"] == ["no-call"] and criterion["alpha"] == 0.05


def test_every_analysis_has_both_limits_as_numbers() -> None:
    """`hk lock add` refuses a placeholder, and a run needs `max_no_call`."""
    analyses = _bench()["analysis"]
    assert set(analyses) == {*PILOTS, *BAM_ANALYSES, "pairs", "modern"}
    for name, analysis in analyses.items():
        for limit in ("max_no_call", "canary_conflict_floor"):
            value = analysis[limit]
            assert isinstance(value, float) and 0.0 <= value <= 1.0, (name, limit)


def test_the_two_analyses_share_the_full_file_configs() -> None:
    """`pilot` is as METHOD_LOG.md entry 1 has it: all eight configs. `pilot-full` runs
    the four on the full file again, under its own lock."""
    configs = _bench()["config"]
    of = {
        name: {c["id"] for c in configs if name in c["analysis"]}
        for name in ("pilot", "pilot-full")
    }
    assert len(of["pilot"]) == 8
    assert of["pilot-full"] == {"yallhap-heuristic", "yallhap-bayesian", "yhaplo", "haplogrouper"}
    assert of["pilot-full"] < of["pilot"]
    assert _datasets_of("pilot") == {"pilot", "pilot-thin"}


def test_the_criterions_dataset_has_a_truth_that_yields_its_measure() -> None:
    """`subject-vs-each` compares the primaries on every dataset of the analysis. Where
    no truth of a dataset yields the measure, the verdict can only be "cannot be
    evaluated"."""
    truths = tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
    for analysis, criterion in _criteria():
        named = _log_truths()[analysis]
        for dataset in _datasets_of(analysis, primary_only=True):
            kinds = [t["kind"] for t in truths if t.get("dataset") == dataset and t["id"] in named]
            assert any(_yields(criterion["measure"], kind) for kind in kinds), dataset


def _log_truths() -> dict[str, set[str]]:
    """The truths each analysis's entries name: `hk` scores exactly those."""
    found: dict[str, set[str]] = {}
    analysis = ""
    for line in (REPO / "METHOD_LOG.md").read_text().splitlines():
        if line.startswith("**Analysis:**"):
            analysis = line.removeprefix("**Analysis:**").strip()
        elif line.startswith("**Truth:**"):
            names = line.removeprefix("**Truth:**").split(",")
            found.setdefault(analysis, set()).update(name.strip() for name in names)
    return found


def test_the_method_log_gives_each_analysis_its_truths() -> None:
    """A truth on the thinned file under `pilot-full` would bring the thinned file's
    shuffled-label check into the scoring of the full file."""
    assert _log_truths() == {
        "pilot": {"poznik-labels", "poznik-labels-thin", "thin-vs-full"},
        "pilot-full": {"poznik-labels"},
        "bam-choose": {
            "bam-depth-vs-released",
            "bam-vcf-calls",
            "bam-thin-vs-released",
            "bam-thin-vs-full",
        },
        "bam-choose-shallow": {"bam-shallow-vs-full"},
        "bam-check": {
            "check-depth-vs-released",
            "check-vcf-calls",
            "check-thin-vs-released",
            "check-thin-vs-full",
        },
        "pairs": {"father-son"},
        "modern": {
            "modern-phase3-labels",
            "modern-g1kg-labels",
            "modern-hgdp-labels",
            "modern-two-depths",
        },
    }


def test_the_method_log_names_every_declared_truth() -> None:
    """`hk` scores only the truths an entry's Truth field names."""
    declared = {t["id"] for t in tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]}
    log = (REPO / "METHOD_LOG.md").read_text().splitlines()
    named = [line.removeprefix("**Truth:**") for line in log if line.startswith("**Truth:**")]
    assert {name.strip() for line in named for name in line.split(",")} == declared


# --- HaploGrouper's environment -----------------------------------------------------------

INSTALL_PACKAGES = HARNESS / "wrappers" / "install_packages.sh"


def _tool(name: str) -> dict:
    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    return next(tool for tool in bench["tool"] if tool["id"] == name)


def test_haplogrouper_runs_in_an_environment_of_its_own_with_numpy_pinned() -> None:
    """HaploGrouper needs numpy and ships no package. Run by the `python3` on PATH, it
    would take whatever numpy that Python has, and the lock would not say which."""
    tool = _tool("haplogrouper")
    assert tool["prepare"][:3] == ["bash", "harness/wrappers/install_packages.sh", "{install}"]
    packages = tool["prepare"][3:]
    assert [package.split("==")[0] for package in packages] == ["numpy"]
    assert all(package.count("==") == 1 and package.split("==")[1] for package in packages)
    assert tool["prepare_network"] is True
    assert tool["wrapper"] == "harness/wrappers/install_packages.sh"
    assert tool["run"][:2] == ["{install}/bin/python", "{artefact_dir}/haploGrouper.py"]


def test_no_tool_is_run_by_a_python_found_on_path() -> None:
    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    for tool in bench["tool"]:
        assert not tool["run"][0].startswith("python"), tool["id"]


@pytest.mark.parametrize(
    "arguments",
    [[], ["only-a-directory"], ["directory", "numpy"], ["directory", "numpy>=2"], ["d", "-r", "x"]],
)
def test_install_packages_refuses_what_is_not_a_pinned_package(
    arguments: list[str], tmp_path: Path
) -> None:
    """Before it makes anything: an unpinned package would install whatever is newest."""
    done = subprocess.run(
        ["bash", str(INSTALL_PACKAGES), *arguments],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert done.returncode == 2
    assert "usage" in done.stderr or "pinned" in done.stderr
    assert list(tmp_path.iterdir()) == []


# --- the values METHOD_LOG.md states ------------------------------------------------------


def test_the_limits_are_the_ones_the_method_log_states() -> None:
    """Entries 2 and 3 give 0.05 and 0.5 for the pilot's analyses and entry 6 gives them
    for `bam-choose`; entry 7 gives 1.0 for the files that are expected to give no call;
    entry 8 gives entry 6's for `bam-check`. A lock holds each text."""
    stated = dict.fromkeys((*PILOTS, "bam-choose", "bam-check"), 0.05)
    stated |= {"bam-choose-shallow": 1.0}
    # Entry 9 gives the same number for `pairs`; the `pairs` lock holds that entry.
    stated |= {"pairs": 0.05}
    # Entry 11 gives the same number for `modern`; the `modern` lock holds that entry.
    stated |= {"modern": 0.05}
    analyses = _bench()["analysis"]
    assert set(analyses) == set(stated)
    for name, analysis in analyses.items():
        assert analysis["max_no_call"] == stated[name], name
        assert analysis["canary_conflict_floor"] == 0.5, name


def test_the_pass_mark_is_the_one_the_method_log_states() -> None:
    """Entry 3: no more conflicts than each other tool, exact McNemar test at 0.05, and
    no more no-calls."""
    assert [criterion for _, criterion in _criteria()] == [
        {
            "measure": "conflicts",
            "compare": "subject-vs-each",
            "rule": "not-worse",
            "test": "mcnemar-exact",
            "alpha": 0.05,
            "guard": ["no-call"],
        }
    ]


def test_haplogrouper_gets_the_numpy_the_method_log_states() -> None:
    assert _tool("haplogrouper")["prepare"][3:] == ["numpy==2.5.5"]


def test_every_config_runs_twice() -> None:
    """Entries 1 and 3 say twice; two repetitions are also what shows a tool whose calls
    differ between runs."""
    for config in _bench()["config"]:
        assert config["repetitions"] == 2, config["id"]


# --- the BAM depth test (issue 12; METHOD_LOG.md entries 6 and 7) --------------------------

LOOSER = ("bam-d1", "bam-d2", "bam-d3")


def _bam_configs() -> dict[str, dict]:
    return {c["id"]: c for c in _bench()["config"] if c["tool"] == "yallhap-bam"}


def test_the_bam_tool_is_the_released_wheel() -> None:
    """Entry 6: the subject is the 2.3.1 wheel, so `yallhap-bam` names the same file."""
    assert _tool("yallhap-bam")["artefact"] == _tool("yallhap")["artefact"]
    assert _tool("yallhap-bam")["version"] == _tool("yallhap")["version"] == "2.3.1"


def test_each_group_of_files_is_run_at_the_four_depths() -> None:
    """One variant a depth: `default` is no --min-depth, which is 10 reads for a BAM."""
    configs = _bam_configs()
    assert len(configs) == 20
    groups = [("bam", s) for s in ("", "-thin-well", "-thin-shallow")]
    groups += [("check", s) for s in ("", "-thin-well")]
    for prefix, suffix in groups:
        group = [configs[f"{prefix}-d{depth}{suffix}"] for depth in (10, 1, 2, 3)]
        assert [c["values"]["depth"] for c in group] == ["default", "1", "2", "3"]
        assert [c["variant"] for c in group] == ["d10", "d1", "d2", "d3"]
        assert len({c["input"] for c in group}) == 1
        assert all(c["primary"] and c["repetitions"] == 2 for c in group)


def test_the_files_below_the_cutoff_are_judged_by_no_analysis_with_a_limit() -> None:
    """Entry 7: the copies that are not well covered are reported only. Their configs are
    in `bam-choose-shallow` alone, which has no criterion."""
    for name, config in _bam_configs().items():
        if name.startswith("check-"):
            assert config["analysis"] == ["bam-check"], name
        elif name.endswith("-thin-shallow"):
            assert config["analysis"] == ["bam-choose-shallow"], name
        elif name.endswith("-thin-well"):
            assert config["analysis"] == ["bam-choose"], name
        else:
            assert config["analysis"] == ["bam-choose", "bam-choose-shallow"], name
    assert _criteria(("bam-choose-shallow",)) == []


def test_the_owners_floor_is_declared_for_each_looser_depth() -> None:
    """Entry 6: a looser minimum has no more conflicts with the VCF calls than the
    released minimum and no more men without a call, by the counts and with no test; and
    no more thinned copies without a call."""
    full = [
        {
            "measure": "conflicts",
            "compare": "config-vs-config",
            "a": looser,
            "b": "bam-d10",
            "rule": "not-worse",
            "guard": ["no-call"],
        }
        for looser in LOOSER
    ]
    thin = [
        {
            "measure": "no-call",
            "compare": "config-vs-config",
            "a": f"{looser}-thin-well",
            "b": "bam-d10-thin-well",
            "rule": "not-worse",
        }
        for looser in LOOSER
    ]
    assert [criterion for _, criterion in _criteria(("bam-choose",))] == full + thin


def test_every_looser_depth_is_compared_with_the_release_on_each_truth() -> None:
    """The limits of entry 6 are read from these pairs; one left out would be a limit
    nobody checks."""
    pairs = {
        truth["id"]: {tuple(pair) for pair in truth["config_pairs"]}
        for truth in tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
        if truth["id"].startswith("bam-") and truth["kind"] == "self-consistency"
    }
    assert pairs["bam-depth-vs-released"] == {(looser, "bam-d10") for looser in LOOSER}
    assert pairs["bam-thin-vs-released"] == {
        (f"{looser}-thin-well", "bam-d10-thin-well") for looser in LOOSER
    }
    for truth, group in (("bam-thin-vs-full", "well"), ("bam-shallow-vs-full", "shallow")):
        assert pairs[truth] == {
            (f"bam-d{depth}-thin-{group}", "bam-d10") for depth in (10, 1, 2, 3)
        }


def test_the_method_log_gives_the_levels_and_the_seed_the_script_uses() -> None:
    spec = importlib.util.spec_from_file_location(
        "make_bam_sets", REPO / "scripts" / "make_bam_sets.py"
    )
    assert spec is not None and spec.loader is not None
    sets = importlib.util.module_from_spec(spec)
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(sets)
    finally:
        sys.dont_write_bytecode = written
    log = (REPO / "METHOD_LOG.md").read_text()
    assert sets.LEVELS == (80, 70, 68, 66, 64, 62, 60, 50, 25)
    assert "80, 70, 68, 66, 64, 62, 60, 50 and 25 percent of its reads" in log
    assert f"seed {sets.SEED})" in log


# --- the second set (METHOD_LOG.md entry 8) ------------------------------------------------


def test_the_second_set_shares_no_man_with_the_first() -> None:
    """Entry 8: the revised limit is tested on men it was not written from."""
    first = set((DATA / "bam-choose.full-well.samples").read_text().split())
    second = set((DATA / "bam-check.full-well.samples").read_text().split())
    assert len(first) == len(second) == 100
    assert first.isdisjoint(second)


def test_the_second_sets_judged_copies_are_the_well_covered_ones() -> None:
    """The judged copies are fixed by the coverage counts, which hold no call."""
    rows = [line.split("\t") for line in (DATA / "bam-check.coverage.tsv").read_text().splitlines()]
    well = {row[0] for row in rows[1:] if "-t" in row[0] and row[4] == "yes"}
    assert well == set((DATA / "bam-check.thin-well.samples").read_text().split())
    assert len(well) == 476
    assert "476 copies are judged and 424 are in no run" in (REPO / "METHOD_LOG.md").read_text()


def test_the_second_sets_floor_is_declared_for_three_reads_alone() -> None:
    """Entry 8 judges 3 reads; 1 and 2 are reported and have no criterion."""
    assert [criterion for _, criterion in _criteria(("bam-check",))] == [
        {
            "measure": "conflicts",
            "compare": "config-vs-config",
            "a": "check-d3",
            "b": "check-d10",
            "rule": "not-worse",
            "guard": ["no-call"],
        },
        {
            "measure": "no-call",
            "compare": "config-vs-config",
            "a": "check-d3-thin-well",
            "b": "check-d10-thin-well",
            "rule": "not-worse",
        },
    ]


def test_the_count_against_the_full_file_has_the_released_depth_to_compare_with() -> None:
    """Limit 4 of entry 8 compares 3 reads with 10 on `check-thin-vs-full`, so both pairs
    must be scored."""
    truths = tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
    pairs = {t["id"]: {tuple(p) for p in t.get("config_pairs", [])} for t in truths}
    assert {("check-d10-thin-well", "check-d10"), ("check-d3-thin-well", "check-d10")} <= pairs[
        "check-thin-vs-full"
    ]
    assert ("check-d3", "check-d10") in pairs["check-depth-vs-released"]
