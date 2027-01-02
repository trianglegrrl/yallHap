"""The `pairs` analysis as harness/bench.toml and harness/truth.toml declare it."""

from __future__ import annotations

import hashlib
import tomllib
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "harness"
DATA = HARNESS / "data"

if not (HARNESS / "bench.toml").is_file():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

# The checksums recorded with the four prepared files in the project's private storage.
BUCKET = {
    "pairs.g38.vcf.gz": "230a5d9025c66f01fefd19bde311b21ea925b3b78e54148e854c7ab9be68378e",
    "pairs.g38.vcf.gz.tbi": "e3b325f2b61c790d78c1137ac7fe73ae4e15b93b362f382ad7309d6e69be85c8",
    "pairs.haplogrouper.g38.vcf.gz": (
        "e98f8853b19f82a6a2c225de28449f1130446a37f4292486908c9ec3787677fa"
    ),
    "pairs.phase3-sites.g37.vcf.gz": (
        "b8e1bbb2cce2563210c9ac53d60c42041392bb5d3095c841a79c5cc14f07257e"
    ),
    "pairs.phase3-sites.g37.vcf.gz.tbi": (
        "31d21ae24c5c54583001850a5326142c7a13296d07c1a78761fac19f350cb373"
    ),
    "pairs.yleaf.g38.vcf.gz": "8af8b877d3a86089ae70c505051ae627badb3df7414cbbcdf138c96b21a37738",
}
INPUT_FILES = {
    "pairs-g38": ["pairs.g38.vcf.gz", "pairs.g38.vcf.gz.tbi"],
    "pairs-phase3-sites-g37": [
        "pairs.phase3-sites.g37.vcf.gz",
        "pairs.phase3-sites.g37.vcf.gz.tbi",
    ],
    "pairs-haplogrouper-g38": ["pairs.haplogrouper.g38.vcf.gz"],
    "pairs-yleaf-g38": ["pairs.yleaf.g38.vcf.gz"],
}
CONFIGS = {
    "pairs-yallhap-heuristic": ("yallhap-pairs", "pairs-g38", "yfull-14.06.0"),
    "pairs-yallhap-bayesian": ("yallhap-pairs", "pairs-g38", "yfull-14.06.0"),
    "pairs-yhaplo": ("yhaplo-pairs", "pairs-phase3-sites-g37", "yhaplo-isogg-2016"),
    "pairs-haplogrouper": (
        "haplogrouper-pairs",
        "pairs-haplogrouper-g38",
        "haplogrouper-isogg-2019",
    ),
    "pairs-yleaf": ("yleaf", "pairs-yleaf-g38", "yleaf-4.1.9-tree"),
}
SAME_ARTEFACT = {
    "yallhap-pairs": "yallhap",
    "yhaplo-pairs": "yhaplo",
    "haplogrouper-pairs": "haplogrouper",
}


def _bench() -> dict[str, Any]:
    return tomllib.loads((HARNESS / "bench.toml").read_text())


def _by_id(kind: str) -> dict[str, dict[str, Any]]:
    return {item["id"]: item for item in _bench()[kind]}


def _manifest(path: Path) -> dict[str, str]:
    lines = path.read_text().splitlines()
    return {name: digest for digest, name in (line.split("  ") for line in lines)}


def _placeholders(value: object, where: str) -> list[str]:
    if isinstance(value, str):
        return [where] if value == "" or value.startswith("TODO") else []
    if isinstance(value, dict):
        return [w for k, v in value.items() for w in _placeholders(v, f"{where}.{k}")]
    if isinstance(value, list):
        return [w for i, v in enumerate(value) for w in _placeholders(v, f"{where}[{i}]")]
    return []


# --- the pass mark ----------------------------------------------------------------------


def test_the_pass_mark_is_conflicts_of_each_engine_against_each_other_tool() -> None:
    """The owner's decision: lineage conflicts only, no more pairs without a call, no test."""
    criteria = _bench()["analysis"]["pairs"]["criterion"]
    for criterion in criteria:
        assert {k: v for k, v in criterion.items() if k not in ("a", "b")} == {
            "measure": "pair-conflicts",
            "compare": "config-vs-config",
            "rule": "not-worse",
            "guard": ["no-call"],
        }
    assert [(c["a"], c["b"]) for c in criteria] == [
        (f"pairs-yallhap-{engine}", f"pairs-{tool}")
        for engine in ("heuristic", "bayesian")
        for tool in ("yhaplo", "haplogrouper", "yleaf")
    ]


def test_pairs_scores_on_the_yfull_tree_alone() -> None:
    analysis = _bench()["analysis"]["pairs"]
    assert analysis["scoring_trees"] == ["yfull-14.06.0"]
    assert _by_id("tree")["yfull-14.06.0"]["mapping"] == "harness.mapping:yfull"


# --- configurations ---------------------------------------------------------------------


def test_the_five_configurations_of_the_preprints_test() -> None:
    configs = {c["id"]: c for c in _bench()["config"] if "pairs" in c["analysis"]}
    assert {name: (c["tool"], c["input"], c["tree"]) for name, c in configs.items()} == CONFIGS
    for name, config in configs.items():
        assert config["analysis"] == ["pairs"], name
        assert config["primary"] is True, name
        assert config["repetitions"] == 2, name


def test_the_two_engines_differ_in_the_engine_alone() -> None:
    configs = _by_id("config")
    heuristic, bayesian = (configs[f"pairs-yallhap-{e}"] for e in ("heuristic", "bayesian"))
    assert heuristic["values"] == {"engine": "heuristic"}
    assert bayesian["values"] == {"engine": "bayesian"}
    ignore = ("id", "values", "variant")
    assert {k: v for k, v in heuristic.items() if k not in ignore} == {
        k: v for k, v in bayesian.items() if k not in ignore
    }


def test_the_threads_are_the_preprints() -> None:
    """run_yallhap23b.py had 22 workers and Yleaf -t 40; the other two take no option."""
    configs = _by_id("config")
    assert {name: configs[name]["threads"] for name in CONFIGS} == {
        "pairs-yallhap-heuristic": 22,
        "pairs-yallhap-bayesian": 22,
        "pairs-yhaplo": 1,
        "pairs-haplogrouper": 1,
        "pairs-yleaf": 40,
    }


def test_each_input_is_for_the_tool_that_reads_it() -> None:
    inputs = _by_id("input")
    for tool, name, _ in CONFIGS.values():
        assert inputs[name]["tools"] == [tool]
        assert inputs[name]["dataset"] == "pairs"
        assert inputs[name]["made_by"] == "as published"


# --- tools ------------------------------------------------------------------------------


def test_a_tool_declared_again_has_the_artefact_of_the_first_entry() -> None:
    tools = _by_id("tool")
    for again, first in SAME_ARTEFACT.items():
        assert tools[again]["artefact"] == tools[first]["artefact"], again
        assert tools[again]["version"] == tools[first]["version"], again
        assert tools[again]["prepare"] == tools[first]["prepare"], again


def test_yallhap_stays_the_one_subject() -> None:
    subjects = [t["id"] for t in _bench()["tool"] if t.get("subject")]
    assert subjects == ["yallhap"]


def test_one_file_has_one_checksum_wherever_it_is_declared() -> None:
    seen: dict[str, set[str]] = {}
    for tool in _bench()["tool"]:
        for item in (tool.get("artefact", {}), *tool.get("resources", [])):
            if "sha256" in item and not item["sha256"].startswith("TODO"):
                seen.setdefault(item["path"], set()).add(item["sha256"])
    assert {path: found for path, found in seen.items() if len(found) != 1} == {}


def test_each_wrapper_is_the_program_the_tool_runs() -> None:
    tools = _by_id("tool")
    wrappers = {
        "yallhap-pairs": "yallhap_vcf38_batch.sh",
        "yhaplo-pairs": "yhaplo_placed.sh",
        "haplogrouper-pairs": "haplogrouper_placed.sh",
        "yleaf": "yleaf_placed.sh",
    }
    for name, script in wrappers.items():
        tool = tools[name]
        assert tool["wrapper"] == f"harness/wrappers/{script}"
        assert tool["run"][:2] == ["bash", tool["wrapper"]]
        assert (REPO / tool["wrapper"]).is_file()


def test_the_placement_and_what_it_reads_are_protocol_files() -> None:
    """A change to the placement, the sample list or an install script breaks the lock."""
    listed = set(_bench()["analysis"]["pairs"]["protocol_files"])
    tools = _by_id("tool")
    for name in ("yhaplo-pairs", "haplogrouper-pairs", "yleaf"):
        named = {word for word in tools[name]["run"] if word.startswith("harness/")}
        assert named - {tools[name]["wrapper"]} == {
            "harness/place_calls.py",
            "harness/data/pairs.samples",
        }
        assert named - {tools[name]["wrapper"]} <= listed
    for name in ("yallhap-pairs", "yhaplo-pairs", "haplogrouper-pairs", "yleaf"):
        assert tools[name]["prepare"][1] in listed, name
    assert {"scripts/make_pairs.py", "harness/data/1kGP.3202_samples.pedigree_info.txt"} <= listed
    for path in listed:
        assert (REPO / path).is_file(), path


def test_the_placed_tools_give_a_directory_and_yallhap_a_file() -> None:
    tools = _by_id("tool")
    assert tools["yallhap-pairs"]["output"] == "file"
    for name in ("yhaplo-pairs", "haplogrouper-pairs", "yleaf"):
        assert tools[name]["output"] == "directory"


def test_yhaplos_snp_list_is_pinned_in_its_command() -> None:
    """The list yhaplo writes beside its calls, as the placement was checked with it."""
    run = _by_id("tool")["yhaplo-pairs"]["run"]
    assert run[-1] == "0c51fb78439cd21e719c7869927ff30399f22950fbe7f7653fef294b42b2ef2a"


def test_haplogroupers_b38_loci_file_is_the_one_of_its_manifest() -> None:
    resources = {r["id"]: r for r in _by_id("tool")["haplogrouper-pairs"]["resources"]}
    manifest = _manifest(DATA / "haplogrouper-c971dbb.sha256")
    for name in ("isogg2019-tree", "isogg2019-loci-b37", "isogg2019-loci-b38"):
        path = resources[name]["path"].removeprefix("harness/artefacts/haploGrouper/")
        assert manifest[path] == resources[name]["sha256"], name


def test_yleaf_is_pinned_to_the_preprints_version() -> None:
    tool = _by_id("tool")["yleaf"]
    assert tool["version"] == "4.1.9"
    assert tool["prepare"][-1] == "4.1.9"
    assert tool["prepare"][4:6] == ["{resource:hg38-chrY}", "{resource:hg38-whole}"]
    assert tool["prepare_network"] is True


def test_nothing_of_pairs_is_a_placeholder() -> None:
    """Every checksum, licence and settings source of `pairs` was read or hashed."""
    bench = _bench()
    found = []
    for kind in ("tool", "tree", "dataset", "input", "config"):
        for item in bench[kind]:
            # `modern` has its own test in tests/test_harness_modern_declared.py
            if "modern" not in item["id"]:
                found += _placeholders(item, f"{kind} {item['id']}")
    found += _placeholders(bench["analysis"]["pairs"], "analysis pairs")
    assert found == []


# --- data -------------------------------------------------------------------------------


def test_the_manifests_are_the_buckets_checksums() -> None:
    whole = _manifest(DATA / "pairs.sha256")
    assert whole == {f"public/pairs/{name}": digest for name, digest in BUCKET.items()}
    inputs = _by_id("input")
    for name, files in INPUT_FILES.items():
        found = _manifest(REPO / inputs[name]["manifest"])
        assert found == {f"public/pairs/{file}": BUCKET[file] for file in files}, name


def test_each_command_names_a_file_of_its_inputs_manifest() -> None:
    """`{input}` is the one file of a manifest, or the folder of one that lists two."""
    tools, inputs = _by_id("tool"), _by_id("input")
    for tool, name, _ in CONFIGS.values():
        words = [word for word in tools[tool]["run"] if word.startswith("{input}")]
        assert len(words) == 1
        files = list(_manifest(REPO / inputs[name]["manifest"]))
        if len(files) == 1:
            assert words == ["{input}"]
        else:
            assert words[0].removeprefix("{input}/") in files
            assert words[0].endswith(".vcf.gz")


def test_the_dataset_names_the_lists_and_how_the_files_were_made() -> None:
    dataset = _by_id("dataset")["pairs"]
    assert dataset["public"] is True
    assert dataset["samples"] == "harness/data/pairs.samples"
    assert dataset["pairs"] == "harness/data/pairs.pairs.tsv"
    made = " ".join(dataset["made_by"])
    for script in ("stage.sh", "prep.py", "fix_ad.py", "run_ab.sh", "fill_ad.py", "run_hg.sh"):
        assert script in made, script
    assert "lift_vcf_grch37.py" in made


def test_no_genotype_file_of_the_pairs_is_in_the_repository() -> None:
    assert [p.name for p in REPO.rglob("pairs*.vcf.gz*") if ".git" not in p.parts] == []


def test_the_pedigree_is_the_published_file() -> None:
    digest = hashlib.sha256((DATA / "1kGP.3202_samples.pedigree_info.txt").read_bytes())
    assert digest.hexdigest() == "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9"


# --- the truth --------------------------------------------------------------------------


def _truth() -> dict[str, Any]:
    truths = tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
    return next(t for t in truths if t["id"] == "father-son")


def test_the_truth_is_the_pedigrees_pairs() -> None:
    truth = _truth()
    assert truth["kind"] == "pair-consistency"
    assert truth["dataset"] == "pairs"
    assert truth["pairs"] == _by_id("dataset")["pairs"]["pairs"]
    assert "labels" not in truth


def test_the_truth_says_what_it_cannot_show() -> None:
    cannot = _truth()["cannot_show"]
    for words in (
        "That either call is right",
        "same wrong call",
        "stops high",
        "prompted two of yallHap 2.3's settings",
        "One father is in two pairs",
        "known before this was declared",
    ):
        assert words in cannot, words


def test_the_truth_says_what_the_two_calls_share() -> None:
    shares = _truth()["shares"]
    assert set(shares) == {"reference_data", "conventions", "code", "people"}
    assert all(shares.values())
    assert "harness/place_calls.py" in " ".join(shares["conventions"])
