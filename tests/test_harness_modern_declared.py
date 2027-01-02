"""The `modern` analysis as harness/bench.toml and harness/truth.toml declare it."""

from __future__ import annotations

import re
import tomllib
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "harness"
DATA = HARNESS / "data"

if not (HARNESS / "bench.toml").is_file():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

SETS = ("phase3", "g1kg", "hgdp")
ENGINES = ("heuristic", "bayesian")
TOOLS = ("yallhap-modern", "yhaplo-modern", "haplogrouper-modern", "yleaf-modern")
PUBLISHED = "public/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz"

# config -> (tool, input, tree, values, threads)
YFULL, ISOGG16, ISOGG19, YLEAF = (
    "yfull-14.06.0",
    "yhaplo-isogg-2016",
    "haplogrouper-isogg-2019",
    "yleaf-4.1.9-tree",
)


def _expected_configs() -> dict[str, tuple[str, str, str, dict[str, str], int]]:
    found: dict[str, tuple[str, str, str, dict[str, str], int]] = {}
    for name in SETS:
        old = name == "phase3"
        indexed = "modern-phase3-indexed" if old else f"modern-{name}-g38"
        vcf = PUBLISHED if old else f"public/modern/{name}.g38.vcf.gz"
        for engine in ENGINES:
            values = {"engine": engine, "build": "grch37" if old else "grch38", "vcf": vcf}
            found[f"modern-{name}-yallhap-{engine}"] = (
                "yallhap-modern",
                indexed,
                YFULL,
                values,
                22,
            )
        sites = "modern-phase3-indexed" if old else f"modern-{name}-phase3-sites-g37"
        lifted = PUBLISHED if old else f"public/modern/{name}.phase3-sites.g37.vcf.gz"
        found[f"modern-{name}-yhaplo"] = (
            "yhaplo-modern",
            sites,
            ISOGG16,
            {"set": name, "vcf": lifted},
            1,
        )
        found[f"modern-{name}-haplogrouper"] = (
            "haplogrouper-modern",
            f"modern-{name}-haplogrouper-{'g37' if old else 'g38'}",
            ISOGG19,
            {"set": name, "build": "b37" if old else "b38"},
            1,
        )
        found[f"modern-{name}-yleaf"] = (
            "yleaf-modern",
            "modern-phase3-chrY" if old else f"modern-{name}-yleaf-g38",
            YLEAF,
            {"set": name, "build": "hg19" if old else "hg38", "inference": "inferred"},
            40 if name == "hgdp" else 20,
        )
    found["modern-phase3-yleaf-noref"] = (
        "yleaf-modern",
        "modern-phase3-chrY",
        YLEAF,
        {"set": "phase3", "build": "hg19", "inference": "not-inferred"},
        20,
    )
    return found


CONFIGS = _expected_configs()
# the tools a yallHap engine is judged against on the labels of each set, and never yhaplo
RIVALS = {
    "phase3": ("haplogrouper", "yleaf", "yleaf-noref"),
    "g1kg": ("haplogrouper", "yleaf"),
    "hgdp": ("haplogrouper", "yleaf"),
}
DEPTH_PAIRS = [
    ["modern-phase3-yallhap-heuristic", "modern-g1kg-yallhap-heuristic"],
    ["modern-phase3-yallhap-bayesian", "modern-g1kg-yallhap-bayesian"],
    ["modern-phase3-yhaplo", "modern-g1kg-yhaplo"],
    ["modern-phase3-haplogrouper", "modern-g1kg-haplogrouper"],
    ["modern-phase3-yleaf-noref", "modern-g1kg-yleaf"],
    ["modern-phase3-yleaf", "modern-g1kg-yleaf"],
]
SAME_ARTEFACT = {
    "yallhap-modern": "yallhap",
    "yhaplo-modern": "yhaplo",
    "haplogrouper-modern": "haplogrouper",
    "yleaf-modern": "yleaf",
}
WRAPPERS = {
    "yallhap-modern": "yallhap_vcf_batch.sh",
    "yhaplo-modern": "yhaplo_placed.sh",
    "haplogrouper-modern": "haplogrouper_placed_build.sh",
    "yleaf-modern": "yleaf_placed_build.sh",
}


def _bench() -> dict[str, Any]:
    return tomllib.loads((HARNESS / "bench.toml").read_text())


def _by_id(kind: str) -> dict[str, dict[str, Any]]:
    return {item["id"]: item for item in _bench()[kind]}


def _truths() -> dict[str, dict[str, Any]]:
    truths = tomllib.loads((HARNESS / "truth.toml").read_text())["truth"]
    return {truth["id"]: truth for truth in truths if truth["id"].startswith("modern-")}


def _manifest_text(manifest: str) -> str:
    """The lines of a manifest, or the words that stand for one not written yet."""
    return manifest if manifest.startswith("TODO") else (REPO / manifest).read_text()


def _placeholders(value: object, where: str) -> list[str]:
    if isinstance(value, str):
        return [where] if value == "" or value.startswith("TODO") else []
    if isinstance(value, dict):
        return [w for k, v in value.items() for w in _placeholders(v, f"{where}.{k}")]
    if isinstance(value, list):
        return [w for i, v in enumerate(value) for w in _placeholders(v, f"{where}[{i}]")]
    return []


def _of_modern() -> list[tuple[str, dict[str, Any]]]:
    """(where, item) for everything declared for `modern`."""
    bench = _bench()
    found = [("analysis modern", bench["analysis"]["modern"])]
    for kind in ("tool", "tree", "dataset", "input", "config"):
        found += [(f"{kind} {item['id']}", item) for item in bench[kind] if "modern" in item["id"]]
    return found


# --- the pass mark ----------------------------------------------------------------------


def _criteria() -> list[dict[str, Any]]:
    return list(_bench()["analysis"]["modern"]["criterion"])


def test_every_criterion_on_lineages_is_a_tested_comparison_of_two_named_configs() -> None:
    """The owner's form: not on another lineage significantly more often, by an exact
    McNemar test at 0.05. No guard: a guard would take the same test (see below)."""
    tested = [c for c in _criteria() if c["measure"] != "no-call"]
    assert len(tested) == 18
    for criterion in tested:
        assert {k: v for k, v in criterion.items() if k not in ("a", "b", "measure")} == {
            "compare": "config-vs-config",
            "rule": "not-worse",
            "test": "mcnemar-exact",
            "alpha": 0.05,
        }
        assert criterion["measure"] in ("conflicts", "pair-conflicts")


def test_no_more_men_without_a_call_is_judged_by_the_counts() -> None:
    """`hk` gives a guard its criterion's test, and an exact McNemar test at 0.05 lets up
    to five more men without a call pass. So the no-call half of the pass mark is a
    criterion of its own with no test, for each pair the criteria on the labels name."""
    counted = [c for c in _criteria() if c["measure"] == "no-call"]
    for criterion in counted:
        assert {k: v for k, v in criterion.items() if k not in ("a", "b", "measure")} == {
            "compare": "config-vs-config",
            "rule": "not-worse",
        }
    on_labels = [(c["a"], c["b"]) for c in _criteria() if c["measure"] == "conflicts"]
    assert [(c["a"], c["b"]) for c in counted] == on_labels
    assert not any("guard" in c for c in _criteria())


def test_on_the_labels_each_engine_is_set_against_haplogrouper_and_yleaf() -> None:
    found = [(c["a"], c["b"]) for c in _criteria() if c["measure"] == "conflicts"]
    assert found == [
        (f"modern-{name}-yallhap-{engine}", f"modern-{name}-{rival}")
        for name in SETS
        for engine in ENGINES
        for rival in RIVALS[name]
    ]
    assert len(found) == 14


def test_at_two_depths_each_engine_is_set_against_haplogrouper_and_yleaf() -> None:
    """Both sides of a criterion are ~4x configs: a two-depth truth is scored for the
    reduced config of each pair. Yleaf's is the run without reference inference, whose
    pair is with the default run at ~30x."""
    found = [(c["a"], c["b"]) for c in _criteria() if c["measure"] == "pair-conflicts"]
    assert found == [
        (f"modern-phase3-yallhap-{engine}", f"modern-phase3-{rival}")
        for engine in ENGINES
        for rival in ("haplogrouper", "yleaf-noref")
    ]


def test_yhaplo_is_judged_by_no_criterion() -> None:
    """It made the labels of all three sets."""
    named = {name for c in _criteria() for name in (c["a"], c["b"])}
    assert not any("yhaplo" in name for name in named)
    assert {c["a"] for c in _criteria()} == {
        f"modern-{name}-yallhap-{engine}" for name in SETS for engine in ENGINES
    }


def test_no_criterion_reads_the_count_at_the_same_node() -> None:
    measures = {c["measure"] for c in _criteria()}
    assert measures == {"conflicts", "pair-conflicts", "no-call"}


def test_each_criterion_has_a_truth_that_yields_its_measure_for_both_sides() -> None:
    """What `hk bench check` warns of: a comparison that could never be made."""
    inputs = _by_id("input")
    dataset = {name: inputs[CONFIGS[name][1]]["dataset"] for name in CONFIGS}
    truths = _truths()
    reduced = {pair[0] for pair in truths["modern-two-depths"]["config_pairs"]}
    for criterion in _criteria():
        a, b = criterion["a"], criterion["b"]
        if criterion["measure"] == "pair-conflicts":
            assert a in reduced and b in reduced, (a, b)
        else:
            assert dataset[a] == dataset[b]
            assert truths[f"{dataset[a]}-labels"]["dataset"] == dataset[a]


def test_modern_scores_on_the_yfull_tree_alone_with_both_limits() -> None:
    analysis = _bench()["analysis"]["modern"]
    assert analysis["scoring_trees"] == ["yfull-14.06.0"]
    assert analysis["max_no_call"] == 0.05
    assert analysis["canary_conflict_floor"] == 0.5


# --- configurations ---------------------------------------------------------------------


def test_the_sixteen_configurations() -> None:
    configs = {c["id"]: c for c in _bench()["config"] if "modern" in c["analysis"]}
    found = {
        name: (c["tool"], c["input"], c["tree"], c["values"], c["threads"])
        for name, c in configs.items()
    }
    assert found == CONFIGS
    assert len(found) == 16
    for name, config in configs.items():
        assert config["analysis"] == ["modern"], name
        assert config["primary"] is True, name
        assert config["repetitions"] == 2, name
        assert name.startswith("modern-"), name


def test_the_variants_are_the_two_engines_and_yleaf_without_inference() -> None:
    configs = _by_id("config")
    variants = {name: configs[name].get("variant") for name in CONFIGS}
    for name, variant in variants.items():
        if "yallhap" in name:
            assert variant == name.rsplit("-", 1)[1]
        elif name == "modern-phase3-yleaf-noref":
            assert variant == "noref"
        else:
            assert variant is None, name


def test_no_two_primaries_share_a_tool_a_variant_and_an_input() -> None:
    configs = _by_id("config")
    keys = [(configs[n]["tool"], configs[n].get("variant"), configs[n]["input"]) for n in CONFIGS]
    assert len(keys) == len(set(keys))


def test_the_two_engines_differ_in_the_engine_alone() -> None:
    configs = _by_id("config")
    for name in SETS:
        heuristic, bayesian = (configs[f"modern-{name}-yallhap-{e}"] for e in ENGINES)
        ignore = ("id", "values", "variant")
        assert {k: v for k, v in heuristic.items() if k not in ignore} == {
            k: v for k, v in bayesian.items() if k not in ignore
        }
        assert {k: v for k, v in heuristic["values"].items() if k != "engine"} == {
            k: v for k, v in bayesian["values"].items() if k != "engine"
        }


def test_yleafs_two_settings_on_the_phase3_file_differ_in_the_inference_alone() -> None:
    configs = _by_id("config")
    default, off = configs["modern-phase3-yleaf"], configs["modern-phase3-yleaf-noref"]
    ignore = ("id", "values", "variant")
    assert {k: v for k, v in default.items() if k not in ignore} == {
        k: v for k, v in off.items() if k not in ignore
    }
    assert {k for k in default["values"] if default["values"][k] != off["values"][k]} == {
        "inference"
    }


def test_each_value_is_one_the_tools_command_uses_and_the_command_uses_no_other() -> None:
    tools = _by_id("tool")
    templates = re.compile(r"\{([a-z_]+)\}")
    known = {"artefact", "artefact_dir", "tree", "input", "output", "work", "install", "threads"}
    for name, (tool, _input, _tree, values, _threads) in CONFIGS.items():
        used = {word for token in tools[tool]["run"] for word in templates.findall(token)} - known
        assert used == set(values), name


def test_each_input_is_for_the_tools_that_read_it() -> None:
    inputs = _by_id("input")
    readers: dict[str, set[str]] = {}
    for tool, name, _tree, _values, _threads in CONFIGS.values():
        readers.setdefault(name, set()).add(tool)
    modern = {name for name in inputs if name.startswith("modern-")}
    assert modern == set(readers)
    for name, tools in readers.items():
        assert set(inputs[name]["tools"]) == tools, name
        assert inputs[name]["made_by"] == "as published", name
        assert inputs[name]["format"] == "vcf", name
        assert inputs[name]["dataset"] == "-".join(name.split("-")[:2]), name


def test_the_files_a_command_names_fit_its_inputs_manifest() -> None:
    """`{input}` is the one file of a manifest, or the folder of one that lists several:
    yallHap and yhaplo read an indexed file and name it below `{input}`; HaploGrouper and
    Yleaf are given a file alone."""
    tools = _by_id("tool")
    for tool in ("yallhap-modern", "yhaplo-modern"):
        assert [w for w in tools[tool]["run"] if w.startswith("{input}")] == ["{input}/{vcf}"]
    for tool in ("haplogrouper-modern", "yleaf-modern"):
        assert [w for w in tools[tool]["run"] if w.startswith("{input}")] == ["{input}"]
    inputs = _by_id("input")
    published = (DATA / "phase3-chrY.sha256").read_text().split()
    assert inputs["modern-phase3-chrY"]["manifest"] == "harness/data/phase3-chrY.sha256"
    assert published[1] == PUBLISHED and len(published) == 2
    for name, (_tool, source, _tree, values, _threads) in CONFIGS.items():
        listed = _manifest_text(inputs[source]["manifest"])
        if "vcf" in values:
            # the manifest, or what says how to write it, names the file and its index
            assert values["vcf"] in listed and f"{values['vcf']}.tbi" in listed, name
        elif source != "modern-phase3-chrY":
            assert listed.count("public/modern/") == 1, name


# --- tools ------------------------------------------------------------------------------


def test_a_tool_declared_again_has_the_artefact_of_the_first_entry() -> None:
    tools = _by_id("tool")
    for again, first in SAME_ARTEFACT.items():
        assert tools[again]["artefact"] == tools[first]["artefact"], again
        assert tools[again]["version"] == tools[first]["version"], again
        assert tools[again].get("subject", False) is False, again
        assert tools[again]["status"] == "run"
    for again in ("yallhap-modern", "yhaplo-modern", "haplogrouper-modern"):
        assert tools[again]["prepare"] == tools[SAME_ARTEFACT[again]]["prepare"], again
    assert [tool["id"] for tool in _bench()["tool"] if tool.get("subject")] == ["yallhap"]


def test_a_resource_declared_again_is_the_same_file() -> None:
    """The tree, the SNP tables, HaploGrouper's files and Yleaf's package and hg38 files."""
    tools = _by_id("tool")
    known: dict[str, dict[str, str]] = {}
    for name, tool in tools.items():
        if name in TOOLS:
            continue
        for item in tool.get("resources", []):
            known[item["path"]] = item
    added = {"harness/artefacts/hs37d5.chrY.fa", "harness/artefacts/hg19.ucsc.fa"}
    for name in TOOLS:
        for item in tools[name]["resources"]:
            if item["path"] in added:
                assert name == "yleaf-modern"
                continue
            assert item["sha256"] == known[item["path"]]["sha256"], (name, item["id"])


def test_each_wrapper_is_the_program_the_tool_runs() -> None:
    tools = _by_id("tool")
    for name, script in WRAPPERS.items():
        tool = tools[name]
        assert tool["wrapper"] == f"harness/wrappers/{script}"
        assert tool["run"][:2] == ["bash", tool["wrapper"]]
        assert (REPO / tool["wrapper"]).is_file()
        assert tool["parser"] == f"harness.modern_parsers:parse_{name.removesuffix('-modern')}"
    assert tools["yallhap-modern"]["output"] == "file"
    for name in ("yhaplo-modern", "haplogrouper-modern", "yleaf-modern"):
        assert tools[name]["output"] == "directory"


def _filled(tool: dict[str, Any], values: dict[str, str]) -> list[str]:
    words = []
    for word in tool["run"]:
        for key, value in values.items():
            word = word.replace("{" + key + "}", value)
        words.append(word)
    return words


def test_every_repository_file_a_command_names_exists_and_is_a_protocol_file() -> None:
    """`hk` refuses a named repository file that no hash holds, but only a file that
    exists: a path built from a value that names nothing would pass as a plain word."""
    listed = set(_bench()["analysis"]["modern"]["protocol_files"])
    tools = _by_id("tool")
    for name, (tool, _input, _tree, values, _threads) in CONFIGS.items():
        named = [w for w in _filled(tools[tool], values) if w.startswith(("harness/", "scripts/"))]
        assert tools[tool]["wrapper"] in named
        for path in named:
            assert (REPO / path).is_file(), (name, path)
            assert path == tools[tool]["wrapper"] or path in listed, (name, path)
        if tool != "yallhap-modern":
            assert f"harness/data/modern-{values['set']}.samples" in named, name
            assert "harness/place_calls.py" in named, name
    for tool in TOOLS:
        assert tools[tool]["prepare"][1] in listed, tool
    assert "scripts/make_modern.py" in listed
    for path in listed:
        assert (REPO / path).is_file(), path


def test_the_sample_list_a_command_names_is_the_one_of_the_configs_dataset() -> None:
    inputs, datasets = _by_id("input"), _by_id("dataset")
    for name, (_tool, source, _tree, values, _threads) in CONFIGS.items():
        dataset = datasets[inputs[source]["dataset"]]
        assert dataset["id"] == f"modern-{name.split('-')[1]}"
        if "set" in values:
            assert dataset["samples"] == f"harness/data/modern-{values['set']}.samples", name


def test_yhaplos_snp_list_is_pinned_in_its_command_as_for_the_pairs() -> None:
    tools = _by_id("tool")
    assert tools["yhaplo-modern"]["run"][-1] == tools["yhaplo-pairs"]["run"][-1]
    assert len(tools["yhaplo-modern"]["run"][-1]) == 64


def test_yleaf_is_installed_with_the_references_of_both_builds() -> None:
    tool = _by_id("tool")["yleaf-modern"]
    assert tool["prepare"][:2] == ["bash", "harness/wrappers/install_yleaf_builds.sh"]
    assert tool["prepare"][2:] == [
        "{resource:micromamba}",
        "{artefact}",
        "{resource:hg19-chrY}",
        "{resource:hg19-whole}",
        "{resource:hg38-chrY}",
        "{resource:hg38-whole}",
        "{install}",
        "4.1.9",
    ]
    assert tool["prepare_network"] is True
    assert [r["id"] for r in tool["resources"]][2:4] == ["hg19-chrY", "hg19-whole"]


def test_the_builds_and_the_inference_are_words_the_wrappers_accept() -> None:
    for name, (tool, _input, _tree, values, _threads) in CONFIGS.items():
        old = "-phase3-" in name
        if tool == "yallhap-modern":
            assert values["build"] == ("grch37" if old else "grch38")
        elif tool == "haplogrouper-modern":
            assert values["build"] == ("b37" if old else "b38")
        elif tool == "yleaf-modern":
            assert values["build"] == ("hg19" if old else "hg38")
            assert values["inference"] in ("inferred", "not-inferred")


# --- data -------------------------------------------------------------------------------


def test_each_dataset_names_its_men_and_is_public() -> None:
    datasets = _by_id("dataset")
    for name in SETS:
        dataset = datasets[f"modern-{name}"]
        assert dataset["public"] is True
        assert dataset["samples"] == f"harness/data/modern-{name}.samples"
        assert (REPO / dataset["samples"]).is_file()
    assert datasets["modern-phase3"]["manifest"] == "harness/data/phase3-chrY.sha256"
    assert datasets["modern-phase3"]["pairs"] == "harness/data/modern-two-depths.pairs.tsv"
    for name in ("g1kg", "hgdp"):
        made = " ".join(datasets[f"modern-{name}"]["made_by"])
        for script in ("stage.sh", "prep.py", "fix_ad.py", "run_ab.sh", "fill_ad.py", "run_hg.sh"):
            assert script in made, (name, script)
        assert "lift_vcf_grch37.py" in made


def test_no_genotype_file_of_modern_is_in_the_repository() -> None:
    found = [p.name for p in HARNESS.rglob("*.vcf.gz*") if "public" not in p.parts]
    assert found == []


def test_no_storage_address_is_written_down() -> None:
    """The prepared files are in the project's private storage, which is not named."""
    for path in (HARNESS / "bench.toml", HARNESS / "truth.toml", REPO / "scripts/make_modern.py"):
        assert "gs://" not in path.read_text(), path.name
    for path in (HARNESS / "wrappers").glob("*_build*.sh"):
        assert "gs://" not in path.read_text(), path.name


def test_nothing_of_modern_is_a_placeholder() -> None:
    """Every checksum and manifest of `modern` was hashed: `hk lock add` refuses one."""
    found = [w for where, item in _of_modern() for w in _placeholders(item, where)]
    assert found == []


def test_yleaf_has_both_hg19_files_by_checksum() -> None:
    for item in _by_id("tool")["yleaf-modern"]["resources"][2:4]:
        digest = item["sha256"]
        assert len(digest) == 64 and set(digest) <= set("0123456789abcdef"), item["id"]


# --- the truths -------------------------------------------------------------------------


def test_the_labels_of_each_set_are_a_tool_made_truth_on_its_dataset() -> None:
    truths = _truths()
    assert set(truths) == {*(f"modern-{name}-labels" for name in SETS), "modern-two-depths"}
    for name in SETS:
        truth = truths[f"modern-{name}-labels"]
        assert truth["kind"] == "tool-made"
        assert truth["dataset"] == f"modern-{name}"
        assert truth["labels"] == f"harness/data/modern-{name}.labels.tsv"
        assert "yhaplo" in truth["labels_made_by"]
        assert "LabelResolver" in truth["cannot_show"]
        assert "concordance with yhaplo" in truth["cannot_show"]
        assert any("yhaplo" in words for words in truth["shares"]["code"])


def test_the_hgdp_labels_say_the_project_made_them_with_yhaplo() -> None:
    truth = _truths()["modern-hgdp-labels"]
    assert "by this project" in truth["labels_made_by"]
    assert "same genotypes" in truth["labels_made_by"]
    assert "circular" in truth["cannot_show"]


def test_the_gnomad_labels_say_the_filter_was_chosen_and_checked_on_these_men() -> None:
    truths = _truths()
    assert "922" in truths["modern-g1kg-labels"]["cannot_show"]
    for name in ("g1kg", "hgdp"):
        assert "no independent test" in truths[f"modern-{name}-labels"]["cannot_show"], name


def test_the_two_depth_truth_pairs_each_tools_shallow_run_with_its_deep_run() -> None:
    truth = _truths()["modern-two-depths"]
    assert truth["kind"] == "self-consistency"
    assert truth["pairs"] == "harness/data/modern-two-depths.pairs.tsv"
    assert truth["dataset"] == "modern-phase3"
    assert truth["config_pairs"] == DEPTH_PAIRS
    configs = _by_id("config")
    for reduced, full in truth["config_pairs"]:
        assert configs[reduced]["tool"] == configs[full]["tool"]
        assert "-phase3-" in reduced and "-g1kg-" in full
    reduced = [pair[0] for pair in truth["config_pairs"]]
    assert len(reduced) == len(set(reduced))


def test_the_two_depth_truth_says_what_it_cannot_show() -> None:
    cannot = _truths()["modern-two-depths"]["cannot_show"]
    for words in (
        "Whether either call is right",
        "same wrong call",
        "stops high",
        "not a conflict",
    ):
        assert words in cannot, words


def test_every_truth_says_what_its_two_sides_share() -> None:
    for name, truth in _truths().items():
        assert set(truth["shares"]) <= {"reference_data", "conventions", "code", "people"}, name
        assert truth["shares"]["reference_data"] and truth["shares"]["code"], name
        assert all(truth["shares"].values()), name
        assert "harness/place_calls.py" in " ".join(truth["shares"]["conventions"]), name


def test_the_method_log_names_the_truths_of_modern() -> None:
    log = (REPO / "METHOD_LOG.md").read_text().splitlines()
    named = [line.removeprefix("**Truth:**") for line in log if line.startswith("**Truth:**")]
    assert set(_truths()) <= {name.strip() for line in named for name in line.split(",")}
