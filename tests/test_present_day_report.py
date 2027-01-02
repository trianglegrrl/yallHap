"""
The figures on docs/validation/present_day.md equal the export of the `modern` analysis.

The page is written by hand from results/present_day/modern/, what `hk bench export` wrote
for the scored run. Every table row on it is compared with the export row it names, for
both repetitions, and the counts quoted in sentences are compared with their source.
"""

from __future__ import annotations

import csv
import json
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
EXPORT = REPO / "results" / "present_day" / "modern"
PAGE = REPO / "docs" / "validation" / "present_day.md"
HARNESS = REPO / "harness"
if not (EXPORT.is_dir() and PAGE.is_file()):
    pytest.skip("no results/present_day or no page", allow_module_level=True)
# The sdist carries results/ and docs/ but not harness/ (MANIFEST.in).
needs_harness = pytest.mark.skipif(not HARNESS.is_dir(), reason="no harness/ (the sdist)")

SETS = {"phase3": "1201", "g1kg": "1199", "hgdp": "543"}
TOOLS = ("yallhap-heuristic", "yallhap-bayesian", "yhaplo", "haplogrouper", "yleaf")
CONFIGS = (
    *(f"modern-phase3-{tool}" for tool in TOOLS),
    "modern-phase3-yleaf-noref",
    *(f"modern-g1kg-{tool}" for tool in TOOLS),
    *(f"modern-hgdp-{tool}" for tool in TOOLS),
)
# The six pairs of the two-depth truth: the configuration at about 4x, then at about 30x.
PAIRS = (
    ("modern-phase3-yallhap-heuristic", "modern-g1kg-yallhap-heuristic"),
    ("modern-phase3-yallhap-bayesian", "modern-g1kg-yallhap-bayesian"),
    ("modern-phase3-yhaplo", "modern-g1kg-yhaplo"),
    ("modern-phase3-haplogrouper", "modern-g1kg-haplogrouper"),
    ("modern-phase3-yleaf-noref", "modern-g1kg-yleaf"),
    ("modern-phase3-yleaf", "modern-g1kg-yleaf"),
)
LABEL_COUNTS = {
    "Men": "n",
    "At label": "exact",
    "Below": "deeper",
    "Above": "shallower",
    "Other lineage": "conflict",
    "No call": "no_call",
    "Unplaceable": "unplaceable",
}
DEPTH_COUNTS = {
    "Men": "n",
    "Same": "same",
    "Above": "above",
    "Below": "below",
    "Conflict": "conflict",
    "No call": "no_call",
    "Unplaceable": "unplaceable",
}
TESTED = tuple(str(number) for number in range(1, 19))
COUNTED = tuple(str(number) for number in range(19, 33))
# The fewest men two configurations can disagree about for an exact two-sided McNemar
# test to give p below 0.05: all six one way give 2 / 2**6.
FEWEST_FOR_P_BELOW_ALPHA = 6


def _table(name: str) -> list[dict[str, str]]:
    with open(EXPORT / name, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _export() -> dict:
    return json.loads((EXPORT / "export.json").read_text(encoding="utf-8"))


def _text() -> str:
    return " ".join(PAGE.read_text(encoding="utf-8").split())


def _page_rows(second_column: str) -> list[dict[str, str]]:
    """The rows of the page's table whose second column is headed `second_column`."""
    rows, header = [], None
    for line in PAGE.read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            header = None
            continue
        cells = [cell.strip().strip("`") for cell in line.strip("|").split("|")]
        if header is None:
            header = cells
        elif not set(cells[0]) <= {"-"} and header[1] == second_column:
            rows.append(dict(zip(header, cells, strict=True)))
    return rows


def _number(cell: str) -> str:
    return cell.replace(",", "")


def _accuracy(config: str, column: str, against: str = "") -> str:
    """One column of a configuration's row, the same in both repetitions."""
    rows = [
        row
        for row in _table("accuracy.tsv")
        if row["config"] == config and row["against"] == against
    ]
    assert {row["repetition"] for row in rows} == {"1", "2"}, (config, against)
    values = {row[column] for row in rows}
    assert len(values) == 1, (config, column, values)  # the two repetitions agree
    return values.pop()


def _criteria(numbers: tuple[str, ...]) -> list[dict[str, str]]:
    """The first repetition's rows of these criteria, each equal to the second's."""
    rows = [row for row in _table("criteria.tsv") if row["criterion"] in numbers]
    by_repetition = {
        rep: [
            {key: value for key, value in row.items() if key != "repetition"}
            for row in rows
            if row["repetition"] == rep
        ]
        for rep in ("1", "2")
    }
    assert by_repetition["1"] == by_repetition["2"]
    return by_repetition["1"]


def test_the_export_is_the_scored_run_of_modern_under_its_lock() -> None:
    export = _export()
    assert export["analysis"] == export["lock"] == "modern"
    assert export["results"] == "scored"
    assert export["changed_since_lock"] == []
    assert export["flagged"] == export["excluded"] == export["cannot_read"] == []
    text = _text()
    version = export["harnesskit"]["version"]
    assert f"[harnesskit](https://github.com/trianglegrrl/harnesskit) {version} under" in text
    assert export["started"].startswith("2027-01-02")
    assert "`harness/locks/modern.json`, on 2 January 2027." in text
    rows = _table("accuracy.tsv")
    assert {(row["tree"], row["failed"]) for row in rows} == {("yfull-14.06.0", "0")}
    assert "Every call is compared as a node of YFull 14.06.0." in text
    labelled = {(row["config"], row["repetition"]) for row in rows if not row["against"]}
    assert labelled == {(config, rep) for config in CONFIGS for rep in ("1", "2")}
    assert len(export["isolation"]) == 2 * len(CONFIGS) == 32
    assert all(run["isolated"]["run"] for run in export["isolation"].values())
    assert "It had 32 runs: each of the 16 configurations ran twice, none failed" in text
    assert "two repetitions that ran with no network" in text


def test_every_row_of_the_label_table_equals_the_export_in_both_repetitions() -> None:
    rows = _page_rows("Men")
    rows = [row for row in rows if "At label" in row]
    assert [row["Configuration"] for row in rows] == list(CONFIGS)
    for row in rows:
        config = row["Configuration"]
        for shown, column in LABEL_COUNTS.items():
            assert _number(row[shown]) == _accuracy(config, column), (config, shown)
        assert row["Mean depth"] == f"{float(_accuracy(config, 'detail')):.2f}", config
        placed = sum(int(_number(row[shown])) for shown in list(LABEL_COUNTS)[1:])
        assert placed == int(_number(row["Men"])), config  # the columns are every man
        name = config.removeprefix("modern-").split("-")[0]
        assert _accuracy(config, "n") == SETS[name], config
        assert _accuracy(config, "truth") == f"modern-{name}-labels", config
        assert _accuracy(config, "truth_unplaceable") == "0", config


def test_every_row_of_the_two_depth_table_equals_the_export_in_both_repetitions() -> None:
    rows = _page_rows("At about 30x")
    assert [(row["At about 4x"], row["At about 30x"]) for row in rows] == list(PAIRS)
    exported = {(row["config"], row["against"]) for row in _table("accuracy.tsv") if row["against"]}
    assert exported == set(PAIRS)
    for row in rows:
        pair = (row["At about 4x"], row["At about 30x"])
        assert _accuracy(*pair[:1], "truth", pair[1]) == "modern-two-depths"
        for shown, column in DEPTH_COUNTS.items():
            assert _number(row[shown]) == _accuracy(pair[0], column, pair[1]), (pair, shown)
        counted = sum(int(_number(row[shown])) for shown in list(DEPTH_COUNTS)[1:])
        assert counted == int(_number(row["Men"])) == 1199, pair


def test_the_sentences_about_the_calls_equal_the_export() -> None:
    text = _text()
    yallhap = [config for config in CONFIGS if "yallhap" in config]
    assert len(yallhap) == 6
    for config in yallhap:
        assert _accuracy(config, "conflict") == "1", config
        assert _accuracy(config, "no_call") == "0", config
    assert (
        "Each yallHap engine put one man of each set on another lineage than his label, and "
        "left no man without a call."
    ) in text
    no_call = {config: _accuracy(config, "no_call") for config in CONFIGS}
    assert no_call == {**dict.fromkeys(CONFIGS, "0"), "modern-phase3-yleaf": "13"}
    assert "because Yleaf left 13 of the 1,201 without a call" in text
    unplaceable = {config: _accuracy(config, "unplaceable") for config in CONFIGS}
    assert unplaceable == {
        **dict.fromkeys(CONFIGS, "0"),
        "modern-phase3-yhaplo": "1",
        "modern-g1kg-yhaplo": "2",
    }
    assert "one man for yhaplo on `phase3` and two on `g1kg`" in text
    assert _accuracy("modern-hgdp-yhaplo", "exact") == _accuracy("modern-hgdp-yhaplo", "n")
    assert "it is at the label for 543 of 543 HGDP men" in text
    assert _accuracy("modern-hgdp-yleaf", "conflict") == "0"
    assert _accuracy("modern-hgdp-haplogrouper", "conflict") == "1"
    assert (
        "On the HGDP men Yleaf put no man on another lineage than his label. Each yallHap "
        "engine put one, and so did HaploGrouper."
    ) in text
    assert _accuracy("modern-g1kg-yhaplo", "conflict") == "0"
    assert _accuracy("modern-hgdp-yhaplo", "conflict") == "0"
    assert "yhaplo put no man on another lineage than his label in `g1kg` or in `hgdp`" in text


def test_the_sentences_about_the_two_depths_equal_the_export() -> None:
    text = _text()
    conflicts = {pair: _accuracy(pair[0], "conflict", pair[1]) for pair in PAIRS}
    assert list(conflicts.values()) == ["0", "1", "1", "2", "3", "42"]
    assert "The heuristic engine put no man on two lineages and the Bayesian engine put one" in text
    assert "the Bayesian engine put one man on two lineages, as yhaplo did" in text
    assert "Only the heuristic engine put none." in text
    same = [_accuracy(pair[0], "same", pair[1]) for pair in PAIRS[:4]]
    assert same == ["936", "977", "1154", "1067"]
    assert "1,154 and 1,067 men against 936 and 977" in text
    assert "For each of the 1,199 men in both 1000 Genomes sets" in text


def test_every_row_of_the_tested_criteria_equals_the_export() -> None:
    shown_rows = _page_rows("yallHap")
    shown_rows = [row for row in shown_rows if "p" in row]
    exported = _criteria(TESTED)
    assert [row["Criterion"] for row in shown_rows] == [row["criterion"] for row in exported]
    assert [row["criterion"] for row in exported] == list(TESTED)
    for shown, source in zip(shown_rows, exported, strict=True):
        number = source["criterion"]
        assert (shown["yallHap"], shown["Other"]) == (source["a"], source["b"]), number
        assert shown["yallHap count"] == source["a_value"], number
        assert shown["Other count"] == source["b_value"], number
        assert shown["yallHap only"] == source["a_only"], number
        assert shown["Other only"] == source["b_only"], number
        assert _number(shown["Men compared"]) == source["both_placed"], number
        assert shown["p"] == f"{float(source['p']):.3g}", number
        assert source["verdict"].startswith(f"not shown worse (p = {shown['p']}, n = "), number
        assert source["met"] == "True", number
        measure = "conflicts" if int(number) <= 14 else "pair-conflicts"
        assert source["measure"] == measure, number
        truth = "modern-two-depths" if int(number) > 14 else source["truth"]
        assert source["truth"] == truth and truth.startswith("modern-"), number
        assert "yallhap" in source["a"] and "yallhap" not in source["b"], number
        assert "yhaplo" not in source["b"], number  # yhaplo is in no criterion


def test_the_sentences_about_the_tested_criteria_equal_the_export() -> None:
    text = _text()
    rows = {row["criterion"]: row for row in _criteria(TESTED)}
    worse = sorted(number for number, row in rows.items() if row["observed_worse"] == "True")
    assert worse == ["12", "14"]
    assert {rows[number]["observed_worse"] for number in TESTED} == {"", "True"}
    for number in worse:
        row = rows[number]
        assert (row["a_value"], row["b_value"], row["a_only"], row["b_only"]) == (
            "1",
            "0",
            "1",
            "0",
        )
        assert row["b"] == "modern-hgdp-yleaf" and float(row["p"]) == 1.0
    assert "In criteria 12 and 14 yallHap was observed worse, by one man" in text
    assert "Yleaf put none (p = 1). The export marks both as observed worse." in text
    below_alpha = sorted(number for number, row in rows.items() if float(row["p"]) < 0.05)
    assert below_alpha == ["2", "5"]
    for number in below_alpha:
        row = rows[number]
        assert row["b"] == "modern-phase3-yleaf"
        assert (row["a_value"], row["b_value"], row["both_placed"]) == ("1", "30", "1188")
    assert "with 30 men on another lineage against yallHap's 1" in text
    assert "These are the only two tests with p below 0.05. They are made on 1,188 men" in text
    for number in ("3", "6"):
        assert (rows[number]["b_value"], rows[number]["p"]) == ("4", "0.375")
    assert "Yleaf has 4 such men (criteria 3 and 6, p = 0.375)" in text
    for number in ("11", "13"):
        row = rows[number]
        assert (row["a_value"], row["b_value"], row["a_only"], row["b_only"]) == (
            "1",
            "1",
            "0",
            "0",
        )
    for number in ("1", "4", "7", "9"):
        assert rows[number]["a_only"] == "0" and "haplogrouper" in rows[number]["b"]
    assert "In criteria 1, 4, 7 and 9 no man is counted by yallHap alone" in text
    assert 'The harness\'s verdict for each of the 18 is "not shown worse".' in text


def test_the_sentence_about_power_equals_the_export() -> None:
    # Six men all one way give 2 / 64, the first such p below 0.05; five give 2 / 32.
    assert 2 / 2**FEWEST_FOR_P_BELOW_ALPHA < 0.05 <= 2 / 2 ** (FEWEST_FOR_P_BELOW_ALPHA - 1)
    disagreed = {
        row["criterion"]: int(row["a_only"]) + int(row["b_only"]) for row in _criteria(TESTED)
    }
    few = [number for number, men in disagreed.items() if men < FEWEST_FOR_P_BELOW_ALPHA]
    assert len(few) == 16 and max(disagreed[number] for number in few) == 5
    assert {number: men for number, men in disagreed.items() if number not in few} == {
        "2": 31,
        "5": 31,
    }
    text = _text()
    assert "disagree about fewer than six men, and 16 of the 18 tests had five or fewer" in text
    assert "Only criteria 2 and 5 had more, with 31." in text


def test_the_no_call_criteria_equal_the_export() -> None:
    exported = _criteria(COUNTED)
    assert {row["measure"] for row in exported} == {"no-call"}
    assert {(row["verdict"], row["met"], row["p"], row["a_value"]) for row in exported} == {
        ("met", "True", "", "0")
    }
    # Each criterion on the Phase 3 file is judged on the labels and on the two depths.
    assert len(exported) == 14 + 6
    both = {row["criterion"] for row in exported if row["truth"] == "modern-two-depths"}
    assert both == {"19", "20", "21", "22", "23", "24"}
    shown_rows = [row for row in _page_rows("yallHap") if "Criteria" in row]
    assert len(shown_rows) == 7
    seen: list[str] = []
    for shown in shown_rows:
        numbers = shown["Criteria"].split(", ")
        seen += numbers
        sources = [row for row in exported if row["criterion"] in numbers]
        name = shown["yallHap"].removeprefix("each engine on ").strip("`")
        assert {row["a"] for row in sources} == {
            f"modern-{name}-yallhap-heuristic",
            f"modern-{name}-yallhap-bayesian",
        }
        assert {row["b"] for row in sources} == {shown["Other"]}
        assert {row["a_value"] for row in sources} == {shown["yallHap count"]}
        assert {row["b_value"] for row in sources} == {shown["Other count"]}  # on each truth
    assert sorted(seen, key=int) == list(COUNTED)
    # The 14 pairs of configurations are those of criteria 1 to 14.
    tested = {(row["a"], row["b"]) for row in _criteria(TESTED) if int(row["criterion"]) <= 14}
    assert {(row["a"], row["b"]) for row in exported} == tested
    text = _text()
    assert "all 14 were met with 0 on its side" in text
    assert "The counts on the two depths equal those on the labels." in text


def test_the_pass_mark_section_equals_the_criteria() -> None:
    export = _export()
    verdicts = {criterion["criterion"]: criterion["verdict"] for criterion in export["criteria"]}
    assert sorted(verdicts) == list(range(1, 33))
    assert all(verdicts[number].startswith("not shown worse") for number in range(1, 19))
    assert all(verdicts[number] == "met" for number in range(19, 33))
    assert {row["met"] for row in _table("criteria.tsv")} == {"True"}
    text = _text()
    assert "Thirty-two criteria were set before the run (entry 11)." in text
    assert "All 32 were met, in both repetitions." in text
    assert "### Eighteen criteria with a test" in PAGE.read_text(encoding="utf-8")
    assert "### Fourteen criteria on men without a call" in PAGE.read_text(encoding="utf-8")


def test_the_shuffle_sentences_equal_the_export() -> None:
    checks = {check["truth"]: check for check in _export()["shuffle_check"]}
    assert list(checks) == [
        "modern-phase3-labels",
        "modern-g1kg-labels",
        "modern-hgdp-labels",
        "modern-two-depths",
    ]
    assert {check["floor"] for check in checks.values()} == {0.5}
    for truth, check in checks.items():
        assert check["shuffled"] == ("pair partners" if "depths" in truth else "labels")
        assert check["conflict_share"] == check["conflicts"] / check["compared"]

    def said(truth: str) -> str:
        check = checks[truth]
        return (
            f"{check['conflicts']:,} of {check['compared']:,}",
            f"({check['conflict_share']:.3f})",
        )

    phase3, g1kg, hgdp, depths = (said(truth) for truth in checks)
    text = _text()
    assert (
        f"{phase3[0]} comparable calls were for `phase3` {phase3[1]}, {g1kg[0]} for `g1kg` "
        f"{g1kg[1]} and {hgdp[0]} for `hgdp` {hgdp[1]}."
    ) in text
    assert f"{depths[0]} comparable pairs were on two lineages {depths[1]}." in text
    assert "The floor is 0.5 for each." in text


def test_every_row_of_the_time_table_equals_the_export() -> None:
    rows = _page_rows("Threads")
    exported = {row["config"]: row for row in _table("performance.tsv")}
    assert [row["Configuration"] for row in rows] == list(CONFIGS) == list(exported)
    for row in rows:
        source = exported[row["Configuration"]]
        assert source["repetitions"] == "2"
        assert row["Threads"] == source["threads"]
        assert row["Wall time (s)"] == f"{float(source['wall_s']):.1f}"
        assert row["Peak memory (MiB)"] == f"{float(source['peak_mb']):,.0f}"


def test_the_sentences_about_time_and_memory_equal_the_export() -> None:
    exported = {row["config"]: row for row in _table("performance.tsv")}
    peaks = {config: round(float(row["peak_mb"])) for config, row in exported.items()}
    light = [peak for config, peak in peaks.items() if "yhaplo" in config or "grouper" in config]
    yallhap = [peak for config, peak in peaks.items() if "yallhap" in config]
    assert max(light) < min(yallhap)
    text = _text()
    assert (
        f"{min(light)} to {max(light)} MiB at peak against {min(yallhap):,} to "
        f"{max(yallhap):,} MiB for yallHap"
    ) in text
    walls = [
        f"{float(exported[f'modern-g1kg-{tool}']['wall_s']):.1f}"
        for tool in ("yhaplo", "yallhap-heuristic", "yallhap-bayesian")
    ]
    assert float(walls[0]) < float(walls[1]) < float(walls[2])
    assert f"took {walls[0]} s against {walls[1]} s and {walls[2]} s for yallHap's engines" in text
    threads = {config: row["threads"] for config, row in exported.items()}
    assert {value for config, value in threads.items() if "yallhap" in config} == {"22"}
    assert {value for config, value in threads.items() if "yleaf" in config} == {"20", "40"}
    assert threads["modern-hgdp-yleaf"] == "40"
    assert "22 is the number of workers given to yallHap, 20 and 40 are the `-t`" in text


def test_the_export_records_the_unhashed_files_the_page_names() -> None:
    beside = _export()["unhashed_beside_hashed"]
    assert beside["appeared"] == []
    assert sorted(Path(path).name.split(".tree-")[0] for path in beside["at_start"]) == [
        "ybrowse_snps_grch37",
        "ybrowse_snps_grch38",
    ]
    assert "The export records two files next to the hashed YBrowse tables" in _text()


@needs_harness
def test_the_men_on_the_page_are_the_men_of_the_lists() -> None:
    data = HARNESS / "data"
    listed = {
        name: len((data / f"modern-{name}.samples").read_text(encoding="utf-8").split())
        for name in SETS
    }
    labelled = {
        name: len((data / f"modern-{name}.labels.tsv").read_text(encoding="utf-8").splitlines())
        for name in SETS
    }
    assert labelled == {name: int(men) for name, men in SETS.items()}
    assert (listed["phase3"] - labelled["phase3"], listed["hgdp"] - labelled["hgdp"]) == (32, 11)
    assert listed["g1kg"] == labelled["g1kg"]
    pairs = (data / "modern-two-depths.pairs.tsv").read_text(encoding="utf-8").splitlines()
    assert len(pairs) == 1199
    text = _text()
    assert "1,201 men with a label that could be placed" in text
    assert "1,199 of the same men as gnomAD v3.1.2 genotyped them" in text
    assert "543 labelled HGDP men in the same gnomAD file" in text
    assert "the Phase 3 file holds 32 more men and the HGDP files 11 more" in text


@needs_harness
def test_the_versions_on_the_page_are_the_declared_ones() -> None:
    with open(HARNESS / "bench.toml", "rb") as handle:
        tools = {tool["id"]: tool["version"] for tool in tomllib.load(handle)["tool"]}
    text = _text()
    assert f"yallHap {tools['yallhap-modern']} (the wheel from PyPI)" in text
    assert f"with the released yallHap {tools['yallhap-modern']}." in text
    assert f"yhaplo {tools['yhaplo-modern']}," in text
    commit = tools["haplogrouper-modern"][:7]
    assert f"HaploGrouper at commit `{commit}`" in PAGE.read_text(encoding="utf-8")
    assert f"Yleaf {tools['yleaf-modern']}," in text


def test_the_page_says_where_the_prepared_files_are_only_in_words() -> None:
    assert "the prepared files are in the project's private storage" in _text()
    assert "://" not in PAGE.read_text(encoding="utf-8").replace("https://", "")


def test_the_validation_index_links_the_page() -> None:
    index = (REPO / "docs" / "validation" / "README.md").read_text(encoding="utf-8")
    assert "[present_day.md](present_day.md)" in index
    index = " ".join(index.split())
    assert "1,201 men of 1000 Genomes Phase 3 at ~4x, 1,199 of the same men at ~30x" in index
    assert "543 HGDP men" in index
    assert _accuracy("modern-hgdp-yleaf", "conflict") == "0"
    assert "on the HGDP men Yleaf had no such man and yallHap had one" in index
