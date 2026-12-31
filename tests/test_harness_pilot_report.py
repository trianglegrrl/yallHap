"""
The figures on docs/validation/harness_pilot.md equal the files `hk bench export` wrote.

The page is written by hand from results/harness_pilot/, the export of the harness pilot's
two analyses. Each table on it is parsed and compared with the export table it names, and
each result count quoted in a sentence, and each setting listed in the test, is compared
with its source. The section on `hk calls diff` is not covered: its input is not in the
repository.
"""

from __future__ import annotations

import csv
import json
import re
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
EXPORTS = REPO / "results" / "harness_pilot"
PAGE = REPO / "docs" / "validation" / "harness_pilot.md"
if not (EXPORTS.is_dir() and PAGE.is_file()):
    pytest.skip(
        "no results/harness_pilot or no page (running from the sdist)", allow_module_level=True
    )

ANALYSES = ("pilot-full", "pilot")
RUN_PIN = "48b1d956bc446fa1ff33019cd3cceb7cc4e53330"
LABEL_COLUMNS = {
    "Men": "n",
    "Exact": "exact",
    "Deeper": "deeper",
    "Shallower": "shallower",
    "Conflict": "conflict",
    "No call": "no_call",
    "Unplaceable": "unplaceable",
    "Failed": "failed",
}
PAIR_COLUMNS = {
    "Men": "n",
    "Same": "same",
    "Above": "above",
    "Below": "below",
    "Conflict": "conflict",
    "No call": "no_call",
    "Unplaceable": "unplaceable",
    "Failed": "failed",
}


def _tsv(analysis: str, name: str) -> list[dict[str, str]]:
    with open(EXPORTS / analysis / f"{name}.tsv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _export(analysis: str) -> dict:
    return json.loads((EXPORTS / analysis / "export.json").read_text(encoding="utf-8"))


def _accuracy(analysis: str, truth: str) -> dict[str, list[dict[str, str]]]:
    """config -> its rows (one per repetition) for a truth."""
    found: dict[str, list[dict[str, str]]] = {}
    for row in _tsv(analysis, "accuracy") + _tsv(analysis, "secondary-accuracy"):
        if row["truth"] == truth:
            found.setdefault(row["config"], []).append(row)
    return found


def _sections() -> dict[str, str]:
    """Heading -> the text below it, up to the next heading of the page."""
    parts = re.split(r"^## (.+)$", PAGE.read_text(encoding="utf-8"), flags=re.MULTILINE)
    return {parts[i].strip(): parts[i + 1] for i in range(1, len(parts), 2)}


def _tables(text: str) -> list[list[dict[str, str]]]:
    """Every markdown table in a text, as rows keyed by the header; code marks dropped."""
    tables: list[list[dict[str, str]]] = []
    block: list[list[str]] = []
    for line in [*text.splitlines(), ""]:
        if line.startswith("|"):
            block.append([cell.strip().strip("`") for cell in line.strip().strip("|").split("|")])
        elif block:
            header, _rule, *rows = block
            tables.append([dict(zip(header, row, strict=True)) for row in rows])
            block = []
    return tables


def _flat() -> str:
    """The page with every run of white space as one space, for sentences that wrap."""
    return " ".join(PAGE.read_text(encoding="utf-8").split())


def _check_counts(
    table: list[dict[str, str]], exported: dict[str, list[dict[str, str]]], columns: dict[str, str]
) -> None:
    assert sorted(row[next(iter(row))] for row in table) == sorted(exported)
    for row in table:
        config = row[next(iter(row))]
        assert len(exported[config]) == 2, config
        for repetition in exported[config]:
            for shown, column in columns.items():
                assert row[shown] == repetition[column], (config, shown)
            if "Mean depth of placed calls" in row:
                depth = (
                    f"{float(repetition['detail']):.2f}" if repetition["detail"] else "none placed"
                )
                assert row["Mean depth of placed calls"] == depth, config
            if "Compared with" in row:
                assert row["Compared with"] == repetition["against"], config


def test_the_full_file_table_is_the_export() -> None:
    (table,) = _tables(_sections()["The full file"])
    _check_counts(table, _accuracy("pilot-full", "poznik-labels"), LABEL_COLUMNS)
    assert len(table) == 4


def test_pilot_scored_the_full_file_to_the_same_counts() -> None:
    """The page says so in a sentence and shows the counts once."""
    (table,) = _tables(_sections()["The full file"])
    _check_counts(table, _accuracy("pilot", "poznik-labels"), LABEL_COLUMNS)
    assert "holds the same counts" in _flat()


def test_the_thinned_tables_are_the_export() -> None:
    labels, pairs = _tables(_sections()["The thinned file"])
    _check_counts(labels, _accuracy("pilot", "poznik-labels-thin"), LABEL_COLUMNS)
    _check_counts(pairs, _accuracy("pilot", "thin-vs-full"), PAIR_COLUMNS)
    assert len(labels) == 4 and len(pairs) == 4


def test_one_label_is_unplaceable_which_leaves_99() -> None:
    rows = [
        row
        for analysis in ANALYSES
        for row in _tsv(analysis, "accuracy") + _tsv(analysis, "secondary-accuracy")
        if row["truth"].startswith("poznik-labels")
    ]
    assert {(row["truth_unplaceable"], row["n"]) for row in rows} == {("1", "99")}
    assert (
        "One man's label cannot be placed on the tree (`truth_unplaceable`), which leaves 99"
        in (_flat())
    )


def _shown(value: str) -> str:
    """A number of criteria.tsv as the page writes it; an empty cell stays empty."""
    return f"{float(value):g}" if value else ""


def test_the_pass_mark_table_and_verdict_are_the_export() -> None:
    section = _sections()["The pass mark"]
    (table,) = _tables(section)
    exported = _tsv("pilot-full", "criteria")
    assert len(table) == len(exported) == 16
    for shown, row in zip(table, exported, strict=True):
        assert shown == {
            "Engine": row["variant"],
            "Measure": row["measure"],
            "yallHap's configuration": row["a"],
            "Compared with": row["b"],
            "Repetition": row["repetition"],
            "yallHap": row["a_value"],
            "Other": row["b_value"],
            "Only yallHap": row["a_only"],
            "Only the other": row["b_only"],
            "Placed, yallHap": row["a_placed"],
            "Placed, other": row["b_placed"],
            "Placed by both": row["both_placed"],
            "p": _shown(row["p"]),
            "n": row["n"],
            "Met": {"True": "yes", "False": "no", "": ""}[row["met"]],
            "Reason": row["reason"],
        }
    (criterion,) = _export("pilot-full")["criteria"]
    assert {row["verdict"] for row in exported} == {criterion["verdict"]}
    assert f"Verdict, as `hk` wrote it: **{criterion['verdict']}**." in section
    assert "For each engine, against each other tool (`by_variant` in `export.json`):" in (
        " ".join(section.split())
    )
    assert [variant["variant"] for variant in criterion["by_variant"]] == ["heuristic", "bayesian"]
    for variant in criterion["by_variant"]:
        assert len(variant["by_competitor"]) == 2
        each = "; ".join(
            f"`{rival['b']}`, {rival['verdict']}" for rival in variant["by_competitor"]
        )
        assert f"- {variant['variant']}: **{variant['verdict']}**. {each}." in section
        assert {
            row["variant"] for row in exported if row["a"] == f"yallhap-{variant['variant']}"
        } == {variant["variant"]}
    assert _tsv("pilot", "criteria") == [] and _export("pilot")["criteria"] == []


def test_the_shuffled_label_shares_are_the_export() -> None:
    (table,) = _tables(_sections()["The shuffled-label check"])
    exported = [
        {
            "Analysis": analysis,
            "Truth": check["truth"],
            "Shuffled": check["shuffled"],
            "Compared": str(check["compared"]),
            "Conflicts": str(check["conflicts"]),
            "Share": f"{check['conflict_share']:.3f}",
            "Floor": f"{check['floor']:g}",
        }
        for analysis in ANALYSES
        for check in _export(analysis)["shuffle_check"]
    ]
    assert table == exported and len(table) == 4


@pytest.mark.skipif(not (REPO / "harness").is_dir(), reason="no harness/ (the sdist)")
def test_the_page_names_the_versions_that_ran_and_exported() -> None:
    for analysis in ANALYSES:
        export = _export(analysis)
        assert export["harnesskit"] == export["exported_by"]
        assert export["harnesskit"]["version"] == "0.2.0"
    flat = _flat()
    assert (
        "The runs were made and exported with harnesskit 0.2.0 (`harnesskit` and `exported_by` "
        "in `export.json`)"
    ) in flat
    # The commit of harnesskit 0.2.0, which the pin file held at the commit of the runs. It is
    # written here and not read from today's pin file, which may move while the page stays true.
    assert f"The pin file of that commit installs harnesskit 0.2.0, at `{RUN_PIN}`" in flat


@pytest.mark.parametrize("analysis", ANALYSES)
def test_the_time_and_memory_tables_are_the_export(analysis: str) -> None:
    tables = _tables(_sections()["Time and memory: not results"])
    table = tables[ANALYSES.index(analysis)]
    exported = _tsv(analysis, "performance") + _tsv(analysis, "secondary-performance")
    assert len(table) == len(exported) == {"pilot-full": 4, "pilot": 8}[analysis]
    for shown, row in zip(table, exported, strict=True):
        assert shown == {
            "Configuration": row["config"],
            "Wall, median (s)": f"{float(row['wall_s']):.2f}",
            "Wall, least and most (s)": (
                f"{float(row['wall_s_min']):.2f} to {float(row['wall_s_max']):.2f}"
            ),
            "CPU, median (s)": f"{float(row['cpu_s']):.2f}",
            "Peak memory (MiB)": f"{float(row['peak_mb']):.0f}",
            "Install (s)": f"{float(row['prepare_wall_s']):.2f}",
            "Conversion (s)": f"{float(row['conversion_wall_s']):.2f}",
        }


def _count(analysis: str, truth: str, config: str, column: str) -> str:
    values = {row[column] for row in _accuracy(analysis, truth)[config]}
    assert len(values) == 1, (config, column)
    return values.pop()


def _quoted() -> list[str]:
    """Each sentence of the page that quotes a figure, rebuilt from the exports."""
    full, both = _export("pilot-full"), _export("pilot")

    def on_full(config: str, column: str) -> str:
        return _count("pilot-full", "poznik-labels", config, column)

    def on_thin(config: str, column: str) -> str:
        return _count("pilot", "poznik-labels-thin", config, column)

    def own(config: str, column: str) -> str:
        return _count("pilot", "thin-vs-full", config, column)

    slowest = _tsv("pilot-full", "performance")[0]
    assert slowest["config"] == "yallhap-heuristic"
    platform = full["configurations"]["yallhap-heuristic"]["platform"]
    return [
        f"with the one pass mark: {len(full['isolation'])} runs. `pilot` is both files, with no "
        f"pass mark: {len(both['isolation'])} runs, of which {len(full['isolation'])} repeat the "
        "full file",
        f"made at commit `{full['head'][:12]}`, under the locks added in commit "
        f"`{full['lock_commit'][:12]}`, on {platform['os']} {platform['release']} "
        f"({platform['arch']})",
        f"`pilot-full` started {full['started'][:19]} UTC and `pilot` {both['started'][:19]} UTC",
        f'"{full["network"][0]}"',
        f"`lock` `{full['lock']}` and `{both['lock']}`, `lock_commit` `{full['lock_commit']}`",
        f"`pilot-full`: protocol `{full['protocol_hash']}`",
        f"`pilot`: protocol `{both['protocol_hash']}`",
        f"Subject, both: `{full['subject_hash']}`",
        f"yhaplo's {on_full('yhaplo', 'exact')} exact matches compare it with itself",
        f"heuristic engine is at the label for {on_full('yallhap-heuristic', 'exact')} of "
        f"{on_full('yallhap-heuristic', 'n')} men and above it for "
        f"{on_full('yallhap-heuristic', 'shallower')}; its Bayesian engine is at the label for "
        f"{on_full('yallhap-bayesian', 'exact')} and above it for none",
        f"None of HaploGrouper's {on_full('haplogrouper', 'unplaceable')} calls can be placed",
        f"below the label: {on_full('yallhap-heuristic', 'deeper')} of "
        f"{on_full('yallhap-heuristic', 'n')} with the heuristic engine and "
        f"{on_full('yallhap-bayesian', 'deeper')} with the Bayesian engine. yhaplo has "
        f"{on_full('yhaplo', 'deeper')}.",
        f"heuristic {on_full('yallhap-heuristic', 'exact')} exact, "
        f"{on_full('yallhap-heuristic', 'deeper')} deeper, "
        f"{on_full('yallhap-heuristic', 'shallower')} shallower; Bayesian "
        f"{on_full('yallhap-bayesian', 'exact')} exact, {on_full('yallhap-bayesian', 'deeper')} "
        f"deeper; yhaplo {on_full('yhaplo', 'exact')} exact, {on_full('yhaplo', 'deeper')} deeper; "
        f"HaploGrouper {on_full('haplogrouper', 'unplaceable')} unplaceable",
        f"none of HaploGrouper's {on_full('haplogrouper', 'unplaceable')} calls is placed",
        f"stop above the label: {on_thin('yallhap-heuristic-thin', 'shallower')} of "
        f"{on_thin('yallhap-heuristic-thin', 'n')} for yallHap's heuristic engine, "
        f"{on_thin('yallhap-bayesian-thin', 'shallower')} for its Bayesian engine and "
        f"{on_thin('yhaplo-thin', 'shallower')} for yhaplo",
        f"below the label: {on_thin('yallhap-heuristic-thin', 'deeper')} for yallHap's heuristic "
        f"engine, {on_thin('yallhap-bayesian-thin', 'deeper')} for its Bayesian engine and "
        f"{on_thin('yhaplo-thin', 'deeper')} for yhaplo",
        f"`yallhap-heuristic` there ranges from {float(slowest['wall_s_min']):.2f} to "
        f"{float(slowest['wall_s_max']):.2f} s",
        f"at the 2.1.18 tag (sha256 `{full['artefacts']['yhaplo']}`)",
    ]


@pytest.mark.parametrize("sentence", _quoted())
def test_a_quoted_figure_is_the_exports(sentence: str) -> None:
    assert sentence in _flat()


def test_the_sentences_in_words_hold_in_the_export() -> None:
    """Counts the page gives as words: one, two, three, none, all."""
    page = _flat()
    assert _count("pilot", "thin-vs-full", "yhaplo-thin", "below") == "1"
    assert "One thinned yhaplo call is below yhaplo's own full call" in page
    assert _count("pilot", "poznik-labels-thin", "yhaplo-thin", "unplaceable") == "2"
    assert _count("pilot", "thin-vs-full", "yhaplo-thin", "unplaceable") == "3"
    assert (
        "Two thinned yhaplo calls cannot be placed on the tree against the labels, and three"
        in page
    )
    rows = [
        row
        for analysis in ANALYSES
        for row in _tsv(analysis, "accuracy") + _tsv(analysis, "secondary-accuracy")
    ]
    assert {(row["conflict"], row["no_call"], row["failed"]) for row in rows} == {("0", "0", "0")}
    assert "No thinned call of any tool conflicts with the label" in page
    assert "No tool has a conflict or a no-call" in page
    for row in rows:
        if row["tool"] == "haplogrouper":
            assert row["unplaceable"] == row["n"], row["config"]


@pytest.mark.parametrize("analysis", ANALYSES)
def test_nothing_failed_was_flagged_or_left_out(analysis: str) -> None:
    """The page says so once for both analyses, and that the repetitions agree."""
    export = _export(analysis)
    for key in ("flagged", "excluded", "cannot_read", "not_run", "not_published"):
        assert export[key] == [], key
    assert set(export["disagreement"].values()) == {0}
    assert export["changed_since_lock"] == []
    assert "No run failed, none was flagged, no tool was excluded or could not read its input" in (
        _flat()
    )


def test_the_page_reports_the_file_hk_does_not_hash() -> None:
    """The SNP-table cache: written by the first yallHap run of `pilot-full`, found by `pilot`."""
    full, both = (_export(analysis)["unhashed_beside_hashed"] for analysis in ANALYSES)
    (appeared,) = full["appeared"]
    assert full["at_start"] == [] and both["appeared"] == []
    assert both["at_start"] == [appeared["path"]]
    assert f"in `pilot-full` it appeared after run `{appeared['after_run']}`" in _flat()
    assert "in `pilot` it was there when the run began" in _flat()


def test_the_page_names_the_code_the_locks_leave_out() -> None:
    for analysis in ANALYSES:
        assert _export(analysis)["not_subject_code"] == ["tests", "src", "scripts", "evals"]
    assert "under `tests`, `src`, `scripts` and `evals` out of the subject hash" in _flat()


def test_the_exports_name_no_machine_or_person() -> None:
    """They are committed as `hk` wrote them, so this is checked and not edited."""
    for path in sorted(EXPORTS.rglob("*")):
        if path.is_file():
            text = path.read_text(encoding="utf-8")
            assert "/home/" not in text and "/Users/" not in text, path.name


# --- the export's two forms -------------------------------------------------------------


def _as_cell(value: object) -> str:
    """A value of export.json as `hk` writes it in a table."""
    return "" if value is None else str(value)


@pytest.mark.parametrize("analysis", ANALYSES)
@pytest.mark.parametrize(
    ("block", "kind", "name"),
    [
        ("main", "accuracy", "accuracy"),
        ("main", "performance", "performance"),
        ("secondary", "accuracy", "secondary-accuracy"),
        ("secondary", "performance", "secondary-performance"),
    ],
)
def test_export_json_and_the_tables_hold_the_same_rows(
    analysis: str, block: str, kind: str, name: str
) -> None:
    """The page is checked against the tables; `export.json` must not say otherwise.

    Every configuration is a primary one, so the secondary tables are empty, as the page says.
    """
    rows = _export(analysis)[block][kind]
    table = _tsv(analysis, name)
    assert len(rows) == len(table)
    assert (len(rows) > 0) == (block == "main")
    for row, line in zip(rows, table, strict=True):
        assert {key: _as_cell(value) for key, value in row.items()} == line


# --- what the page takes from the declarations ----------------------------------------


def _declared() -> list[str]:
    """Each setting the page states, rebuilt from harness/bench.toml."""
    bench = tomllib.loads((REPO / "harness" / "bench.toml").read_text(encoding="utf-8"))
    tools = {tool["id"]: tool for tool in bench["tool"]}
    (table,) = tools["yallhap"]["resources"]
    (criterion,) = bench["analysis"]["pilot-full"]["criterion"]
    floors = {analysis["canary_conflict_floor"] for analysis in bench["analysis"].values()}
    (floor,) = floors
    thin = next(c for c in bench["converter"] if c["id"] == "thin")["run"]
    sites = int(thin[thin.index("--sites") + 1])
    return [
        f"yallHap {tools['yallhap']['version']} (the wheel from PyPI)",
        f"yhaplo {tools['yhaplo']['version']} and HaploGrouper at commit "
        f"`{tools['haplogrouper']['version'][:7]}`",
        f"GRCh37 (sha256 `{table['sha256']}`)",
        f"(exact McNemar test, alpha {criterion['alpha']})",
        f"`canary_conflict_floor`, {floor} here",
        f"the same men at {sites:,} of its records",
    ]


@pytest.mark.skipif(not (REPO / "harness").is_dir(), reason="no harness/ (the sdist)")
@pytest.mark.parametrize("number", range(6))
def test_a_declared_setting_on_the_page_is_bench_tomls(number: int) -> None:
    declared = _declared()
    assert len(declared) == 6
    assert declared[number] in _flat()


def test_cpu_time_is_a_near_constant_amount_above_wall_time() -> None:
    """The page gives the range of the margin over every row of both analyses."""
    margins = [
        float(row["cpu_s"]) - float(row["wall_s"])
        for analysis in ANALYSES
        for row in _tsv(analysis, "performance") + _tsv(analysis, "secondary-performance")
    ]
    assert f"is {min(margins):.2f} to {max(margins):.2f} s above median wall time in every row" in (
        _flat()
    )


@pytest.mark.skipif(not (REPO / "harness").is_dir(), reason="no harness/ (the sdist)")
def test_only_yallhaps_command_takes_the_thread_count() -> None:
    bench = tomllib.loads((REPO / "harness" / "bench.toml").read_text(encoding="utf-8"))
    pilot = [c for c in bench["config"] if set(c["analysis"]) & {"pilot", "pilot-full"}]
    tools = {config["tool"] for config in pilot}
    takes = {t["id"] for t in bench["tool"] if t["id"] in tools and "{threads}" in t["run"]}
    assert takes == {"yallhap"}
    assert {config["threads"] for config in pilot} == {1}
    assert "Each configuration declares one thread, but only yallHap's command takes the count" in (
        _flat()
    )
