"""
Quoted validation numbers equal the results JSON they come from (K10).

docs/validation/*.md is rendered from results/*/summary*.json; the README, guide, agent
skill and VALIDATION_TESTING.md copy figures from those tables by hand. Each quoted
percentage is tied below to a JSON key, and any percentage left over must be one of the
named non-validation figures in OTHER_FIGURES.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import io
import json
import re
from pathlib import Path

import pytest
from conftest import read_git_object

REPO = Path(__file__).parent.parent
RESULTS = REPO / "results"
DATASETS = {
    "1000 Genomes Phase 3": "1kg_phase3",
    "1000 Genomes": "1kg_phase3",
    "AADR": "aadr_v66p1",
    "AADR v66.p1 1240K": "aadr_v66p1",
    "gnomAD v3.1.2 ~30x, 1000 Genomes men": "gnomad_v312_1kg",
    "gnomAD, 1000 Genomes men": "gnomad_v312_1kg",
    "gnomAD v3.1.2 ~30x, HGDP men": "gnomad_v312_hgdp",
    "gnomAD, HGDP men": "gnomad_v312_hgdp",
}
#: A table's name for a configuration, and its key in summary.json
CONFIGS = {
    "Heuristic": "heuristic",
    "Heuristic, ancient": "heuristic_ancient",
    "Bayesian": "bayes_uniform",
    "Bayesian, uniform prior": "bayes_uniform",
    "Bayesian, ancient": "bayes_ancient",
    "none (heuristic)": "heuristic",
    "`--ancient`": "heuristic_ancient",
    "`--bayesian`": "bayes_uniform",
    "`--ancient --bayesian`": "bayes_ancient",
}
#: The four published columns, by where they come from in the JSON
METRICS = {
    "exact": ("summary.json", lambda r: r["all"]["rates"]["exact"]),
    "attainable": ("summary_attainable.json", lambda r: r["rates"]["exact"]),
    "on_lineage": ("summary.json", lambda r: r["all"]["rates"]["on_lineage"]),
    "other_lineage": ("summary.json", lambda r: r["all"]["rates"]["incompatible"]),
    "no_call": ("summary.json", lambda r: r["all"]["rates"]["no_call"]),
}
#: AADR's 2.0.0 figures, quoted as "from ... to" the current ones; test_2_0_figures_are_the_release's
AADR_2_0 = {
    ("heuristic", "exact"): "22.3%",
    ("heuristic", "other_lineage"): "0.8%",
    ("heuristic", "no_call"): "0.2%",
    ("heuristic_ancient", "other_lineage"): "0.6%",
    ("heuristic_ancient", "no_call"): "0.4%",
}
#: (document, the table's header line, the column holding the key, columns -> (metric, dataset))
#: A column's dataset of None means the row's own.
_CONCORDANCE = (
    "| Dataset | Men | Configuration |",
    {3: ("exact", None), 4: ("attainable", None), 5: ("on_lineage", None)}
    | {6: ("other_lineage", None)},
)
TABLES = [
    ("README.md", *_CONCORDANCE),
    ("docs/validation/README.md", *_CONCORDANCE),
    (
        "VALIDATION_TESTING.md",
        "| Dataset | Configuration | Exact |",
        {2: ("exact", None), 3: ("attainable", None), 4: ("on_lineage", None)}
        | {5: ("other_lineage", None)},
    ),
    (
        "VALIDATION_TESTING.md",
        "| Mode | Use case |",
        {
            3: ("on_lineage", "1kg_phase3"),
            4: ("attainable", "aadr_v66p1"),
            5: ("other_lineage", "aadr_v66p1"),
        },
    ),
    (
        "docs/guide.md",
        "| Flags (all with `--min-depth 1`) |",
        {1: ("attainable", "aadr_v66p1"), 2: ("other_lineage", "aadr_v66p1")},
    ),
    (
        "src/yallhap/skill/references/ancient-dna.md",
        "| Flags | Reached the deepest node",
        {1: ("attainable", "aadr_v66p1"), 2: ("other_lineage", "aadr_v66p1")},
    ),
]
#: Percentages that are not validation results, by the text around them
OTHER_FIGURES = [
    r"(?<![\d.])95% (?:intervals|Wilson|of the posterior)",
    r"holding 95%",
    r"with a 95% interval",
    r"its 95% interval",
    r"(?<![\d.])99\.92% of them match",  # lift-over chain agreement, docs/guide.md
    r"calls 10% of each man's sites with 0\.5% errors",  # simulation.md
    r"\| (?:15|2)% \((?:un|UDG-)treated\)",
    r"With only 2% of sites called \(5% damage\)",
    r"(?<![\d.])15% damage",
    r"(?<![\d.])2% damage",
    r"(?<![\d.])2% of sites called",
    r"(?<![\d.])60% of (?:the )?markers",
    r"(?:Quality cut by )?(?<![\d.])(?:50|25|75)% for",
    r"Cut by 75% for C>T and G>A calls, 50% for",
    r">= 50% of the sites",
    # docs/validation/simulation.md: the scenario settings the simulation was run with
    r"untreated ones \(15%\)",
    r"(?<![\d.])10% of sites called",
    r"(?<![\d.])5% damage",
    # REFERENCE_DATA.md: reference-file facts and a women-versus-men chrY screen, not results
    r"call at 50% or more of the chrY sites \(the women have under 1%",
    r"\(93%\), and mostly a neighbouring node for the rest",
    r"\(39%\)",  # the same screen without the site restriction
    r"\(99\.97%\)",  # 2017 file against the lift
    r"\(99\.92%\)",  # T2T base check
    r"at 99\.81% of its sites",
    r"agree at only 93%",
    r"gives 99\.83% for plus-strand hits and 72% for minus-strand",
]
SCANNED = [
    "README.md",
    "docs/guide.md",
    "docs/output.md",
    "docs/python-api.md",
    "VALIDATION_TESTING.md",
    "REFERENCE_DATA.md",
    "docs/validation/README.md",
    "docs/validation/simulation.md",
    "docs/cli.md",
    "src/yallhap/skill/SKILL.md",
    *sorted(
        p.relative_to(REPO).as_posix() for p in (REPO / "src/yallhap/skill/references").glob("*.md")
    ),
]


def _json(dataset: str, name: str) -> dict:
    return json.loads((RESULTS / dataset / name).read_text())


def _rate(dataset: str, config: str, metric: str) -> float:
    name, pick = METRICS[metric]
    document = _json(dataset, name)
    return pick(document["results" if name == "summary.json" else "results_by_config"][config])


def _pct(value: float, digits: int = 1) -> str:
    return f"{100 * value:.{digits}f}%"


def _text(name: str) -> str:
    return (REPO / name).read_text()


def _flat(name: str) -> str:
    """A doc as one line with single spaces and plain hyphens, so wrapped prose matches."""
    return re.sub(r"\s+", " ", _text(name).replace("–", "-"))


def _table_rows(name: str, header: str) -> list[list[str]]:
    lines = _text(name).splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(header))
    rows: list[list[str]] = []
    for line in lines[start + 1 :]:
        if not line.startswith("|"):
            break
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not re.fullmatch(r":?-+:?", cells[0]):
            rows.append(cells)
    return rows


def _by_density(dataset: str, config: str) -> dict[str, float]:
    """Share of men off the label's lineage, by share of chrY sites called."""
    bins = _json(dataset, "summary.json")["results"][config]["by_chrY_call_density"]
    return {name: b["rates"]["incompatible"] for name, b in bins.items()}


def _range(values) -> str:
    values = list(values)
    low, high = min(values), max(values)
    return _pct(low) if _pct(low) == _pct(high) else f"{_pct(low)[:-1]}-{_pct(high)}"


def _quoted_rows() -> list[tuple[str, str, str, str]]:
    """(document, row, quoted percentage, expected percentage) for every table cell."""
    found = []
    for name, header, columns in TABLES:
        dataset = ""
        for cells in _table_rows(name, header):
            if cells[0] and "Dataset" in header:
                dataset = re.sub(r" \(labels: .*\)$", "", cells[0])
            config = cells[2 if "Men" in header else 1 if "Dataset" in header else 0]
            for column, (metric, fixed) in columns.items():
                key = fixed or DATASETS[dataset]
                found.append(
                    (
                        name,
                        f"{dataset or cells[0]} / {config} / {metric}",
                        cells[column],
                        _pct(_rate(key, CONFIGS[config], metric)),
                    )
                )
    return found


@pytest.mark.parametrize(
    ("name", "row", "quoted", "expected"),
    _quoted_rows(),
    ids=lambda v: v if isinstance(v, str) and len(v) < 12 else None,
)
def test_table_percentage_is_the_json_value(name, row, quoted, expected) -> None:
    assert quoted == expected, f"{name}: {row}"


def _quoted_prose() -> list[tuple[str, str]]:
    """(document, sentence fragment) for prose figures, built from the JSON."""
    aadr = "aadr_v66p1"
    heuristic, bayes, ancient = (
        _by_density(aadr, c) for c in ("heuristic", "bayes_uniform", "bayes_ancient")
    )
    low = ("0%-1%", "1%-4%")
    high = [b for b in heuristic if b not in low]
    sparse = _range(heuristic[b] for b in low)
    dense = _range(heuristic[b] for b in high)
    edge = low[-1].split("-")[1]  # the share of sites below which the figures apply
    both = _range([*bayes.values(), *ancient.values()])
    on_lineage = [_rate("1kg_phase3", c, "on_lineage") for c in ("heuristic", "bayes_uniform")]
    hgdp = [
        _rate("gnomad_v312_hgdp", c, "on_lineage")
        for c in _json("gnomad_v312_hgdp", "summary.json")["results"]
    ]

    def level(dataset: str, config: str, relation: str) -> int:
        return round(
            100 * _json(dataset, "summary.json")["results"][config]["all"]["rates"][relation]
        )

    def ahead(dataset: str, config: str) -> str:
        return f"{level(dataset, config, 'descendant')}%"

    guide = [
        f"for {_pct(_rate(aadr, 'bayes_uniform', 'attainable'))} of men, against "
        f"{_pct(_rate(aadr, 'heuristic', 'attainable'))} for the heuristic. It left the label's "
        f"lineage for {_pct(_rate(aadr, 'bayes_uniform', 'other_lineage'))} of men, against "
        f"{_pct(_rate(aadr, 'heuristic', 'other_lineage'))}",
        f"({sparse} of those men on AADR, against {dense} above); the Bayesian engine leaves it at "
        f"every share ({both})",
        f"more often when fewer than about {edge} of chrY sites are called",
    ]
    assert min(heuristic[b] for b in low) > max(heuristic[b] for b in high)  # "more often"

    def change(config: str, metric: str) -> str:
        return f"{AADR_2_0[config, metric]} to {_pct(_rate(aadr, config, metric))}"

    def worse(config: str) -> str:
        return (
            f"({change(config, 'other_lineage')}) and gives no call ({change(config, 'no_call')})"
        )

    def deeper(dataset: str) -> str:
        """Men whose label is deeper than the data can show, of those scored."""
        n = _json(dataset, "summary.json")["n_samples"]
        return (
            f"{_json(dataset, 'summary_attainable.json')['label_deeper_than_attainable']} of {n:,}"
        )

    def differ_from_uniform(dataset: str, config: str) -> int:
        rows = (RESULTS / dataset / "calls.tsv").read_text().splitlines()
        header = rows[0].split("\t")
        col, ref = header.index(f"{config}.relation"), header.index("bayes_uniform.relation")
        cells = [r.split("\t") for r in rows[1:]]
        return sum(c[col] != c[ref] for c in cells)

    def attainable(config: str) -> str:
        return _pct(_rate(aadr, config, "attainable"))

    def other(config: str) -> str:
        return _pct(_rate(aadr, config, "other_lineage"))

    return [
        (
            "docs/validation/README.md",
            f"deeper than yhaplo does ({ahead('1kg_phase3', 'heuristic')} heuristic, "
            f"{ahead('1kg_phase3', 'bayes_uniform')} Bayesian)",
        ),
        (
            "docs/validation/README.md",
            f"reaches it for {attainable('bayes_uniform')} of men and the heuristic for "
            f"{attainable('heuristic')}",
        ),
        (
            "docs/validation/README.md",
            f"({other('bayes_uniform')} of men against {other('heuristic')}, scored against",
        ),
        (
            "docs/validation/README.md",
            f"to {attainable('bayes_ancient')} and {attainable('heuristic_ancient')}, but",
        ),
        (
            "docs/validation/README.md",
            f"than at ~4x ({ahead('gnomad_v312_1kg', 'heuristic')} heuristic, "
            f"{ahead('gnomad_v312_1kg', 'bayes_uniform')} Bayesian)",
        ),
        ("docs/validation/README.md", f"for {_range(hgdp).replace('-', '% to ')} of them"),
        (
            "docs/validation/README.md",
            f"lineage less often ({other('bayes_ancient')} against {other('bayes_uniform')})",
        ),
        (
            "README.md",
            f"lineage less often ({other('bayes_ancient')} of men against "
            f"{other('bayes_uniform')})",
        ),
        ("README.md", f"more often when under about {edge} of chrY sites are called"),
        ("README.md", guide[1]),
        ("docs/guide.md", guide[2]),
        ("docs/guide.md", guide[1]),
        ("docs/guide.md", guide[0]),
        (
            "src/yallhap/skill/references/ancient-dna.md",
            f"more often when under about {edge} of chrY sites are called ({sparse} of those men, against {dense} above)",
        ),
        (
            "src/yallhap/skill/references/ancient-dna.md",
            f"{_range(bayes.values())} with `--bayesian`, {_range(ancient.values())} with "
            "`--ancient --bayesian`",
        ),
        (
            "src/yallhap/skill/references/reading-output.md",
            f"stayed on yhaplo's lineage for {_range(on_lineage)} of men",
        ),
        (
            "VALIDATION_TESTING.md",
            f"yhaplo ({ahead('1kg_phase3', 'heuristic')} of men heuristic, "
            f"{ahead('1kg_phase3', 'bayes_uniform')} Bayesian)",
        ),
        (
            "VALIDATION_TESTING.md",
            f"({ahead('gnomad_v312_1kg', 'heuristic')} heuristic, "
            f"{ahead('gnomad_v312_1kg', 'bayes_uniform')} Bayesian)",
        ),
        (
            "VALIDATION_TESTING.md",
            f"label for {level('gnomad_v312_1kg', 'heuristic_ancient', 'ancestor')}% of these men, "
            f"against {level('1kg_phase3', 'heuristic_ancient', 'ancestor')}% on the Phase 3",
        ),
        ("VALIDATION_TESTING.md", f"for {_range(hgdp).replace('-', '% to ')} of men"),
        (
            "README.md",
            f"reaches exact matches more often on AADR ({change('heuristic', 'exact')}), and also "
            f"leaves the label's lineage {worse('heuristic')} more often; heuristic `--ancient` "
            f"went from {change('heuristic_ancient', 'other_lineage')} and "
            f"{change('heuristic_ancient', 'no_call')}",
        ),
        (
            "docs/guide.md",
            f"left it more often ({change('heuristic', 'other_lineage')}) and given no call more "
            f"often ({change('heuristic', 'no_call')}), while its exact matches rose "
            f"({change('heuristic', 'exact')}); heuristic `--ancient` went from "
            f"{change('heuristic_ancient', 'other_lineage')} and {change('heuristic_ancient', 'no_call')}",
        ),
        (
            "docs/validation/README.md",
            f"exact matches rose ({change('heuristic', 'exact')}) but it leaves the label's lineage "
            f"more often ({change('heuristic', 'other_lineage')}) and gives no call more often "
            f"({change('heuristic', 'no_call')}); heuristic `--ancient` went from "
            f"{change('heuristic_ancient', 'other_lineage')} and {change('heuristic_ancient', 'no_call')}",
        ),
        (
            "VALIDATION_TESTING.md",
            f"{deeper('gnomad_v312_1kg')} men on gnomAD's 1000 Genomes men and "
            f"{deeper('gnomad_v312_hgdp')} HGDP men",
        ),
        (
            "VALIDATION_TESTING.md",
            "uniform prior's relation to the label for all but "
            f"{differ_from_uniform('gnomad_v312_1kg', 'bayes_ancient')} men",
        ),
    ]


@pytest.mark.parametrize(("name", "fragment"), _quoted_prose())
def test_prose_percentage_is_the_json_value(name, fragment) -> None:
    assert fragment in _flat(name)


@pytest.mark.parametrize("name", SCANNED)
def test_no_other_percentage_is_quoted(name) -> None:
    """Every percentage in the docs is a checked one above or a named non-validation figure."""
    text = _flat(name)
    for _, rows_name, _ in [t for t in TABLES if t[0] == name]:
        for cells in _table_rows(name, rows_name):
            text = text.replace(re.sub(r"\s+", " ", "| " + " | ".join(cells) + " |"), "")
    for doc, fragment in _quoted_prose():
        if doc == name:
            text = text.replace(fragment, "")
    for figure in OTHER_FIGURES:
        text = re.sub(figure, "", text)

    stray = [
        text[max(0, m.start() - 30) : m.end() + 20]
        for m in re.finditer(r"\d+(?:\.\d+)?\s*(?:%|percent)", text)
    ]
    assert stray == []


@pytest.mark.parametrize(
    ("name", "header", "columns"),
    TABLES,
    ids=lambda v: v if isinstance(v, str) and v.endswith(".md") else None,
)
def test_checked_tables_are_rectangular_and_fully_mapped(name, header, columns) -> None:
    """A row with a missing cell, or a percentage in a column we don't check, fails here."""
    line = next(x for x in _text(name).splitlines() if x.startswith(header))
    width = len(line.strip().strip("|").split("|"))
    for cells in _table_rows(name, header):
        assert len(cells) == width, f"{name}: short row {cells}"
        for index, cell in enumerate(cells):
            assert "%" not in cell or index in columns, f"{name}: unchecked {cell!r} in {cells}"


def _renderer():
    spec = importlib.util.spec_from_file_location(
        "render_validation", REPO / "scripts" / "render_validation.py"
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


#: Bins of the posterior table, as the table names them: lower edge and the edge above
POSTERIOR_EDGES = {
    "< 0.5": (0, 0.5),
    "0.5–0.9": (0.5, 0.9),
    "0.9–0.99": (0.9, 0.99),
    "0.99–0.999": (0.99, 0.999),
    "≥ 0.999": (0.999, 2),
}
POSTERIOR_CONFIGS = {
    "Bayesian, uniform prior": "bayes_uniform",
    "Bayesian, edge-length prior": "bayes_edge",
    "Bayesian, ancient": "bayes_ancient",
    "Bayesian, ancient, transversions only": "bayes_ancient_tv",
}
#: Rows taken out of a dataset's calls.tsv after its summaries and posterior table were
#: made (VALIDATION_TESTING.md, "Reproducing the concordance results")
OMITTED_ROWS = {"aadr_v66p1": 18}
#: sha256 of the sample column of the rows that remain, sorted, one sample a line. It
#: says which rows are there without naming any, and a re-run on the same release keeps it.
REMAINING_SAMPLES = {
    "aadr_v66p1": "559aa492b42d7998d5ab9195c38df01c6c1b10dc31f940200aa52b84d8ececa7"
}
#: Datasets whose posterior table is read from counts frozen beside calls.tsv
FROZEN = sorted(d for d in set(DATASETS.values()) if (RESULTS / d / "reliability.json").exists())


def _calls(dataset: str) -> list[dict]:
    with (RESULTS / dataset / "calls.tsv").open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _recount(calls: list[dict]) -> dict[str, dict[str, dict[str, int]]]:
    """Men, exact and other-lineage calls per configuration and posterior bin, from the rows.

    Counted here, not by the renderer, so the two check each other.
    """
    counts: dict[str, dict[str, dict[str, int]]] = {}
    for config in POSTERIOR_CONFIGS.values():
        for label, (low, high) in POSTERIOR_EDGES.items():
            group = [
                r[f"{config}.relation"]
                for r in calls
                if r.get(f"{config}.posterior") and low <= float(r[f"{config}.posterior"]) < high
            ]
            if group:
                counts.setdefault(config, {})[label] = {
                    "men": len(group),
                    "exact": group.count("exact"),
                    "incompatible": group.count("incompatible"),
                }
    return counts


def _posterior_counts(dataset: str) -> dict[str, dict[str, dict[str, int]]]:
    """The counts the dataset's posterior table shows: frozen where there is a file."""
    if dataset in FROZEN:
        return _json(dataset, "reliability.json")["configs"]
    return _recount(_calls(dataset))


def test_the_aadr_posterior_table_is_frozen() -> None:
    assert "aadr_v66p1" in FROZEN


@pytest.mark.parametrize("dataset", sorted(set(DATASETS.values())))
def test_published_tables_are_what_the_script_renders(dataset) -> None:
    """docs/validation/<dataset>.md is `render_validation.py summary.json --attainable ...`.

    The posterior table comes from reliability.json where the dataset has one, and from
    the rows of calls.tsv where it does not.
    """
    script = _renderer()
    rendered = script.render(_json(dataset, "summary.json"))
    rendered += "\n" + script.render_attainable(_json(dataset, "summary_attainable.json"))
    men = _json(dataset, "summary.json")["n_samples"]
    counts = script.load_reliability(RESULTS / dataset / "calls.tsv", men)
    assert ("run_commit" in counts) == (dataset in FROZEN)
    rendered += "\n" + script.render_reliability_counts(counts)

    assert (
        REPO / "docs" / "validation" / f"{dataset}.md"
    ).read_text() == rendered, (
        f"docs/validation/{dataset}.md is out of date: run scripts/render_validation.py"
    )


@pytest.mark.parametrize("dataset", sorted(set(DATASETS.values())))
def test_reliability_table_counts_are_the_calls(dataset) -> None:
    """Each men count and share in the rendered posterior table is its dataset's counts:
    recounted from calls.tsv, or the frozen ones where the dataset has them."""
    counts = _posterior_counts(dataset)
    text = (REPO / "docs" / "validation" / f"{dataset}.md").read_text()
    section = text.split("## Agreement with the labels by the reported posterior")[1]
    checked = 0
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip("|").split("|")]
        if line.startswith("|") and cells[0] in POSTERIOR_CONFIGS and cells[1] in POSTERIOR_EDGES:
            group = counts[POSTERIOR_CONFIGS[cells[0]]][cells[1]]
            assert cells[2] == f"{group['men']:,}", line
            assert cells[3].startswith(_pct(group["exact"] / group["men"])), line
            assert cells[4].startswith(_pct(group["incompatible"] / group["men"])), line
            checked += 1
    assert checked == sum(len(bins) for bins in counts.values()) >= 4


@pytest.mark.parametrize("dataset", FROZEN)
def test_frozen_posterior_counts_cover_the_rows_that_remain(dataset) -> None:
    """calls.tsv is the summary's men less the rows taken out, and reliability.json still
    counts them all.

    A re-run copied over results/ puts the rows back, and a frozen file made again from
    the shorter calls.tsv drops them from the table: either fails here. So do other rows
    taken out in their place (the remaining samples are pinned by a hash), and frozen
    counts changed along with the page (their totals are the summary's).
    """
    frozen = _json(dataset, "reliability.json")
    calls = _calls(dataset)
    summary = _json(dataset, "summary.json")
    men = summary["n_samples"]
    omitted = OMITTED_ROWS[dataset]

    assert frozen["n_rows"] == men
    # summaries copied in from a new run, with the counts not frozen again, differ here
    assert frozen["run_commit"] == summary["commit"]
    assert len(calls) == men - omitted
    samples = "\n".join(sorted(r["sample"] for r in calls))
    assert hashlib.sha256(samples.encode()).hexdigest() == REMAINING_SAMPLES[dataset]
    for config, bins in frozen["configs"].items():
        scored = summary["results"][config]["all"]["counts"]
        for key in ("exact", "incompatible"):
            assert sum(group[key] for group in bins.values()) == scored[key], (config, key)
    remaining = _recount(calls)
    assert set(remaining) == set(frozen["configs"])
    for config, bins in frozen["configs"].items():
        assert set(remaining[config]) <= set(bins)
        for label, group in bins.items():
            now = remaining[config].get(label, dict.fromkeys(group, 0))
            for key, count in group.items():
                assert now[key] <= count, (config, label, key)
        gone = sum(g["men"] for g in bins.values()) - sum(
            g["men"] for g in remaining[config].values()
        )
        assert 0 <= gone <= omitted, config


# The G2 sweep's counts are not percentages, so the scans above don't see them. Each
# sentence the docs quote is built from the raw counts in results/simulation/g2_sweep.json
# and must appear. "Off lineage" is the incompatible column; "calls" are men with a call.
def _sweep_sentences() -> dict[str, list[str]]:
    sweep = json.loads((RESULTS / "simulation" / "g2_sweep.json").read_text())
    men = sweep["men"]
    cells = {cell["id"]: cell["counts"] for cell in sweep["cells"]}
    for counts in cells.values():
        for row in counts.values():
            assert sum(row.values()) == men, row

    def off(cell: str, config: str) -> int:
        return cells[cell][config]["incompatible"]

    def calls(cell: str, config: str) -> int:
        return men - cells[cell][config]["no_call"]

    def on(cell: str, config: str) -> int:
        row = cells[cell][config]
        return row["exact"] + row["ancestor"] + row["descendant"]

    def gq(error: str, config: str, quality: str) -> int:
        return off(f"sparse_error{error}_damage0.05_{quality}", config)

    sparse_sentence = (
        f"the heuristic called the wrong lineage for {off('ultra_sparse_floor1', 'Heuristic')} "
        f"of {men} men at a floor of 1, and for {off('ultra_sparse_floor3', 'Heuristic')} of "
        f"its {calls('ultra_sparse_floor3', 'Heuristic')} calls at a floor of 3, while "
        f"{on('ultra_sparse_floor1', 'Bayesian')} of `--bayesian`'s "
        f"{calls('ultra_sparse_floor1', 'Bayesian')} calls at a floor of 1 and "
        f"{on('ultra_sparse_floor3', 'Bayesian')} of its {calls('ultra_sparse_floor3', 'Bayesian')} "
        f"at a floor of 3 stayed on the lineage"
    )
    # GQ 99 counts as much as no GQ (M4), so the sweep's GQ 99 cells must equal its GQ-less ones
    for error in ("0.002", "0.01"):
        for config in ("Bayesian", "Bayesian, ancient"):
            assert gq(error, config, "gq99") == gq(error, config, "nogq"), (error, config)
    gq_sentence = (
        f"put {gq('0.002', 'Bayesian', 'nogq')} of {men} men on the wrong lineage with or "
        f"without GQ 99 ({gq('0.01', 'Bayesian', 'nogq')} at an error rate of one in a hundred); "
        f"with `--ancient`, {gq('0.002', 'Bayesian, ancient', 'nogq')} and "
        f"{gq('0.01', 'Bayesian, ancient', 'nogq')} (at one in 500 and one in a hundred)"
    )
    trouble_gq = (
        f"plain `--bayesian` put {gq('0.01', 'Bayesian', 'nogq')} of {men} men on the wrong lineage"
    )
    return {
        "src/yallhap/skill/references/troubleshooting.md": [sparse_sentence, trouble_gq],
        "docs/output.md": [gq_sentence],
        "src/yallhap/skill/references/reading-output.md": [gq_sentence],
    }


@pytest.mark.parametrize(
    ("name", "sentence"), [(n, s) for n, ss in _sweep_sentences().items() for s in ss]
)
def test_simulation_sweep_counts_are_the_json_values(name, sentence) -> None:
    assert sentence in _flat(name)


# The 2.2 regeneration's figures in the CHANGELOG and Decision 20 are counts, not
# percentages, so each sentence is built here from the results files and must appear.
BUILD_ORDER = ("grch37", "grch38", "t2t")  # the docs list builds as GRCh37, GRCh38, T2T


def _span(values: list[int]) -> str:
    """'4-6', or '5' when every build agrees."""
    low, high = min(values), max(values)
    return str(low) if low == high else f"{low}-{high}"


def _three(values: list[int]) -> str:
    return f"{values[0]}, {values[1]} and {values[2]}"


def _regeneration_sentences() -> dict[str, list[str]]:
    # The release these sentences describe; both have since been rerun
    batch = json.loads((RESULTS / "simulation" / "sim_tier_batch_2.2.json").read_text())
    grid = json.loads((RESULTS / "simulation" / "sim_tier_grid_2.2.json").read_text())
    sweep = json.loads((RESULTS / "simulation" / "g2_sweep.json").read_text())
    branch = json.loads((RESULTS / "simulation" / "b6c_branch_sweep.json").read_text())
    men, full = batch["men"], batch["full_coverage_men"]

    def per_build(scenario: str, config: str, relation: str) -> list[int]:
        return [batch["cells"][f"{b}|{scenario}|{config}"][relation] for b in BUILD_ORDER]

    anc_off = per_build("non_udg", "Bayesian, ancient", "incompatible")
    m3 = (
        f"it puts {_span(anc_off)} of {men} men on another lineage and is exact for "
        f"{_span(per_build('non_udg', 'Bayesian, ancient', 'exact'))}; of the rest, "
        f"{_span(per_build('non_udg', 'Bayesian, ancient', 'ancestor'))} are called above the "
        f"true node and {_span(per_build('non_udg', 'Bayesian, ancient', 'descendant'))} below "
        f"it (plain `--bayesian` at 15% damage: "
        f"{_span(per_build('non_udg', 'Bayesian', 'incompatible'))} of {men} on another lineage)"
    )
    plain_full = per_build("modern_full", "Bayesian", "exact")
    floor = (
        f"is exact for {_three(per_build('modern_full', 'Bayesian, ancient', 'exact'))} of "
        f"{full} simulated men (GRCh37, GRCh38, T2T) against {plain_full[0]} for plain mode"
    )
    heur_full = per_build("modern_full", "Heuristic, ancient", "exact")
    heur_exact = per_build("non_udg", "Heuristic, ancient", "exact")
    plain_off = _span(per_build("non_udg", "Heuristic", "incompatible"))
    plain_exact = _span(per_build("non_udg", "Heuristic", "exact"))
    h1b = (
        f"exact for as many men as the plain heuristic on each build ({_three(heur_full)} of "
        f"{full})"
    )
    h1b_sparse = (
        f"At 10% of sites with 15% damage it puts no man on another lineage (plain heuristic: "
        f"{plain_off} of {men}) and is exact for {_span(heur_exact)} of {men} (plain: {plain_exact})"
    )
    alone = branch["runs"]["0f786a1"]["cells"]["full|e0.001"]
    b6c_alone = (
        f"alone it was exact for {alone['r0.05']['exact']} of "
        f"{sum(alone['r0.05'].values())} men against {alone['heuristic']['exact']}"
    )

    # The claims these sentences rest on are test_the_regeneration_claims_hold's; when one
    # fails, the sentences are built from "?" so they fail too, and collection still works
    wrong = _confident_wrong_cells(grid)
    key, cell = wrong[0] if wrong else ("?|f0_e0_d0_gq99|?", _UNKNOWN)
    f, e, d, _ = key.split("|")[1].split("_")
    pooled = _pooled(grid)
    plain = pooled.get("grch38|pooled_gq99|Bayesian", _UNKNOWN)
    plain_wrong, plain_n = plain["incompatible"], plain["n"]
    share = f"{100 * float(f[1:]):g}% of sites"
    grid_cl = (
        f"one call is confident and wrong: plain `--bayesian` with GQ 99 at {share}, error "
        f"{e[1:]} and {100 * float(d[1:]):g}% damage put {cell['incompatible']} of its "
        f"{cell['n']} calls at posterior >= 0.99 on another lineage. Over every plain GQ 99 cell "
        f"that is {plain_wrong} of {plain_n} such calls, and none with `--ancient` or without GQ"
    )
    grid_tasks = (
        f"one call is confident and wrong: plain `--bayesian`, GQ 99, {share}, error {e[1:]}, "
        f"{100 * float(d[1:]):g}% damage, {cell['incompatible']} of {cell['n']} calls at "
        f"posterior >= 0.99 off lineage ({plain_wrong} of {plain_n} over every plain GQ 99 cell)"
    )
    g2 = {c["id"]: c["counts"] for c in sweep["cells"]}["sparse_error0.002_damage0.05_gq99"]
    g2_cl = (
        f"plain `--bayesian` puts {g2['Bayesian']['incompatible']} of {sweep['men']} men on "
        f"another lineage with or without GQ 99"
    )
    h1b_tasks = (
        f"heuristic `--ancient` at full coverage is exact for {_three(heur_full)} of {full} men "
        f"(GRCh37, GRCh38, T2T), as many as the plain heuristic; at 10% of sites with 15% damage "
        f"it puts 0 of {men} off lineage (plain {plain_off}) and is exact for {_span(heur_exact)} "
        f"(plain {plain_exact})"
    )
    return {
        "CHANGELOG.md": [m3, floor, h1b, h1b_sparse, b6c_alone, grid_cl, g2_cl, *_gate_rule()[0]],
        "docs/review/2026-12-11/TASKS-2.2.md": [h1b_tasks, grid_tasks, *_gate_rule()[1]],
    }


_UNKNOWN = {"incompatible": "?", "n": "?"}


def _confident_wrong_cells(grid: dict) -> list[tuple[str, dict]]:
    return [
        (k, v["incompatible_at"]["0.99"])
        for k, v in grid["cells"].items()
        if "|Bayesian" in k and v["incompatible_at"]["0.99"]["incompatible"]
    ]


def _pooled(grid: dict) -> dict[str, dict]:
    return {g["cell"]: g for g in grid["gates"] if g["name"] == "pooled_incompatible_at_0.99"}


def _seed_runs() -> dict[str, dict]:
    seven = json.loads((RESULTS / "simulation" / "sim_tier_grid_2.2.json").read_text())
    others = json.loads((RESULTS / "simulation" / "grid_gate_seeds.json").read_text())["seeds"]
    return {"7": seven, **others}


def _wrong_at_seed(run: dict) -> tuple[list[dict], list[dict]]:
    gates = run["gates"]
    cells = [g for g in gates if g["name"] == "incompatible_at_0.99" and g["incompatible"]]
    pools = [g for g in gates if g["name"] == "pooled_incompatible_at_0.99" and g["incompatible"]]
    return cells, pools


def _sim_tier():
    spec = importlib.util.spec_from_file_location("sim_tier_rule", REPO / "scripts/sim_tier.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _gate_rule() -> tuple[list[str], list[str]]:
    """The grid gate's rule (Decision 21) as the CHANGELOG and TASKS state it, from sim_tier's
    constants, and the seeds behind it from the committed gate records."""
    st = _sim_tier()
    p, floor, limit = (
        st.POOLED_P_VALUE,
        st.MIN_INCOMPATIBLE_AT_99_IN_A_CELL,
        st.MAX_INCOMPATIBLE_AT_99,
    )
    percent = f"{100 * limit:g}%"
    changelog = [
        f"at P < {p:g}, and a cell fails only with at least {floor} such calls and more than "
        f"{percent} of its confident calls"
    ]

    def fails_from(alpha: float, n: int = 800) -> int:
        return next(k for k in range(n + 1) if st.binomial_tail(k, n, limit) < alpha)

    runs = _seed_runs()
    seven = runs["7"]
    p7, p11 = (_wrong_at_seed(runs[s])[1] or [_UNKNOWN] for s in ("7", "11"))
    cells = sum(1 for g in seven["gates"] if g["name"] == "incompatible_at_0.99")
    tasks = [
        f"seed 7 and seed 11 each had one such cell of {cells} ({p7[0]['incompatible']} of "
        f"{p7[0]['n']} and {p11[0]['incompatible']} of {p11[0]['n']} calls over their "
        f"configuration), seed 13 none",
        f"at P < {p:g} (`POOLED_P_VALUE`); a cell fails only with at least {floor} such calls "
        f"(`MIN_INCOMPATIBLE_AT_99_IN_A_CELL`) and more than {percent}",
        f"at about 800 confident calls it fails from {fails_from(p)} wrong calls "
        f"({fails_from(p) / 800:.2%}), at 0.01 from {fails_from(0.01)}",
        "Under it the grid at seeds 7, 11 and 13 passes every gate",
    ]
    return changelog, tasks


@pytest.mark.parametrize(
    ("name", "sentence"), [(n, s) for n, ss in _regeneration_sentences().items() for s in ss]
)
def test_regeneration_figures_are_the_json_values(name, sentence) -> None:
    assert sentence in _flat(name)


def test_the_regeneration_claims_hold() -> None:
    """What the regenerated sentences say beyond their figures: "21 gates, all passed", "as
    many as the plain heuristic", "no man on another lineage", "one call", "none with
    `--ancient` or without GQ", and the seeds behind Decision 21."""
    now = json.loads((RESULTS / "sim_tier_batch.json").read_text())
    batch = json.loads((RESULTS / "simulation" / "sim_tier_batch_2.2.json").read_text())
    for run in (now, batch):
        assert len(run["gates"]) == 21 and all(g["passed"] for g in run["gates"])

    def per_build(scenario: str, config: str, relation: str) -> list[int]:
        return [batch["cells"][f"{b}|{scenario}|{config}"][relation] for b in BUILD_ORDER]

    assert len(set(per_build("modern_full", "Bayesian", "exact"))) == 1
    heuristic_full = per_build("modern_full", "Heuristic", "exact")
    assert per_build("modern_full", "Heuristic, ancient", "exact") == heuristic_full
    assert set(per_build("non_udg", "Heuristic, ancient", "incompatible")) == {0}

    runs = _seed_runs()
    grid = runs["7"]
    assert grid["passed"] and all(g["passed"] for g in grid["gates"])
    wrong = _confident_wrong_cells(grid)
    assert len(wrong) == 1 and wrong[0][0].endswith("_gq99|Bayesian"), wrong
    others = {c: g for c, g in _pooled(grid).items() if c != "grch38|pooled_gq99|Bayesian"}
    assert {g["incompatible"] for g in others.values()} == {0}

    assert all(run["passed"] for run in runs.values())
    (c7, p7), (c11, p11), (c13, _) = (_wrong_at_seed(runs[s]) for s in ("7", "11", "13"))
    assert len(c7) == len(c11) == len(p7) == len(p11) == 1 and not c13
    assert c7[0]["incompatible"] == c11[0]["incompatible"] == 1


# docs/validation/simulation.md holds simulate_calls.py's tables; the guide, the skill and
# the CHANGELOG quote counts from them, so each quoted sentence is built from those tables
SIM_COLUMNS = ("exact", "ancestor", "descendant", "incompatible", "no_call")


def _simulation_tables() -> dict[str, dict[str, dict[str, int]]]:
    tables: dict[str, dict[str, dict[str, int]]] = {}
    scenario = None
    for line in _text("docs/validation/simulation.md").splitlines():
        if line.startswith("## "):
            scenario = line[3:].split(":")[0]
            tables[scenario] = {}
        elif scenario and line.startswith("| ") and line.split("|")[2].strip().isdigit():
            cells = [c.strip() for c in line.strip("|").split("|")]
            tables[scenario][cells[0]] = dict(zip(SIM_COLUMNS, map(int, cells[1:]), strict=True))
    return tables


def _simulation_sentences() -> dict[str, list[str]]:
    t = _simulation_tables()

    def off(scenario: str, config: str) -> int:
        return t[scenario][config]["incompatible"]

    def exact(scenario: str, config: str) -> int:
        return t[scenario][config]["exact"]

    b, ba, h, ha = "Bayesian", "Bayesian, ancient", "Heuristic", "Heuristic, ancient"
    most_exact = max(exact(s, ha) for s in t)
    guide_rows = [
        f"| 15% (untreated) | `--bayesian` | {exact('adna_nonudg', b)} | {off('adna_nonudg', b)} |",
        f"| | `--ancient --bayesian` | {exact('adna_nonudg', ba)} | {off('adna_nonudg', ba)} |",
        f"| | `--ancient` (heuristic) | {exact('adna_nonudg', ha)} | {off('adna_nonudg', ha)} |",
        f"| 2% (UDG-treated) | `--bayesian` | {exact('adna_udg', b)} | {off('adna_udg', b)} |",
        f"| | `--ancient --bayesian` | {exact('adna_udg', ba)} | {off('adna_udg', ba)} |",
        f"| | `--ancient` (heuristic) | {exact('adna_udg', ha)} | {off('adna_udg', ha)} |",
    ]
    heuristic = (
        "Heuristic `--ancient` put no man on another lineage in any condition; the plain "
        f"heuristic put {off('adna_nonudg', h)} there at 15% damage"
    )
    return {
        "docs/validation/simulation.md": [
            f"calls from {off('adna_nonudg', b)} men to 0 at 15% damage, and at 2% damage put "
            f"{off('adna_udg', ba)} man there against none. With 2% of sites called it cut them "
            f"from {off('adna_sparse', b)} to {off('adna_sparse', ba)}, and cut exact calls from "
            f"{exact('adna_sparse', b)} to {exact('adna_sparse', ba)}",
            heuristic,
        ],
        "docs/guide.md": [
            *guide_rows,
            f"`--ancient` cut wrong-lineage calls from {off('adna_nonudg', b)} men to 0",
            f"it put {off('adna_udg', ba)} man on another lineage against none",
            f"it cut them from {off('adna_sparse', b)} men to {off('adna_sparse', ba)} with "
            f"`--bayesian`, and exact calls fell from {exact('adna_sparse', b)} to "
            f"{exact('adna_sparse', ba)}",
            heuristic,
            f"At 15% damage `--ancient --bayesian` put none there either, and was exact for "
            f"{exact('adna_nonudg', ba)} men against the heuristic's {exact('adna_nonudg', ha)}",
        ],
        "src/yallhap/skill/SKILL.md": [
            f"put no man on another lineage, against {off('adna_nonudg', b)} for `--bayesian` "
            f"alone; with 2% of sites called, {off('adna_sparse', ba)} against "
            f"{off('adna_sparse', b)}",
            f"with 2% damage `--ancient` put {off('adna_udg', ba)} of 80 men on another lineage, "
            "against none without it",
            f"reached the exact node for at most {most_exact} of 80",
        ],
        "src/yallhap/skill/references/ancient-dna.md": [
            f"this put no man on another lineage, against {off('adna_nonudg', b)} for "
            f"`--bayesian` alone. With only 2% of sites called it put {off('adna_sparse', ba)} "
            f"there, against {off('adna_sparse', b)}",
            f"`--ancient` put {off('adna_udg', ba)} of 80 men on another lineage, against none "
            f"without it, and reached the exact node less often ({exact('adna_udg', ba)} "
            f"against {exact('adna_udg', b)})",
            f"reached the exact node for at most {most_exact} of 80",
        ],
        "CHANGELOG.md": [
            f"wrong-lineage calls from {off('adna_nonudg', b)} of 80 men to 0 in that run; with "
            f"2% of sites called, from {off('adna_sparse', b)} to {off('adna_sparse', ba)}; with "
            f"2% damage it put {off('adna_udg', ba)} man there against none",
        ],
    }


@pytest.mark.parametrize(
    ("name", "sentence"), [(n, s) for n, ss in _simulation_sentences().items() for s in ss]
)
def test_simulation_figures_are_the_tables_values(name, sentence) -> None:
    assert sentence in _flat(name)


def test_the_simulation_wordings_hold_for_the_tables() -> None:
    """The quoted sentences say "80 men", "none" and "no man" where the tables do."""
    t = _simulation_tables()
    assert set(t) == {"adna_udg", "adna_nonudg", "adna_sparse"}
    assert {sum(row.values()) for rows in t.values() for row in rows.values()} == {80}
    off = {s: {c: row["incompatible"] for c, row in rows.items()} for s, rows in t.items()}
    assert off["adna_udg"]["Bayesian"] == 0 and off["adna_nonudg"]["Bayesian, ancient"] == 0
    assert all(rows["Heuristic, ancient"] == 0 for rows in off.values())


# C5's summary before G11 (results/downsample_agreement/summary.json at 5b62c71)
C5_BEFORE_G11 = "987a961c03347ed2ead61abcc288e4adb5204096"
# The run after it, released with 2.2.0
C5_2_2 = "84ae5ce70ccdec8d540541741b3345c647b809e0"


def _c5_major_clade(summary: dict, engine: str) -> str:
    return f"{100 * summary['results'][engine]['1000']['same_major_clade']['value']:.1f}%"


def test_c5s_before_and_after_g11_figures_are_the_records() -> None:
    """G11's CHANGELOG entry compares the run before G11 with the run after it, released
    with 2.2.0. Both come from their blobs in the history."""
    before_raw = read_git_object(C5_BEFORE_G11)
    before = json.loads(before_raw)
    after = json.loads(read_git_object(C5_2_2))
    assert before["commit"].startswith("21a178b") and before["men"] == after["men"]
    assert before["results"]["bayesian"] == after["results"]["bayesian"]
    old, new = _c5_major_clade(before, "heuristic"), _c5_major_clade(after, "heuristic")
    above = {
        arm: f"{100 * before['results']['heuristic'][arm]['above_major_clade']['value']:.1f}%"
        for arm in ("300", "1000")
    }
    changelog = (
        f"{above['1000']} of the heuristic's draws stopped on the man's lineage above his major "
        f"clade, against {above['300']} at 300, and "
        f"{old} reached the major clade of the man's own full-coverage call, against "
        f"{_c5_major_clade(before, 'bayesian')} for the Bayesian engine (C5's summary before "
        f"this change, git blob `{C5_BEFORE_G11[:12]}`). Re-run on the same men after it, "
        f"{new} reach it"
    )
    assert changelog in _flat("CHANGELOG.md")


def test_the_down_sampling_page_compares_the_2_2_run_with_the_committed_one() -> None:
    before = json.loads(read_git_object(C5_2_2))
    after = json.loads((RESULTS / "downsample_agreement" / "summary.json").read_text())
    assert before["commit"].startswith("fa790da") and before["men"] == after["men"]

    def share(summary: dict, arm: str, measure: str) -> str:
        return f"{100 * summary['results']['bayesian'][arm][measure]['value']:.1f}%"

    page = (
        f"Its Bayesian engine left the lineage of the man's own full-coverage call in "
        f"{share(before, '100', 'off_lineage')} of draws at 100 sites, against this run's "
        f"{share(after, '100', 'off_lineage')}, and matched that call exactly at 1,000 sites in "
        f"{share(before, '1000', 'exact')}, against this run's {share(after, '1000', 'exact')}."
    )
    text = _flat("docs/validation/downsample_agreement.md")
    assert page in text and f"git blob `{C5_2_2}`" in text


def _golden_rows(text: str) -> dict[tuple[str, ...], dict[str, str]]:
    return {
        (r["build"], r["scenario"], r["man"], r["target"], r["config"]): r
        for r in csv.DictReader(io.StringIO(text), delimiter="\t")
    }


# Each time the golden was regenerated, oldest first: the calls that changed, and why
GOLDEN_CHANGES = (
    "golden_ybrowse_2026-12-14.json",
    "golden_posterior_floor.json",
    "golden_tie_rule.json",
)


def _golden_before(name: str) -> str:
    """The golden a change record started from, checked against its sha256."""
    named = json.loads((RESULTS / "simulation" / name).read_text())["previous_golden"]
    raw = read_git_object(named["git_blob"])
    assert hashlib.sha256(raw).hexdigest() == named["sha256"]
    return raw.decode()


@pytest.mark.parametrize("index", range(len(GOLDEN_CHANGES)), ids=GOLDEN_CHANGES)
def test_the_golden_change_record_is_every_change_from_the_previous_golden(index: int) -> None:
    """A record lists each golden call that differs from the golden before it, with that
    golden's call, and no other. The next record starts from its golden; the last one's is
    the golden in use."""
    record = json.loads((RESULTS / "simulation" / GOLDEN_CHANGES[index]).read_text())
    old = _golden_rows(_golden_before(GOLDEN_CHANGES[index]))
    if index + 1 < len(GOLDEN_CHANGES):
        new = _golden_rows(_golden_before(GOLDEN_CHANGES[index + 1]))
    else:
        new = _golden_rows((RESULTS / "sim_tier_golden.tsv").read_text())
    assert set(old) == set(new) and len(new) == record["golden_calls"]
    differ = {
        k: (old[k]["called"], old[k]["relation"], new[k]["called"], new[k]["relation"])
        for k in new
        if (old[k]["called"], old[k]["relation"]) != (new[k]["called"], new[k]["relation"])
    }
    listed = {
        (c["build"], c["scenario"], str(c["man"]), c["target"], c["config"]): (
            c["old_call"],
            c["old_relation"],
            c["new_call"],
            c["new_relation"],
        )
        for c in record["changes"]
    }
    assert listed == differ


def _golden_change_sentence() -> str:
    """CHANGELOG's account of the golden calls YBrowse's 2026-12-14 file moved."""
    record = json.loads((RESULTS / "simulation" / "golden_ybrowse_2026-12-14.json").read_text())
    changes = record["changes"]
    # The golden that record made: the one the next record started from
    golden = _golden_rows(_golden_before(GOLDEN_CHANGES[1]))
    assert len(golden) == record["golden_calls"]
    for c in changes:  # the record's new calls are that golden's
        row = golden[(c["build"], c["scenario"], str(c["man"]), c["target"], c["config"])]
        assert (row["called"], row["relation"]) == (c["new_call"], c["new_relation"])
    deeper = [c for c in changes if c["old_relation"] == c["new_relation"] == "ancestor"]
    up = [c for c in changes if (c["old_relation"], c["new_relation"]) == ("exact", "ancestor")]
    off = [c for c in changes if c["new_relation"] == "incompatible"]
    assert len(deeper) + len(up) + len(off) == len(changes) and len(up) == 1
    assert (up[0]["scenario"], up[0]["config"]) == ("udg", "Bayesian, ancient")
    assert {(c["scenario"], c["config"]) for c in off} == {
        ("non_udg", "Bayesian"),
        ("non_udg", "Bayesian, ancient"),
    }
    assert len({c["man"] for c in off}) == 1 and {c["old_call"] for c in off} == {
        off[0]["old_call"]
    }
    names = {"grch37": "GRCh37", "grch38": "GRCh38", "t2t": "T2T"}
    builds = " and ".join(names[b] for b in BUILD_ORDER if b in {c["build"] for c in changes})
    return (
        f"{len(changes)} of the simulation tier's {record['golden_calls']:,} golden calls change "
        f"(`results/sim_tier_golden.tsv`), all on {builds}: "
        f"{len(deeper)} stay above the true node at another depth; one exact call "
        f"({names[up[0]['build']]}, UDG-treated, man {up[0]['man']}, `--ancient --bayesian`, "
        f"{up[0]['old_call']}) becomes {up[0]['new_call']} above it; and "
        f"{names[off[0]['build']]}'s non-UDG man {off[0]['man']} ({off[0]['target']}) leaves his "
        f"lineage under both Bayesian configurations, {off[0]['old_call']} becoming "
        f"{off[0]['new_call']}"
    )


def test_the_golden_changes_are_the_records() -> None:
    assert _golden_change_sentence() in _flat("CHANGELOG.md")


def _g11_cost_sentence() -> str:
    """G11's B6c costs: the release record's run (ac0384b) against the last before G11."""
    runs = json.loads((RESULTS / "simulation" / "b6c_branch_sweep.json").read_text())["runs"]
    before, after = runs["659c3ad"]["cells"], runs["ac0384b"]["cells"]

    def off(cells: dict, cell: str, rule: str) -> int:
        return cells[cell][rule].get("incompatible", 0)

    def pairs(rule: str, cells: list[str]) -> list[tuple[int, int]]:
        return [(off(before, c, rule), off(after, c, rule)) for c in cells]

    def more(p: list[tuple[int, int]]) -> str:
        rises = [b - a for a, b in p]
        return f"{min(rises)} to {max(rises)} more"

    high = ["f10|e0.05", "f2|e0.05", "f10|e0.1", "f2|e0.1"]
    ancient, plain = pairs("r0.05", high), pairs("heuristic", high)
    (low,) = pairs("heuristic", ["f10|e0.01"])
    (udg,) = pairs("heuristic", ["non_udg"])
    # G11's prototype ran the same rule on YBrowse's earlier file
    prototype = json.loads(
        (RESULTS / "simulation" / "g11_prototype" / "b6c_final.json").read_text()
    )
    from_file = udg[1] - prototype["non_udg"]["heuristic"].get("incompatible", 0)
    men = sum(after["f10|e0.05"]["heuristic"].values())
    udg_men = sum(after["non_udg"]["heuristic"].values())
    a = [f"{x} to {y}" for x, y in ancient]
    return (
        f"heuristic `--ancient` puts {more(ancient)} of {men} there (10% of sites at 0.05: "
        f"{a[0]}; 2% at 0.05: {a[1]}; 10% at 0.10: {a[2]}; 2% at 0.10: {a[3]}) and the plain "
        f"heuristic {more(plain)} ({', '.join(f'{x} to {y}' for x, y in plain)}), and also "
        f"{low[1] - low[0]} more at 10% of sites and error 0.01 ({low[0]} to {low[1]}) and "
        f"{udg[1] - udg[0]} more of {udg_men} in the damaged non-UDG cell ({udg[0]} to {udg[1]}, "
        f"{from_file} of them from the newer YBrowse file)"
    )


def test_g11s_costs_are_the_release_records() -> None:
    assert _g11_cost_sentence() in _flat("CHANGELOG.md")


def test_the_seed_runs_have_no_ece_gate() -> None:
    """Seeds 11 and 13 ran with --no-grid-baseline: ECE at another seed has no baseline."""
    record = json.loads((RESULTS / "simulation" / "grid_gate_seeds.json").read_text())
    assert "--no-grid-baseline" in record["tool"]
    assert "no ECE gate" in record["description"]
    for seed, run in record["seeds"].items():
        assert run["grid_baseline"] is None, seed
        assert not [g for g in run["gates"] if g["name"] == "ece_not_regressed"], seed
        names = {g["name"] for g in run["gates"]}
        assert names == {"incompatible_at_0.99", "pooled_incompatible_at_0.99"}, seed


def test_2_0_figures_are_the_release_s() -> None:
    """The "from" figures quoted in the docs are what the v2.0.0 results recorded."""
    raw = read_git_object("v2.0.0:results/aadr_v66p1/summary.json")
    rates = json.loads(raw)["results"]
    keys = {"exact": "exact", "other_lineage": "incompatible", "no_call": "no_call"}
    for (config, metric), quoted in AADR_2_0.items():
        assert _pct(rates[config]["all"]["rates"][keys[metric]]) == quoted
