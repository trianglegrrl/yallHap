#!/usr/bin/env python3
"""
Render a validation summary.json (scripts/validate_concordance.py) as Markdown,
or a summary_attainable.json (scripts/score_attainable.py) as its own table.

Published tables are generated from the results, not edited by hand (C8). With --calls
it appends the posterior table, counted from the rows of calls.tsv when it has a row
for every man the summary counts. Where rows have been taken out of calls.tsv, the table
is read from the counts frozen beside it in reliability.json, if they are of as many
rows as the summary counts men; otherwise it is an error.

Example:
    python scripts/render_validation.py results/aadr_v66p1/summary.json \\
        > docs/validation/aadr_v66p1.md
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections.abc import Sequence
from pathlib import Path

import click

from yallhap.stats import wilson_interval

RELATIONS = ("exact", "ancestor", "descendant", "incompatible", "no_call", "on_lineage")
LABELS = {
    "exact": "Exact",
    "ancestor": "Ancestor",
    "descendant": "Descendant",
    "incompatible": "Other lineage",
    "no_call": "No call",
    "on_lineage": "On lineage",
}
CONFIG_NAMES = {
    "heuristic": "Heuristic",
    "heuristic_ancient": "Heuristic, ancient",
    "heuristic_ancient_tv": "Heuristic, ancient, transversions only",
    "bayes_uniform": "Bayesian, uniform prior",
    "bayes_edge": "Bayesian, edge-length prior",
    "bayes_ancient": "Bayesian, ancient",
    "bayes_ancient_tv": "Bayesian, ancient, transversions only",
}


#: Beside a calls.tsv: the posterior table's counts, used when rows have since been removed
FROZEN_RELIABILITY = "reliability.json"

#: Reliability bins of the reported posterior: (lower edge, upper edge, label)
POSTERIOR_BINS = (
    (0.0, 0.5, "< 0.5"),
    (0.5, 0.9, "0.5–0.9"),
    (0.9, 0.99, "0.9–0.99"),
    (0.99, 0.999, "0.99–0.999"),
    (0.999, float("inf"), "≥ 0.999"),
)


def _pct(rate: float | None) -> str:
    return "–" if rate is None else f"{100 * rate:.1f}%"


def _ci(ci: Sequence[float] | None) -> str:
    return "" if not ci else f" ({100 * ci[0]:.1f}–{100 * ci[1]:.1f})"


def _difference_ci(comparison: dict) -> str:
    """Newcombe's interval for a paired difference, in points; a dash for older summaries."""
    low, high = comparison.get("difference_low"), comparison.get("difference_high")
    if low is None or high is None:
        return "–"
    return f"{100 * low:+.1f} to {100 * high:+.1f} pp"


def _bin_order(name: str) -> float:
    return float(name.split("%")[0])


def reference_lines(ref: dict) -> list[str]:
    """
    The bundle, tree and YBrowse files a run read, from its summary's "reference".

    YBrowse serves only its current SNP file, and a bundle lists it by checksum only, so a
    page says which file it used and that it can't be fetched again.
    """
    bundle = ref.get("bundle") or "none"
    lines = [f"- Reference bundle: {bundle} (tree sha256 `{str(ref.get('tree_sha256'))[:12]}`)"]
    files = ref.get("files")
    if files is None:  # summaries before V4 name only the checksums
        files = {n: {"sha256": h} for n, h in ref.get("snp_db_sha256", {}).items() if h}
    snps = {n: f for n, f in files.items() if n.startswith("ybrowse_snps_")}
    for name, entry in snps.items():
        day = str(entry["downloaded"])[:10] if entry.get("downloaded") else None
        when = f"fetched {day}" if day else "download date not recorded"
        lines.append(f"- YBrowse SNP file `{name}`: sha256 `{entry['sha256']}`, {when}")
    if snps:
        lines.append(
            f"- YBrowse serves only its current SNP file, so {'these' if len(snps) > 1 else 'this one'} "
            "can't be fetched again; "
            f"`yallhap download{' --bundle ' + ref['bundle'] if ref.get('bundle') else ''}` "
            "fetches whatever YBrowse serves that day"
        )
    return lines


def render(summary: dict) -> str:
    lines = [f"# Concordance: {summary['dataset']}", ""]
    ref = summary["reference"]
    lines += [
        f"- Labels: {summary['label_source']}",
        *reference_lines(ref),
        f"- yallHap {summary['yallhap_version']}, commit `{str(summary['git_sha'])[:12]}`, "
        f"run {summary['created']} in {summary['runtime_seconds']:,} s",
        f"- Men scored: {summary['n_samples']:,}; excluded: "
        + ", ".join(f"{k.replace('_', ' ')} {v:,}" for k, v in summary["exclusions"].items()),
        f"- Metric: {summary['metric']}. 95% Wilson intervals in brackets.",
        "",
        "The labels come from another tool run on the same data, so these numbers measure",
        "agreement with that tool, not accuracy against an independent truth.",
        "",
        "## All men",
        "",
        "| Configuration | " + " | ".join(LABELS[r] for r in RELATIONS) + " |",
        "|---|" + "---:|" * len(RELATIONS),
    ]
    for config, result in summary["results"].items():
        rates, ci = result["all"]["rates"], result["all"]["ci95"]
        cells = [
            _pct(rates[r]) + (_ci(ci[r]) if r in ("exact", "on_lineage") else "") for r in RELATIONS
        ]
        lines.append(f"| {CONFIG_NAMES.get(config, config)} | " + " | ".join(cells) + " |")

    for measure in ("exact", "incompatible"):
        bins = sorted(
            next(iter(summary["results"].values()))["by_chrY_call_density"], key=_bin_order
        )
        lines += [
            "",
            f"## {LABELS[measure]} by share of chrY sites called",
            "",
            "| Configuration | " + " | ".join(bins) + " |",
            "|---|" + "---:|" * len(bins),
        ]
        ns = next(iter(summary["results"].values()))["by_chrY_call_density"]
        lines.append("| *n* | " + " | ".join(f"{ns[b]['n']:,}" for b in bins) + " |")
        for config, result in summary["results"].items():
            by_bin = result["by_chrY_call_density"]
            cells = [_pct(by_bin[b]["rates"][measure]) for b in bins]
            lines.append(f"| {CONFIG_NAMES.get(config, config)} | " + " | ".join(cells) + " |")

    lines += [
        "",
        "## Paired comparisons",
        "",
        "Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The",
        "95% interval is Newcombe's (method 10) for the paired difference; a dash where the",
        "summary predates it.",
        "",
        "| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for c in summary["comparisons"]:
        lines.append(
            f"| {CONFIG_NAMES.get(c['first'], c['first'])} | "
            f"{CONFIG_NAMES.get(c['second'], c['second'])} | {LABELS[c['measure']]} | "
            f"{c['only_first']:,} | {c['only_second']:,} | {100 * c['difference']:+.1f} pp | "
            f"{_difference_ci(c)} | {c['p_holm']:.2g} |"
        )
    return "\n".join(lines) + "\n"


def render_attainable(summary: dict) -> str:
    n = summary["label_equals_attainable"] + summary["label_deeper_than_attainable"]
    lines = [
        "## Against the deepest node the data can show",
        "",
        f"For {summary['label_deeper_than_attainable']:,} of {n:,} men the label is deeper than",
        "any node with a called site on its path, so no call from this data could match it.",
        "Here each call is scored against that attainable node instead. The last column is",
        "the median number of levels an ancestor call stops short (a dash where there are none).",
        "",
        "| Configuration | " + " | ".join(LABELS[r] for r in RELATIONS) + " | Short by |",
        "|---|" + "---:|" * (len(RELATIONS) + 1),
    ]
    for config, result in summary["results_by_config"].items():
        rates, ci = result["rates"], result["ci95"]
        cells = [
            _pct(rates[r]) + (_ci(ci[r]) if r in ("exact", "on_lineage") else "") for r in RELATIONS
        ]
        deficit = result["median_ancestor_depth_deficit"]
        cells.append("–" if deficit is None else str(abs(deficit)))
        lines.append(f"| {CONFIG_NAMES.get(config, config)} | " + " | ".join(cells) + " |")
    if "off the label's lineage" not in summary.get("metric", ""):
        lines += [
            "",
            "The Descendant, Other lineage and On lineage columns predate a scoring fix in",
            "2.2.0: a call on a sister branch of the label, below the attainable node, was",
            "counted as a descendant. Until these are re-scored, take lineage departures from",
            "the All men table.",
        ]
    return "\n".join(lines) + "\n"


def _share(count: int, n: int) -> str:
    return f"{_pct(count / n)}{_ci(wilson_interval(count, n))}"


def reliability_counts(calls: list[dict]) -> dict:
    """Men, exact and other-lineage calls per configuration and posterior bin, from calls.tsv rows.

    Men with no call are left out, and so are a configuration that reports no posterior
    and a bin with no men.
    """
    columns = [c for c in calls[0] if c.endswith(".posterior") and any(r[c] for r in calls)]
    configs: dict[str, dict[str, dict[str, int]]] = {}
    for column in columns:
        config = column.removesuffix(".posterior")
        called = [r for r in calls if r[column]]
        bins = {}
        for low, high, label in POSTERIOR_BINS:
            group = [r[f"{config}.relation"] for r in called if low <= float(r[column]) < high]
            if group:
                bins[label] = {
                    "men": len(group),
                    "exact": group.count("exact"),
                    "incompatible": group.count("incompatible"),
                }
        configs[config] = bins
    return {"n_rows": len(calls), "configs": configs}


def render_reliability_counts(counts: dict) -> str:
    """Agreement with the labels by the reported posterior, from reliability_counts()."""
    lines = [
        "## Agreement with the labels by the reported posterior",
        "",
        "Men are grouped by the posterior the Bayesian engine reported for its call; men with",
        "no call are left out, and the heuristic reports no posterior. Each cell is the share",
        "of the group's men whose call is exactly the label, or on another lineage than the",
        "label, with a 95% Wilson interval. This is agreement with the published labels,",
        "not accuracy: the labels are another tool's calls. Posteriors are binned as written",
        "to calls.tsv: six decimals from 2.2, four in the files committed before.",
        "",
        "| Configuration | Posterior | Men | Exact | Other lineage |",
        "|---|---|---:|---:|---:|",
    ]
    for config, bins in counts["configs"].items():
        for label, group in bins.items():
            cells = [
                _share(group[relation], group["men"]) for relation in ("exact", "incompatible")
            ]
            lines.append(
                f"| {CONFIG_NAMES.get(config, config)} | {label} | {group['men']:,} | "
                + " | ".join(cells)
                + " |"
            )
    return "\n".join(lines) + "\n"


def render_reliability(calls: list[dict]) -> str:
    """Agreement with the labels by the reported posterior, from calls.tsv rows."""
    return render_reliability_counts(reliability_counts(calls))


def _read_calls(path: Path) -> list[dict]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_reliability(calls: Path, men: int) -> dict:
    """The posterior table's counts for a calls.tsv whose summary counts `men` men.

    The table is of the men the page's other tables count. A calls.tsv with a row for
    each of them is counted, whatever is frozen beside it, so a re-run shows its own
    posteriors. A calls.tsv that rows have been taken out of is not counted: the counts
    in FROZEN_RELIABILITY (freeze_reliability() wrote them) are used if they are of
    `men` rows. Anything else is an error.
    """
    counts = reliability_counts(_read_calls(calls))
    if counts["n_rows"] == men:
        return counts
    path = calls.parent / FROZEN_RELIABILITY
    frozen = json.loads(path.read_text()) if path.exists() else None
    if frozen and frozen.get("n_rows") == men:
        return frozen
    has = f"holds the counts of {frozen.get('n_rows', 0):,} rows" if frozen else "does not exist"
    raise click.ClickException(
        f"{calls} has {counts['n_rows']:,} rows but the summary counts {men:,} men, and "
        f"{path} {has}. The posterior table needs a calls.tsv with a row for every man the "
        "summary counts, or frozen counts of that many rows (--freeze-reliability, run on "
        "the full calls.tsv)."
    )


def freeze_reliability(calls: Path, run_commit: str) -> dict:
    """The posterior table's counts for calls.tsv, with what they were counted from.

    `run_commit` is the commit the run was made at, as its summary.json records it.
    """
    counts = reliability_counts(_read_calls(calls))
    return {
        "what": (
            "Counts behind the table 'Agreement with the labels by the reported posterior': "
            "per configuration and posterior bin, the men with a call, and those whose call is "
            "exactly the label or on another lineage. scripts/render_validation.py renders the "
            "table from this file when the calls.tsv beside it has fewer rows than the men its "
            "summary.json counts and this file counts them all."
        ),
        "n_rows": counts["n_rows"],
        "run_commit": run_commit,
        "calls_sha256": hashlib.sha256(calls.read_bytes()).hexdigest(),
        "configs": counts["configs"],
    }


@click.command()
@click.argument("summary", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--attainable",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="summary_attainable.json to append as a further table.",
)
@click.option(
    "--calls",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help=(
        "calls.tsv to append a posterior table from. If it has fewer rows than SUMMARY "
        "counts men, the table is rendered from the counts frozen in reliability.json "
        "beside it, which must be of as many rows as SUMMARY counts."
    ),
)
@click.option(
    "--freeze-reliability",
    "freeze",
    is_flag=True,
    help=(
        "Count the posterior table from --calls and write the counts beside it as "
        "reliability.json, with the calls.tsv's row count and sha256 and the run's commit "
        "(SUMMARY's). --calls must have a row for every man SUMMARY counts."
    ),
)
def main(summary: Path, attainable: Path | None, calls: Path | None, freeze: bool) -> None:
    """Print SUMMARY as Markdown tables."""
    run = json.loads(summary.read_text())
    text = render(run)
    if attainable:
        text += "\n" + render_attainable(json.loads(attainable.read_text()))
    if freeze:
        if not calls:
            raise click.UsageError("--freeze-reliability needs --calls")
        frozen = calls.parent / FROZEN_RELIABILITY
        counts = freeze_reliability(calls, run["commit"])
        if counts["n_rows"] != run["n_samples"]:
            raise click.ClickException(
                f"{calls} has {counts['n_rows']:,} rows but the summary counts "
                f"{run['n_samples']:,} men: freeze from the full calls.tsv of the run"
            )
        frozen.write_text(json.dumps(counts, indent=2, ensure_ascii=False) + "\n")
        click.echo(f"Wrote {frozen} from the {counts['n_rows']:,} rows of {calls}", err=True)
    if calls:
        counts = load_reliability(calls, run["n_samples"])
        if "run_commit" in counts:
            click.echo(
                f"Posterior table from {calls.parent / FROZEN_RELIABILITY} "
                f"({counts['n_rows']:,} rows, run at {counts['run_commit'][:7]}), not from {calls}",
                err=True,
            )
        text += "\n" + render_reliability_counts(counts)
    click.echo(text, nl=False)


if __name__ == "__main__":
    main()
