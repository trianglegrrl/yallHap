"""
The men, labels and two-depth pairs of the `modern` analysis (scripts/make_modern.py), and
that the committed lists are what the script writes from the released results tables.
"""

from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "harness"
if not (HARNESS / "bench.toml").is_file():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

DATA = HARNESS / "data"
RESULTS = REPO / "results"
NAMES = (
    "modern-phase3.samples",
    "modern-phase3.labels.tsv",
    "modern-g1kg.samples",
    "modern-g1kg.labels.tsv",
    "modern-hgdp.samples",
    "modern-hgdp.labels.tsv",
    "modern-two-depths.pairs.tsv",
)
# men in the file, men with a label that has a node
COUNTS = {"phase3": (1233, 1201), "g1kg": (1199, 1199), "hgdp": (554, 543)}
PUBLIC_ID = re.compile(r"^(HG|NA|HGDP)[0-9]{5}$")  # 1000 Genomes and HGDP ids


def _load() -> ModuleType:
    path = REPO / "scripts" / "make_modern.py"
    spec = importlib.util.spec_from_file_location("make_modern", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # No __pycache__ beside tracked code: a scored run refuses stray files
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = written
    return module


make_modern = _load()

HEADER = "sample\tlabel\tlabel_node\theuristic.call\n"


def _table(folder: Path, rows: list[str], unmapped: int = 0, header: str = HEADER) -> Path:
    """A results folder: calls.tsv and the summary.json that counts the men left out."""
    folder.mkdir(parents=True)
    (folder / "calls.tsv").write_text(header + "".join(f"{row}\n" for row in rows))
    summary = {"n_samples": len(rows), "exclusions": {"label_unmapped": unmapped}}
    (folder / "summary.json").write_text(json.dumps(summary))
    return folder


def _men(path: Path, ids: list[str]) -> Path:
    path.write_text("".join(f"{name}\n" for name in ids))
    return path


def _results(tmp_path: Path) -> Path:
    """Three small tables under the names the script reads."""
    results = tmp_path / "results"
    _table(results / "1kg_phase3", ["A1\tR-L21\tR-L21\tx", "A2\tI-M253\tI-Z58\tx"], unmapped=1)
    _table(results / "gnomad_v312_1kg", ["A1\tR-L21\tR-L21\tx"])
    _table(results / "gnomad_v312_hgdp", ["H1\tO-M175\tO-M175\tx"], unmapped=1)
    return results


def _arguments(tmp_path: Path, results: Path) -> list[str]:
    out = tmp_path / "out"
    out.mkdir(exist_ok=True)
    phase3 = _men(tmp_path / "phase3.men", ["A2", "A1", "A9"])
    hgdp = _men(tmp_path / "hgdp.men", ["H1", "H7"])
    pairs = [("--results", results), ("--phase3-men", phase3), ("--hgdp-men", hgdp), ("--out", out)]
    return [str(word) for pair in pairs for word in pair]


# --- reading a results table --------------------------------------------------------------


def test_a_label_is_the_node_the_results_table_gives(tmp_path: Path) -> None:
    folder = _table(tmp_path / "t", ["S2\tI-M253\tI-Z58\tx", "S1\tR-L21\tR-L21\tx"])
    assert make_modern.read_labels(folder / "calls.tsv") == {"S1": "R-L21", "S2": "I-Z58"}


@pytest.mark.parametrize("header", ["sample\tlabel\tcall\n", "id\tlabel\tlabel_node\n"])
def test_a_table_without_the_columns_is_refused(tmp_path: Path, header: str) -> None:
    folder = _table(tmp_path / "t", ["S1\tR-L21\tR-L21"], header=header)
    with pytest.raises(ValueError, match="no column"):
        make_modern.read_labels(folder / "calls.tsv")


@pytest.mark.parametrize("row", ["S1\tR-L21\t\tx", "\tR-L21\tR-L21\tx", "S1\t\tR-L21\tx"])
def test_a_row_without_a_sample_a_label_or_a_node_is_refused(tmp_path: Path, row: str) -> None:
    folder = _table(tmp_path / "t", [row])
    with pytest.raises(ValueError, match="line 2"):
        make_modern.read_labels(folder / "calls.tsv")


def test_a_sample_with_two_rows_is_refused(tmp_path: Path) -> None:
    folder = _table(tmp_path / "t", ["S1\tR-L21\tR-L21\tx", "S1\tR-L21\tR-L21\tx"])
    with pytest.raises(ValueError, match="more than one row"):
        make_modern.read_labels(folder / "calls.tsv")


def test_a_table_with_no_rows_is_refused(tmp_path: Path) -> None:
    folder = _table(tmp_path / "t", [])
    with pytest.raises(ValueError, match="no rows"):
        make_modern.read_labels(folder / "calls.tsv")


# --- the men of a file --------------------------------------------------------------------


def test_the_men_of_a_file_are_its_labelled_men_and_those_the_summary_counts() -> None:
    men = make_modern.file_men(["S3", "S1", "S2"], {"S1": "R", "S2": "I"}, unmapped=1)
    assert men == ("S1", "S2", "S3")


def test_a_labelled_man_missing_from_the_file_is_refused() -> None:
    with pytest.raises(ValueError, match="1 labelled"):
        make_modern.file_men(["S1", "S3"], {"S1": "R", "S2": "I"}, unmapped=1)


@pytest.mark.parametrize("unmapped", [0, 2])
def test_another_number_of_unlabelled_men_than_the_summary_counts_is_refused(unmapped: int) -> None:
    with pytest.raises(ValueError, match="1 without a label"):
        make_modern.file_men(["S1", "S2", "S3"], {"S1": "R", "S2": "I"}, unmapped=unmapped)


def test_a_man_listed_twice_is_refused() -> None:
    with pytest.raises(ValueError, match="more than once"):
        make_modern.file_men(["S1", "S1"], {"S1": "R"}, unmapped=0)


@pytest.mark.parametrize("name", ["S 1", "-S1", ".S1", "S/1", ""])
def test_an_id_hk_would_refuse_is_refused(name: str) -> None:
    with pytest.raises(ValueError, match="not an id"):
        make_modern.file_men(["S1", name], {"S1": "R"}, unmapped=1)


# --- the two depths -----------------------------------------------------------------------


def test_the_deep_set_must_be_men_of_the_shallow_set_with_the_same_node() -> None:
    shallow = {"S1": "R-L21", "S2": "I-Z58"}
    assert make_modern.depth_pairs(shallow, {"S2": "I-Z58"}) == (("S2", "S2"),)
    with pytest.raises(ValueError, match="1 of the deeper"):
        make_modern.depth_pairs(shallow, {"S3": "R-L21"})
    with pytest.raises(ValueError, match="1 of the deeper"):
        make_modern.depth_pairs(shallow, {"S2": "I-M253"})


# --- the command --------------------------------------------------------------------------


def test_the_command_writes_the_seven_files(tmp_path: Path) -> None:
    arguments = _arguments(tmp_path, _results(tmp_path))
    assert make_modern.main(arguments) == 0
    out = tmp_path / "out"
    assert sorted(path.name for path in out.iterdir()) == sorted(NAMES)
    assert (out / "modern-phase3.samples").read_text() == "A1\nA2\nA9\n"
    assert (out / "modern-phase3.labels.tsv").read_text() == "A1\tR-L21\nA2\tI-Z58\n"
    assert (out / "modern-g1kg.samples").read_text() == "A1\n"
    assert (out / "modern-g1kg.labels.tsv").read_text() == "A1\tR-L21\n"
    assert (out / "modern-hgdp.samples").read_text() == "H1\nH7\n"
    assert (out / "modern-hgdp.labels.tsv").read_text() == "H1\tO-M175\n"
    assert (out / "modern-two-depths.pairs.tsv").read_text() == "A1\tA1\n"


def test_nothing_is_overwritten_and_nothing_is_half_written(tmp_path: Path) -> None:
    arguments = _arguments(tmp_path, _results(tmp_path))
    kept = tmp_path / "out" / "modern-two-depths.pairs.tsv"
    kept.write_text("kept\n")
    assert make_modern.main(arguments) == 1
    assert [path.name for path in (tmp_path / "out").iterdir()] == [kept.name]
    assert kept.read_text() == "kept\n"


def test_a_file_whose_men_do_not_fit_the_table_writes_nothing(tmp_path: Path) -> None:
    arguments = _arguments(tmp_path, _results(tmp_path))
    _men(tmp_path / "hgdp.men", ["H1", "H7", "H8"])  # the summary counts one
    assert make_modern.main(arguments) == 1
    assert list((tmp_path / "out").iterdir()) == []


def test_the_script_runs_alone_with_the_standard_library(tmp_path: Path) -> None:
    arguments = _arguments(tmp_path, _results(tmp_path))
    script = str(REPO / "scripts" / "make_modern.py")
    done = subprocess.run(
        [sys.executable, "-I", "-B", script, *arguments], capture_output=True, text=True, timeout=60
    )
    assert done.returncode == 0, done.stderr
    assert "3 men, 2 labelled" in done.stdout


# --- the committed files ------------------------------------------------------------------


def _lines(name: str) -> list[str]:
    return (DATA / name).read_text().splitlines()


def test_the_committed_files_are_what_the_script_writes_from_the_results(tmp_path: Path) -> None:
    """The labels, the ~30x men and the pairs come from the results tables alone. The men
    of the two files that hold more men than were scored come from the committed lists,
    which the script accepts only if they hold every labelled man and as many others as
    the table's summary counts as left out for a label without a node."""
    if not (RESULTS / "1kg_phase3" / "calls.tsv").is_file():
        pytest.skip("no results/ (running from the sdist)")
    out = tmp_path / "out"
    out.mkdir()
    code = make_modern.main(
        ["--results", str(RESULTS), "--phase3-men", str(DATA / "modern-phase3.samples")]
        + ["--hgdp-men", str(DATA / "modern-hgdp.samples"), "--out", str(out)]
    )
    assert code == 0
    for name in NAMES:
        assert (out / name).read_bytes() == (DATA / name).read_bytes(), name


@pytest.mark.parametrize("name", sorted(COUNTS))
def test_each_set_has_the_men_of_its_file_and_the_labels_of_the_scored_men(name: str) -> None:
    men, labelled = COUNTS[name]
    samples = _lines(f"modern-{name}.samples")
    labels = [line.split("\t") for line in _lines(f"modern-{name}.labels.tsv")]
    assert len(samples) == len(set(samples)) == men
    assert samples == sorted(samples)
    assert len(labels) == labelled and all(len(row) == 2 and all(row) for row in labels)
    assert [row[0] for row in labels] == sorted({row[0] for row in labels})
    assert {row[0] for row in labels} <= set(samples)


def test_the_pairs_are_each_man_of_the_deeper_set_with_himself() -> None:
    pairs = [line.split("\t") for line in _lines("modern-two-depths.pairs.tsv")]
    assert [low for low, _ in pairs] == _lines("modern-g1kg.samples")
    assert all(low == high for low, high in pairs)
    assert {low for low, _ in pairs} <= set(_lines("modern-phase3.samples"))
    assert len(pairs) == 1199


def test_the_same_man_has_the_same_label_at_both_depths() -> None:
    shallow = dict(line.split("\t") for line in _lines("modern-phase3.labels.tsv"))
    deep = dict(line.split("\t") for line in _lines("modern-g1kg.labels.tsv"))
    assert {man: shallow[man] for man in deep} == deep


def test_every_id_is_a_public_1000_genomes_or_hgdp_id() -> None:
    """No id of another collection: the ancient men of the AADR are in none of these."""
    for name in NAMES:
        for line in _lines(name):
            sample = line.split("\t")[0]
            assert PUBLIC_ID.match(sample), (name, sample)
    assert all(man.startswith("HGDP") for man in _lines("modern-hgdp.samples"))
    assert not any(man.startswith("HGDP") for man in _lines("modern-phase3.samples"))


@pytest.mark.parametrize("name", NAMES)
def test_the_committed_files_are_not_ignored(name: str) -> None:
    try:
        done = subprocess.run(
            ["git", "check-ignore", "-q", f"harness/data/{name}"],
            cwd=REPO,
            capture_output=True,
            timeout=60,
        )
    except (OSError, subprocess.TimeoutExpired):
        pytest.skip("no git")
    if done.returncode not in (0, 1):
        pytest.skip("not a git checkout")
    assert done.returncode == 1
