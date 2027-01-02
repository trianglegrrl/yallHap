"""
The parsers of the `modern` analysis (harness/modern_parsers.py).

One tool entry runs on three sets of men, and a parser is given the output and nothing
else, so it cannot know which set it reads. It reads an output as the parsers of `pairs`
do and then requires the ids to be exactly the men of one of the three sets; `hk` compares
them with the set of the config. All outputs are made up, in each tool's layout, for the
men of the committed sample lists.
"""

from __future__ import annotations

import importlib
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "harness"
if not (HARNESS / "bench.toml").is_file():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)

DATA = HARNESS / "data"
SETS = ("phase3", "g1kg", "hgdp")
TOOLS = ("yallhap", "yhaplo", "haplogrouper", "yleaf")


def _load(name: str) -> ModuleType:
    """A module of harness/, loaded as `hk` loads it: by its dotted name, with the
    repository on the path, so that one module of the harness can import another."""
    written, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    sys.path.insert(0, str(REPO))
    try:
        return importlib.import_module(f"harness.{name}")
    finally:
        sys.path.remove(str(REPO))
        sys.dont_write_bytecode = written


mp = _load("modern_parsers")
parsers = _load("parsers")
pairs_parsers = _load("pairs_parsers")
OutputError = parsers.OutputError


def _men(name: str) -> list[str]:
    return (DATA / f"modern-{name}.samples").read_text().split()


# A man's call in each tool's own words, its node and its status. The first man of a set
# gets the second, so every output has a call that is placed and one that is not.
CALLS = {
    "yhaplo": (("R-L21", "R-L21", "placed"), ("A", "NA", "no_call")),
    "haplogrouper": (("R1b1a", "R-L21", "placed"), ("E1b", "E", "clade")),
    "yleaf": (("R-L21*(xR-DF13)", "R-L21", "placed"), ("NA", "NA", "no_call")),
}


def _yallhap(folder: Path, men: Sequence[str]) -> Path:
    width = len(parsers.YALLHAP_COLUMNS)
    lines = ["\t".join(parsers.YALLHAP_COLUMNS)]
    for number, man in enumerate(men):
        called = ["in.vcf.gz", "ok", man, "R-L21", "ok"]
        none = ["in.vcf.gz", "no_call", man, "NA", "no_call"]
        row = none if number == 0 else called
        lines.append("\t".join(row + ["x"] * (width - len(row))))
    path = folder / "output"
    path.write_text("\n".join(lines) + "\n")
    return path


def _own(tool: str, folder: Path, rows: Sequence[tuple[str, str]]) -> None:
    """The tool's own output, in its layout: (man, call as printed)."""
    if tool == "yhaplo":
        text = "".join(f"{man}  {call}  {call}  R1b\n" for man, call in rows)
        (folder / "haplogroups.in.txt").write_text(text)
    elif tool == "haplogrouper":
        text = "ID\tHaplogroup\n" + "".join(f"{man}\t{call}\n" for man, call in rows)
        (folder / "out.txt").write_text(text)
    else:
        text = "Sample_name\tHg\tHg_marker\n" + "".join(
            f"{man}\t{call}\tM1\n" for man, call in rows
        )
        (folder / "hg_prediction.hg").write_text(text)


def _placed_output(tool: str, folder: Path, men: Sequence[str]) -> Path:
    """An output directory as the tool's wrapper leaves it."""
    out = folder / "output"
    out.mkdir()
    called, other = CALLS[tool]
    calls = [other if number == 0 else called for number, _ in enumerate(men)]
    _own(tool, out, [(man, call[0]) for man, call in zip(men, calls, strict=True)])
    lines = ["\t".join(pairs_parsers.TABLE_HEADER)]
    lines += ["\t".join((man, *call)) for man, call in zip(men, calls, strict=True)]
    lines.append(f"{pairs_parsers.TABLE_END}\t{len(men)}")
    (out / "placed.tsv").write_text("\n".join(lines) + "\n")
    return out


def _output(tool: str, folder: Path, men: Sequence[str]) -> Path:
    return _yallhap(folder, men) if tool == "yallhap" else _placed_output(tool, folder, men)


def _parser(tool: str) -> Callable[[Path], list]:
    return getattr(mp, f"parse_{tool}")


# --- the three sets -----------------------------------------------------------------------


def test_the_sets_are_the_three_committed_sample_lists() -> None:
    assert [path.name for path in mp.SAMPLE_LISTS] == [f"modern-{name}.samples" for name in SETS]
    assert [len(men) for men in mp.sample_sets()] == [1233, 1199, 554]
    assert mp.sample_sets() == tuple(frozenset(_men(name)) for name in SETS)


@pytest.mark.parametrize("tool", TOOLS)
@pytest.mark.parametrize("name", SETS)
def test_an_output_of_the_men_of_one_set_is_read(tmp_path: Path, tool: str, name: str) -> None:
    men = _men(name)
    rows = _parser(tool)(_output(tool, tmp_path, men))
    assert [sample for sample, _, _ in rows] == men
    first, second = rows[0], rows[1]
    if tool == "haplogrouper":
        assert first == (men[0], "call", pairs_parsers.CLADE_ONLY)
    else:
        assert first == (men[0], "no-call", None)
    assert second == (men[1], "call", "R-L21")
    assert all(row[1:] == ("call", "R-L21") for row in rows[1:])


@pytest.mark.parametrize("tool", TOOLS)
@pytest.mark.parametrize("name", SETS)
@pytest.mark.parametrize("change", ["one fewer", "one more", "one twice", "one other"])
def test_an_output_that_is_of_no_set_is_refused(
    tmp_path: Path, tool: str, name: str, change: str
) -> None:
    men = _men(name)
    changed = {
        "one fewer": men[:-1],
        "one more": [*men, "X00001"],
        "one twice": [*men, men[0]],
        "one other": [*men[:-1], "X00001"],
    }[change]
    with pytest.raises(OutputError, match="none of the sets"):
        _parser(tool)(_output(tool, tmp_path, changed))


def test_a_message_names_no_man(tmp_path: Path) -> None:
    """An id that is in no list may be another person's."""
    men = [*_men("hgdp")[:-1], "X00001"]
    with pytest.raises(OutputError) as caught:
        mp.parse_yallhap(_yallhap(tmp_path, men))
    assert "X00001" not in str(caught.value) and "HGDP" not in str(caught.value)


# --- an output that is cut, or another run's ----------------------------------------------


@pytest.mark.parametrize("tool", TOOLS)
def test_an_output_cut_to_half_its_bytes_is_refused(tmp_path: Path, tool: str) -> None:
    """What `hk` does to a copy of an output before it scores anything."""
    output = _output(tool, tmp_path, _men("hgdp"))
    files = [output] if output.is_file() else [p for p in output.iterdir() if p.is_file()]
    for file in files:
        data = file.read_bytes()
        file.write_bytes(data[: len(data) // 2])
    with pytest.raises(OutputError):
        _parser(tool)(output)


def test_a_yallhap_table_cut_at_the_end_of_a_row_is_refused(tmp_path: Path) -> None:
    """The table has no footer: what shows the cut is that the men are of no set."""
    output = _yallhap(tmp_path, _men("hgdp"))
    lines = output.read_text().splitlines(keepends=True)
    output.write_text("".join(lines[: len(lines) // 2]))
    with pytest.raises(OutputError, match="none of the sets"):
        mp.parse_yallhap(output)


def test_the_phase3_table_cut_to_the_men_of_the_deeper_set_is_still_of_a_set() -> None:
    """The deeper set's men are all men of the Phase 3 file, so the parser alone cannot
    tell a Phase 3 output that lost exactly the other 34 men from a whole output of the
    deeper set. `hk` can: it compares the ids with the sample list of the config."""
    phase3, g1kg, _hgdp = mp.sample_sets()
    assert g1kg < phase3 and len(phase3 - g1kg) == 34


@pytest.mark.parametrize("tool", ["yhaplo", "haplogrouper", "yleaf"])
def test_a_placed_table_that_is_not_of_the_tools_own_output_is_refused(
    tmp_path: Path, tool: str
) -> None:
    """The check the parsers of `pairs` make, which these parsers keep."""
    men = _men("hgdp")
    output = _placed_output(tool, tmp_path, men)
    called = CALLS[tool][0][0]
    _own(tool, output, [(man, called) for man in men])  # the first man now has a call
    with pytest.raises(OutputError, match="not the tool's row"):
        _parser(tool)(output)


@pytest.mark.parametrize("tool", ["yhaplo", "haplogrouper", "yleaf"])
def test_an_output_directory_without_the_placed_table_is_refused(tmp_path: Path, tool: str) -> None:
    output = _placed_output(tool, tmp_path, _men("hgdp"))
    (output / "placed.tsv").unlink()
    with pytest.raises(OutputError):
        _parser(tool)(output)


# --- what `hk` is told ---------------------------------------------------------------------


def test_the_declared_parsers_are_these_four() -> None:
    import tomllib

    bench = tomllib.loads((HARNESS / "bench.toml").read_text())
    declared = {tool["id"]: tool["parser"] for tool in bench["tool"] if "modern" in tool["id"]}
    assert declared == {f"{tool}-modern": f"harness.modern_parsers:parse_{tool}" for tool in TOOLS}


def test_the_module_imports_nothing_of_yallhap() -> None:
    text = (HARNESS / "modern_parsers.py").read_text()
    assert "import yallhap" not in text and "from yallhap" not in text
