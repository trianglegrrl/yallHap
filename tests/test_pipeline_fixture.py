"""
scripts/pipeline_fixture.py compare fails a merged pipeline TSV that differs from
`yallhap batch` in its columns, its rows or the haplogroups it calls (L9).
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "pipeline_fixture.py"
spec = importlib.util.spec_from_file_location("pipeline_fixture", SCRIPT)
assert spec is not None and spec.loader is not None
fixture = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixture)

COLUMNS = ["sample", "haplogroup", "call_status"]
STATUS = {"S4": "no_call"}
BATCH = ["input", "status", *COLUMNS, "error"]


def _table(tmp_path: Path, name: str, header: list[str], rows: list[dict[str, str]]) -> Path:
    path = tmp_path / name
    lines = ["\t".join(header)] + [
        "\t".join(row.get(column, "") for column in header) for row in rows
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


def _rows(overrides: dict[str, str] | None = None) -> list[dict[str, str]]:
    called = {**fixture.EXPECTED, **(overrides or {})}
    return [
        {
            "input": f"{s}.vcf.gz",
            "status": "ok",
            "sample": s,
            "haplogroup": h,
            "call_status": STATUS.get(s, "ok"),
        }
        for s, h in called.items()
    ]


def _problems(tmp_path: Path, header: list[str], rows: list[dict[str, str]]) -> list[str]:
    batch = _table(tmp_path, "batch.tsv", BATCH, _rows())
    return fixture.tsv_problems(batch, _table(tmp_path, "merged.tsv", header, rows))


def test_a_merged_table_equal_to_batch_passes(tmp_path: Path) -> None:
    assert _problems(tmp_path, COLUMNS, _rows()) == []


def test_a_dropped_column_fails(tmp_path: Path) -> None:
    problems = _problems(tmp_path, ["sample", "haplogroup"], _rows())
    assert len(problems) == 1 and problems[0].startswith("columns differ")


def test_reordered_columns_fail(tmp_path: Path) -> None:
    assert _problems(tmp_path, ["haplogroup", "sample", "call_status"], _rows())


def test_a_duplicated_row_fails(tmp_path: Path) -> None:
    rows = _rows()
    problems = _problems(tmp_path, COLUMNS, [*rows, rows[0]])
    assert problems == ["duplicate samples: ['S1']"]


def test_a_haplogroup_that_is_not_the_expected_one_fails(tmp_path: Path) -> None:
    # batch and the merged table agree on a wrong call: the expectation still catches it
    rows = _rows({"S3": "E-M3"})
    batch = _table(tmp_path, "batch.tsv", BATCH, rows)
    merged = _table(tmp_path, "merged.tsv", COLUMNS, rows)
    problems = fixture.tsv_problems(batch, merged)
    assert len(problems) == 1 and "expected" in problems[0]
