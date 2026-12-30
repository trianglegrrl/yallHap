"""
The SNP table a tree's SNPs are cut to (yallhap.snp_table), cached beside its YBrowse CSV.

Every test works on copies of the minitree fixture in a temporary directory, with the
size below which no table is written lowered to 0 (the fixture CSVs are small).
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, site_alleles, true_calls, write_vcf

import yallhap
from yallhap import classifier as classifier_module
from yallhap import cli, snp_table
from yallhap.checksum import file_sha256
from yallhap.classifier import HaplogroupClassifier
from yallhap.errors import InputError
from yallhap.snps import SNPDatabase, snps_by_name
from yallhap.tree import Tree

FIXTURES = Path(__file__).parent / "fixtures"
CHAIN = FIXTURES / "liftover" / "grch38-chm13v2.chrY.chain"


@pytest.fixture(autouse=True)
def _cache_any_size(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(snp_table, "MIN_SOURCE_BYTES", 0)


SEQID = {"grch38": "chrY", "grch37": "hg19ChrY"}


@pytest.fixture
def data(tmp_path: Path) -> Path:
    """The fixture, whose rows are all tree SNPs, plus rows a table leaves out or must keep."""
    d = tmp_path / "data"
    d.mkdir()
    shutil.copy(MINITREE_DIR / "tree.json", d / "yfull_tree.json")
    for build, seqid in SEQID.items():
        source = (MINITREE_DIR / f"snps_{build}.csv").read_text()
        first = next(csv.DictReader(source.splitlines()))
        extra = [_row(seqid, 1000 + i, f"NOTREE{i}", f"NOTREE{i}") for i in range(50)]
        extra += [
            _row("CP086569.1", 7, "", "OTHER"),  # another assembly
            _row(seqid, 9, first["Name"], first["Name"]),  # a repeat: the first row wins
            _row(seqid, 11, "", "M269"),  # named by its ID
        ]
        (d / f"ybrowse_snps_{build}.csv").write_text(source + "".join(extra))
    return d


def _row(seqid: str, position: int, name: str, snp_id: str) -> str:
    fields = [seqid, "point", "snp", position, position, ".", "+", ".", name, snp_id, "A", "G"]
    return ",".join(f'"{f}"' for f in [*fields, *[""] * 7]) + "\n"


@pytest.fixture
def tree(data: Path) -> Tree:
    return Tree.from_json(data / "yfull_tree.json")


def _csv(data: Path, build: str = "grch38") -> Path:
    return data / f"ybrowse_snps_{build}.csv"


def _tables(data: Path) -> list[Path]:
    return sorted(data.glob("*.tree-*.csv"))


def _no_full_load(monkeypatch: pytest.MonkeyPatch) -> None:
    def refuse(*_: object, **__: object) -> SNPDatabase:
        raise AssertionError("the full CSV was parsed")

    monkeypatch.setattr(SNPDatabase, "load", classmethod(refuse))


def _same(a: SNPDatabase, b: SNPDatabase, tree: Tree, build: str) -> None:
    names = tree.snp_names()
    assert snps_by_name(a, names, build) == snps_by_name(b, names, build)  # type: ignore[arg-type]


class TestCache:
    def test_first_load_writes_the_table_and_the_second_reads_only_it(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        full = SNPDatabase.load(_csv(data))
        first = snp_table.load_for_tree(_csv(data), tree)
        (table,) = _tables(data)
        assert table == snp_table.table_path(_csv(data), tree.sha256 or "")
        assert table.name.startswith("ybrowse_snps_grch38.tree-")

        _no_full_load(monkeypatch)
        second = snp_table.load_for_tree(_csv(data), tree)

        assert len(second) < len(full)
        _same(second, full, tree, "grch38")
        _same(first, full, tree, "grch38")

    def test_table_starts_with_its_metadata(self, data: Path, tree: Tree) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        (table,) = _tables(data)

        meta = snp_table.read_metadata(table)

        assert meta is not None
        assert meta["format"] == snp_table.FORMAT_VERSION
        assert meta["source"] == "ybrowse_snps_grch38.csv"
        assert meta["source_sha256"] == file_sha256(_csv(data))
        assert meta["tree_sha256"] == tree.sha256
        assert meta["yallhap"]

    @pytest.mark.parametrize("build", ["grch38", "grch37"])
    def test_provenance_and_counts_are_the_full_files(
        self, data: Path, tree: Tree, build: str
    ) -> None:
        full = SNPDatabase.load(_csv(data, build))
        snp_table.load_for_tree(_csv(data, build), tree)
        cached = snp_table.load_for_tree(_csv(data, build), tree)

        assert cached.source_path == full.source_path == _csv(data, build)
        assert cached.source_name == full.source_name
        assert cached.source_sha256 == full.source_sha256
        assert cached.lifted_from == full.lifted_from
        assert cached.skipped == full.skipped
        assert cached.lift_chains == full.lift_chains == {}

    def test_a_lifted_file_keeps_its_chain(self, data: Path, tree: Tree) -> None:
        lifted = _csv(data, "grch37")
        lifted.write_text(lifted.read_text().replace('"point"', '"liftover:hg38ToHg19"'))
        snp_table.load_for_tree(lifted, tree)

        assert snp_table.load_for_tree(lifted, tree).lifted_from == "hg38ToHg19"


class TestStale:
    def test_a_changed_source_rebuilds_the_table(self, data: Path, tree: Tree) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        with _csv(data).open("a") as f:
            f.write(
                '"chrY","point","snp","5","5",".","+",".","EXTRA","EXTRA","A","G",'
                '"","","","","","",""\n'
            )

        db = snp_table.load_for_tree(_csv(data), tree)

        (table,) = _tables(data)
        meta = snp_table.read_metadata(table)
        assert meta is not None and meta["source_sha256"] == file_sha256(_csv(data))
        assert db.source_sha256 == file_sha256(_csv(data))

    def test_another_tree_gets_its_own_table(self, data: Path, tree: Tree) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        other = data / "other_tree.json"
        tree_json = json.loads((data / "yfull_tree.json").read_text())
        other.write_text(json.dumps(tree_json, indent=1))

        snp_table.load_for_tree(_csv(data), Tree.from_json(other))

        assert len(_tables(data)) == 2

    def test_a_table_for_another_tree_under_this_name_is_rebuilt(
        self, data: Path, tree: Tree
    ) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        (table,) = _tables(data)
        _rewrite_metadata(table, tree_sha256="0" * 64)

        snp_table.load_for_tree(_csv(data), tree)

        meta = snp_table.read_metadata(table)
        assert meta is not None and meta["tree_sha256"] == tree.sha256

    def test_a_new_format_version_rebuilds_the_table(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        monkeypatch.setattr(snp_table, "FORMAT_VERSION", snp_table.FORMAT_VERSION + 1)

        snp_table.load_for_tree(_csv(data), tree)

        meta = snp_table.read_metadata(_tables(data)[0])
        assert meta is not None and meta["format"] == snp_table.FORMAT_VERSION

    def test_a_table_written_by_another_yallhap_is_rebuilt(self, data: Path, tree: Tree) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        (table,) = _tables(data)
        _rewrite_metadata(table, yallhap="0.0.1")

        snp_table.load_for_tree(_csv(data), tree)

        meta = snp_table.read_metadata(table)
        assert meta is not None and meta["yallhap"] == yallhap.__version__

    def test_old_partial_tables_are_deleted_and_fresh_ones_kept(
        self, data: Path, tree: Tree
    ) -> None:
        table = snp_table.table_path(_csv(data), tree.sha256 or "")
        old, fresh = (table.with_name(f"{table.name}.{tag}.part") for tag in ("ab12", "cd34"))
        for part in (old, fresh):
            part.write_text("partial")
        hours_ago = time.time() - 2 * 3600
        os.utime(old, (hours_ago, hours_ago))

        snp_table.load_for_tree(_csv(data), tree)

        assert table.exists() and not old.exists() and fresh.exists()

    @pytest.mark.parametrize("content", [b"", b"not a table\n", b"\xff\xfe\x00binary"])
    def test_a_damaged_table_is_rebuilt(self, data: Path, tree: Tree, content: bytes) -> None:
        full = SNPDatabase.load(_csv(data))
        table = snp_table.table_path(_csv(data), tree.sha256 or "")
        table.write_bytes(content)

        db = snp_table.load_for_tree(_csv(data), tree)

        _same(db, full, tree, "grch38")
        assert snp_table.read_metadata(table) is not None


class TestIntegrity:
    """The metadata records the rows' count and sha256, so a damaged body is rebuilt."""

    @staticmethod
    def _table(data: Path, tree: Tree) -> Path:
        snp_table.load_for_tree(_csv(data), tree)
        (table,) = _tables(data)
        return table

    @staticmethod
    def _full_loads(monkeypatch: pytest.MonkeyPatch) -> list[Path]:
        calls: list[Path] = []
        load = SNPDatabase.load.__func__  # type: ignore[attr-defined]

        def spy(cls: type[SNPDatabase], path: Path | str) -> SNPDatabase:
            calls.append(Path(path))
            return load(cls, path)

        monkeypatch.setattr(SNPDatabase, "load", classmethod(spy))
        return calls

    def _assert_rebuilt(
        self, data: Path, tree: Tree, table: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        full = SNPDatabase.load(_csv(data))
        calls = self._full_loads(monkeypatch)

        db = snp_table.load_for_tree(_csv(data), tree)

        assert calls == [_csv(data)]
        _same(db, full, tree, "grch38")
        meta = snp_table.read_metadata(table)
        body = table.read_bytes().split(b"\n", 1)[1]
        assert meta is not None and meta["body_sha256"] == hashlib.sha256(body).hexdigest()
        _no_full_load(monkeypatch)  # the rebuilt table is trusted
        _same(snp_table.load_for_tree(_csv(data), tree), full, tree, "grch38")

    def test_metadata_records_the_rows(self, data: Path, tree: Tree) -> None:
        table = self._table(data, tree)
        meta = snp_table.read_metadata(table)
        first, body = table.read_bytes().split(b"\n", 1)

        assert meta is not None
        assert len(first) + 1 == snp_table.METADATA_WIDTH
        snps = body[: meta["sections"][0]]
        assert meta["rows"] == snps.count(b"\n") - 1  # the header isn't a row
        assert sum(meta["sections"]) == len(body)
        assert meta["body_sha256"] == hashlib.sha256(body).hexdigest()

    def test_a_truncated_body_is_rebuilt(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._table(data, tree)
        content = table.read_bytes()
        table.write_bytes(content[: len(content) // 2])

        self._assert_rebuilt(data, tree, table, monkeypatch)

    def test_an_edited_row_is_rebuilt(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._table(data, tree)
        lines = table.read_bytes().split(b"\n")
        row = lines[5]
        lines[5] = row.replace(b"\tA\t", b"\tT\t", 1).replace(b"\tG\t", b"\tC\t", 1)
        assert lines[5] != row
        table.write_bytes(b"\n".join(lines))

        self._assert_rebuilt(data, tree, table, monkeypatch)

    def test_a_row_count_that_disagrees_is_rebuilt(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._table(data, tree)
        meta = snp_table.read_metadata(table)
        assert meta is not None
        _rewrite_metadata(table, rows=meta["rows"] - 1)

        self._assert_rebuilt(data, tree, table, monkeypatch)

    def test_a_valid_table_is_not_rebuilt(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._table(data, tree)
        before = table.read_bytes()
        _no_full_load(monkeypatch)

        snp_table.load_for_tree(_csv(data), tree)

        assert table.read_bytes() == before

    @pytest.mark.skipif(sys.platform == "win32", reason="POSIX modes")
    def test_the_table_has_the_mode_open_would_give(self, data: Path, tree: Tree) -> None:
        mask = os.umask(0o027)
        try:
            table = self._table(data, tree)
        finally:
            os.umask(mask)

        assert table.stat().st_mode & 0o777 == 0o640
        assert not list(data.glob("*.part"))

    def test_a_failed_write_leaves_no_temporary_file(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def fail(*_: object) -> int:
            raise OSError("disk full")

        monkeypatch.setattr(snp_table.os, "replace", fail)

        snp_table.load_for_tree(_csv(data), tree)

        assert _tables(data) == []
        assert not list(data.glob("*.part"))


class TestFallbacks:
    @pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0, reason="needs chmod")
    def test_an_unwritable_directory_loads_without_a_table(self, data: Path, tree: Tree) -> None:
        full = SNPDatabase.load(_csv(data))
        data.chmod(0o555)
        try:
            db = snp_table.load_for_tree(_csv(data), tree)
        finally:
            data.chmod(0o755)

        _same(db, full, tree, "grch38")
        assert _tables(data) == []
        assert not list(data.glob("*.part"))

    @pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0, reason="needs chmod")
    def test_classify_works_in_an_unwritable_directory(
        self, data: Path, l21_vcf: Path, tmp_path: Path
    ) -> None:
        out = tmp_path / "out.json"
        args = ["classify", str(l21_vcf), "-t", str(data / "yfull_tree.json")]
        args += ["-s", str(_csv(data)), "-r", "grch38", "-o", str(out)]
        data.chmod(0o555)
        try:
            res = CliRunner().invoke(cli.main, args)
        finally:
            data.chmod(0o755)

        assert res.exit_code == 0, res.output
        assert json.loads(out.read_text())["haplogroup"] == "R-L21"
        assert _tables(data) == []
        (notice,) = [line for line in res.output.splitlines() if "SNP table" in line]
        assert str(data) in notice and "every run" in notice and "--snp-table" in notice

    def test_a_tree_without_snp_names_uses_the_whole_database(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(Tree, "snp_names", lambda _self: set())

        db = snp_table.load_for_tree(_csv(data), tree)

        assert len(db) == len(SNPDatabase.load(_csv(data)))
        assert _tables(data) == []

    def test_a_tree_built_in_memory_uses_the_whole_database(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(Tree, "sha256", property(lambda _self: None))

        db = snp_table.load_for_tree(_csv(data), tree)

        assert len(db) == len(SNPDatabase.load(_csv(data)))
        assert _tables(data) == []

    def test_a_small_file_is_not_cached(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(snp_table, "MIN_SOURCE_BYTES", 1 << 30)

        snp_table.load_for_tree(_csv(data), tree)

        assert _tables(data) == []

    def test_a_simple_format_csv_is_loaded_whole(self, data: Path, tree: Tree) -> None:
        simple = data / "simple.csv"
        simple.write_text(
            "name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup\n"
            "M269,,22739367,20577481,T,C,R-M269\n"
        )

        db = snp_table.load_for_tree(simple, tree)

        assert len(db) == 1
        assert _tables(data) == []

    def test_an_unpublished_chain_is_refused_with_a_valid_table(
        self, data: Path, tree: Tree
    ) -> None:
        snp_table.load_for_tree(_csv(data, "grch37"), tree)
        (data / "MANIFEST.json").write_text(
            json.dumps(
                {
                    "ybrowse_snps_grch37.csv": {
                        "derived_from": {"liftover/hg38ToHg19.over.chain.gz": "0" * 64}
                    }
                }
            )
        )

        with pytest.raises(InputError, match="not the published chain"):
            snp_table.load_for_tree(_csv(data, "grch37"), tree)


def _rewrite_metadata(table: Path, **changes: object) -> None:
    first, body = table.read_bytes().split(b"\n", 1)
    meta = json.loads(first.decode().removeprefix(snp_table.MAGIC))
    table.write_bytes((snp_table.MAGIC + json.dumps({**meta, **changes})).encode() + b"\n" + body)


@pytest.fixture
def l21_vcf(tmp_path: Path, data: Path, tree: Tree) -> Path:
    clf = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data)), reference="grch38")
    return write_vcf(tmp_path / "l21.vcf.gz", site_alleles(clf), {"S1": true_calls(clf, "R-L21")})


class TestEquivalence:
    """Every call, and every field of its result, is the same with and without the table."""

    @staticmethod
    def _result(clf: HaplogroupClassifier, vcf: Path) -> dict[str, object]:
        call = clf.classify(vcf)
        return {**call.to_dict(), "reference_data": clf.reference_data}

    @pytest.mark.parametrize("bayesian", [False, True])
    @pytest.mark.parametrize("ancient", [False, True])
    def test_grch38(self, data: Path, tree: Tree, l21_vcf: Path, bayesian, ancient) -> None:
        options = {"reference": "grch38", "bayesian": bayesian, "ancient_mode": ancient}
        full = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data)), **options)
        snp_table.load_for_tree(_csv(data), tree)
        cached = HaplogroupClassifier(tree, snp_table.load_for_tree(_csv(data), tree), **options)

        assert self._result(cached, l21_vcf) == self._result(full, l21_vcf)
        assert cached._snp_name_to_snp == full._snp_name_to_snp

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_grch37(self, data: Path, tree: Tree, tmp_path: Path, bayesian: bool) -> None:
        full = HaplogroupClassifier(
            tree, SNPDatabase.load(_csv(data, "grch37")), reference="grch37", bayesian=bayesian
        )
        vcf = write_vcf(
            tmp_path / "g37.vcf.gz",
            site_alleles(full),
            {"S1": true_calls(full, "R-L21")},
            contig_length=59373566,
        )
        snp_table.load_for_tree(_csv(data, "grch37"), tree)
        cached = HaplogroupClassifier(
            tree,
            snp_table.load_for_tree(_csv(data, "grch37"), tree),
            reference="grch37",
            bayesian=bayesian,
        )

        assert self._result(cached, vcf) == self._result(full, vcf)

    @pytest.mark.parametrize("bayesian", [False, True])
    def test_t2t_lifted_from_the_table(
        self, data: Path, tree: Tree, tmp_path: Path, bayesian: bool
    ) -> None:
        full_db = SNPDatabase.load(_csv(data))
        full_db.lift_to_t2t(CHAIN, "grch38")
        snp_table.load_for_tree(_csv(data), tree)
        cached_db = snp_table.load_for_tree(_csv(data), tree)
        cached_db.lift_to_t2t(CHAIN, "grch38")
        full = HaplogroupClassifier(tree, full_db, reference="t2t", bayesian=bayesian)
        cached = HaplogroupClassifier(tree, cached_db, reference="t2t", bayesian=bayesian)
        vcf = write_vcf(
            tmp_path / "t2t.vcf.gz",
            site_alleles(full),
            {"S1": true_calls(full, "R-L21")},
            contig_length=62460029,
        )

        assert self._result(cached, vcf) == self._result(full, vcf)
        assert cached._snp_name_to_snp == full._snp_name_to_snp

    @pytest.mark.parametrize("extra", [[], ["--bayesian"]])
    def test_classify_command(self, data: Path, l21_vcf: Path, tmp_path: Path, extra) -> None:
        def run(out: Path) -> dict[str, object]:
            args = ["classify", str(l21_vcf), "-t", str(data / "yfull_tree.json")]
            args += ["-s", str(_csv(data)), "-r", "grch38", "-o", str(out), *extra]
            res = CliRunner().invoke(cli.main, args)
            assert res.exit_code == 0, res.output
            return json.loads(out.read_text())

        cold = run(tmp_path / "cold.json")
        assert len(_tables(data)) == 1
        warm = run(tmp_path / "warm.json")
        explicit_table = tmp_path / "elsewhere" / "table.csv"
        explicit_table.parent.mkdir()
        extra = [*extra, "--snp-table", str(explicit_table)]
        explicit = run(tmp_path / "explicit.json")
        assert snp_table.read_metadata(explicit_table) is not None
        extra = extra[:-2]
        for table in _tables(data):
            table.unlink()
        snp_table.MIN_SOURCE_BYTES = 1 << 30  # restored by the autouse fixture
        whole = run(tmp_path / "whole.json")

        assert _tables(data) == []
        assert cold == warm == explicit == whole


class TestBuildTables:
    def test_builds_one_for_each_snp_file_and_removes_old_ones(self, data: Path) -> None:
        old = data / "ybrowse_snps_grch38.tree-000000000000.csv"
        old.write_text("old")
        leftover = data / "ybrowse_snps_grch38.tree-000000000000.csv.k3j_x9q2.part"
        leftover.write_text("partial")

        built = snp_table.build_tables(data)

        tree = Tree.from_json(data / "yfull_tree.json")
        assert sorted(built) == _tables(data)
        assert {p.name.split(".tree-")[0] for p in built} == {
            "ybrowse_snps_grch38",
            "ybrowse_snps_grch37",
        }
        assert all(snp_table.read_metadata(p)["tree_sha256"] == tree.sha256 for p in built)  # type: ignore[index]
        assert not old.exists() and not leftover.exists()

    def test_no_tree_builds_nothing(self, data: Path) -> None:
        (data / "yfull_tree.json").unlink()

        assert snp_table.build_tables(data) == []

    def test_download_builds_the_tables(self, data: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        seen: list[Path] = []
        monkeypatch.setattr(snp_table, "build_tables", lambda d: seen.append(d) or [])

        cli._build_snp_tables(data)

        assert seen == [data]

    def test_download_names_the_tables_on_stderr(
        self, data: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Download says on stderr that it writes the tables and names each one written,
        and prints nothing on stdout."""
        cli._build_snp_tables(data)

        out, err = capsys.readouterr()
        heading, *names = err.splitlines()
        assert out == ""
        assert "table" in heading.lower()
        assert len(names) == 2
        assert sorted(names) == [f"  {table.name}" for table in _tables(data)]

    def test_download_says_on_stderr_why_no_table_was_written(
        self, data: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """A tree that can't be read is reported on stderr, with nothing on stdout."""
        (data / "yfull_tree.json").write_text("not a tree")

        cli._build_snp_tables(data)

        out, err = capsys.readouterr()
        assert out == ""
        assert "Not written (" in err
        assert "classify writes them on its first run" in err
        assert _tables(data) == []


needs_chmod = pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0, reason="needs chmod")


class TestExplicitTable:
    """A table at a path the caller chooses: used if current, else built there, or an error."""

    @staticmethod
    def _at(tmp_path: Path) -> Path:
        d = tmp_path / "tables"
        d.mkdir(exist_ok=True)
        return d / "grch38.table.csv"

    def test_missing_is_built_there_and_nothing_beside_the_csv(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(snp_table, "MIN_SOURCE_BYTES", 1 << 30)  # not for an explicit one
        table = self._at(tmp_path)
        full = SNPDatabase.load(_csv(data))

        db = snp_table.load_for_tree(_csv(data), tree, table=table)

        _same(db, full, tree, "grch38")
        assert snp_table.read_metadata(table) is not None
        assert _tables(data) == []

    def test_a_current_one_is_used_without_the_full_load(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._at(tmp_path)
        full = SNPDatabase.load(_csv(data))
        snp_table.load_for_tree(_csv(data), tree, table=table)
        _no_full_load(monkeypatch)

        db = snp_table.load_for_tree(_csv(data), tree, table=table)

        _same(db, full, tree, "grch38")
        assert db.source_path == _csv(data)
        assert db.source_sha256 == file_sha256(_csv(data))

    @pytest.mark.parametrize("change", ["source", "tree", "version"])
    def test_a_stale_one_is_rebuilt(
        self, data: Path, tree: Tree, tmp_path: Path, change: str
    ) -> None:
        table = self._at(tmp_path)
        snp_table.load_for_tree(_csv(data), tree, table=table)
        if change == "source":
            with _csv(data).open("a") as f:
                f.write(_row("chrY", 13, "EXTRA", "EXTRA"))
        elif change == "tree":
            _rewrite_metadata(table, tree_sha256="0" * 64)
        else:
            _rewrite_metadata(table, yallhap="0.0.1")

        snp_table.load_for_tree(_csv(data), tree, table=table)

        meta = snp_table.read_metadata(table)
        assert meta is not None
        assert meta["source_sha256"] == file_sha256(_csv(data))
        assert meta["tree_sha256"] == tree.sha256
        assert meta["yallhap"] == yallhap.__version__

    @needs_chmod
    def test_an_unwritable_one_is_an_error(self, data: Path, tree: Tree, tmp_path: Path) -> None:
        table = self._at(tmp_path)
        table.parent.chmod(0o555)
        try:
            with pytest.raises(InputError, match="SNP table"):
                snp_table.load_for_tree(_csv(data), tree, table=table)
        finally:
            table.parent.chmod(0o755)

    @needs_chmod
    def test_a_current_one_in_a_read_only_directory_is_used(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table = self._at(tmp_path)
        snp_table.load_for_tree(_csv(data), tree, table=table)
        table.chmod(0o444)
        table.parent.chmod(0o555)
        data.chmod(0o555)
        _no_full_load(monkeypatch)
        try:
            db = snp_table.load_for_tree(_csv(data), tree, table=table)
        finally:
            table.parent.chmod(0o755)
            data.chmod(0o755)

        assert db.source_sha256 == file_sha256(_csv(data))

    @pytest.mark.parametrize("where", ["missing parent", "read-only parent", "a directory"])
    def test_an_unwritable_one_fails_before_the_full_load(
        self,
        data: Path,
        tree: Tree,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        where: str,
    ) -> None:
        table = _unwritable(tmp_path, where)
        _no_full_load(monkeypatch)
        try:
            with pytest.raises(InputError) as raised:
                snp_table.load_for_tree(_csv(data), tree, table=table)
            with pytest.raises(InputError) as built:
                snp_table.build_table(_csv(data), tree, table)
        finally:
            _restore(tmp_path)

        for error in (raised.value, built.value):
            message = str(error)
            assert message.startswith(f"can't write the SNP table {table}: ")
            assert ".part" not in message

    def test_the_csv_itself_is_refused(self, data: Path, tree: Tree) -> None:
        before = _csv(data).read_bytes()

        with pytest.raises(InputError, match="SNP table"):
            snp_table.load_for_tree(_csv(data), tree, table=_csv(data))

        assert _csv(data).read_bytes() == before

    def test_a_tree_without_snp_names_is_refused(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(snp_table, "_names_snps", lambda _tree: False)

        with pytest.raises(InputError, match="names no SNPs"):
            snp_table.load_for_tree(_csv(data), tree, table=self._at(tmp_path))

    def test_a_simple_format_csv_is_refused(self, data: Path, tree: Tree, tmp_path: Path) -> None:
        simple = data / "simple.csv"
        simple.write_text(
            "name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup\n"
            "M269,,22739367,20577481,T,C,R-M269\n"
        )

        with pytest.raises(InputError, match="YBrowse"):
            snp_table.load_for_tree(simple, tree, table=self._at(tmp_path))


class TestSnpTableOption:
    """--snp-table on classify and batch."""

    @staticmethod
    def _args(command: str, data: Path, vcf: Path, table: Path) -> list[str]:
        return [
            command, str(vcf), "-t", str(data / "yfull_tree.json"), "-s", str(_csv(data)),
            "-r", "grch38", "--snp-table", str(table),
        ]  # fmt: skip

    @needs_chmod
    def test_classify_exits_with_a_message_when_it_cant_be_written(
        self, data: Path, l21_vcf: Path, tmp_path: Path
    ) -> None:
        table = tmp_path / "ro" / "t.csv"
        table.parent.mkdir()
        table.parent.chmod(0o555)
        try:
            res = CliRunner().invoke(cli.main, self._args("classify", data, l21_vcf, table))
        finally:
            table.parent.chmod(0o755)

        assert res.exit_code == 11, res.output
        assert "SNP table" in res.output and str(table) in res.output

    @pytest.mark.parametrize("threads", ["1", "2"])
    def test_batch_builds_it_once_and_uses_it(
        self, data: Path, l21_vcf: Path, tmp_path: Path, threads: str
    ) -> None:
        table, out = tmp_path / "t.csv", tmp_path / "b.tsv"
        args = self._args("batch", data, l21_vcf, table)
        args += [str(l21_vcf), "-o", str(out), "--threads", threads]

        res = CliRunner().invoke(cli.main, args)

        assert res.exit_code == 0, res.output
        assert snp_table.read_metadata(table) is not None
        assert _tables(data) == []
        rows = list(csv.DictReader(out.read_text().splitlines(), delimiter="\t"))
        assert [r["haplogroup"] for r in rows] == ["R-L21", "R-L21"]

    def test_batch_reads_a_current_one(
        self, data: Path, l21_vcf: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        table, out = tmp_path / "t.csv", tmp_path / "b.tsv"
        snp_table.load_for_tree(_csv(data), Tree.from_json(data / "yfull_tree.json"), table=table)
        _no_full_load(monkeypatch)
        args = [*self._args("batch", data, l21_vcf, table), "-o", str(out)]

        res = CliRunner().invoke(cli.main, args)

        assert res.exit_code == 0, res.output


class TestSnpTableCommand:
    """yallhap snp-table: build a table where a pipeline wants it."""

    @staticmethod
    def _run(data: Path, out: Path, build: str = "grch38") -> object:
        args = ["snp-table", "-t", str(data / "yfull_tree.json"), "-s", str(_csv(data, build))]
        return CliRunner().invoke(cli.main, [*args, "-o", str(out)])

    def test_builds_the_table_and_reports_it(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(snp_table, "MIN_SOURCE_BYTES", 1 << 30)
        out = tmp_path / "table.csv"

        res = self._run(data, out)

        assert res.exit_code == 0, res.output  # type: ignore[attr-defined]
        meta = snp_table.read_metadata(out)
        assert meta is not None
        text = res.output  # type: ignore[attr-defined]
        assert str(out) in text and f"{meta['rows']:,}" in text
        for checksum in (meta["body_sha256"], meta["source_sha256"], meta["tree_sha256"]):
            assert checksum in text
        _no_full_load(monkeypatch)
        db = snp_table.load_for_tree(_csv(data), tree, table=out)
        _same(db, SNPDatabase.from_ybrowse_gff_csv(_csv(data)), tree, "grch38")

    @pytest.mark.parametrize("where", ["missing parent", "read-only parent"])
    def test_an_unwritable_output_fails_before_the_full_load(
        self, data: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str
    ) -> None:
        out = _unwritable(tmp_path, where)
        _no_full_load(monkeypatch)
        try:
            res = self._run(data, out)
        finally:
            _restore(tmp_path)

        assert res.exit_code == 11, res.output  # type: ignore[attr-defined]
        assert f"can't write the SNP table {out}: " in res.output  # type: ignore[attr-defined]
        assert ".part" not in res.output  # type: ignore[attr-defined]

    def test_a_bad_csv_fails(self, data: Path, tmp_path: Path) -> None:
        _csv(data).write_text('"seqid","source"\n"chrY","point"\n')
        out = tmp_path / "table.csv"

        res = self._run(data, out)

        assert res.exit_code == 11, res.output  # type: ignore[attr-defined]
        assert not out.exists()

    def test_an_unpublished_chain_is_refused(self, data: Path, tmp_path: Path) -> None:
        (data / "MANIFEST.json").write_text(
            json.dumps(
                {
                    "ybrowse_snps_grch37.csv": {
                        "derived_from": {"liftover/hg38ToHg19.over.chain.gz": "0" * 64}
                    }
                }
            )
        )
        out = tmp_path / "table.csv"

        res = self._run(data, out, "grch37")

        assert res.exit_code == 11
        assert "not the published chain" in res.output  # type: ignore[attr-defined]
        assert not out.exists()


def _unwritable(tmp_path: Path, where: str) -> Path:
    """A table path that can't be written: its directory missing or read-only, or a directory."""
    if where == "missing parent":
        return tmp_path / "no-such-dir" / "t.csv"
    if where == "a directory":
        (tmp_path / "a-dir").mkdir()
        return tmp_path / "a-dir"
    if sys.platform == "win32" or os.geteuid() == 0:
        pytest.skip("needs chmod")
    ro = tmp_path / "ro"
    ro.mkdir()
    ro.chmod(0o555)
    return ro / "t.csv"


def _restore(tmp_path: Path) -> None:
    if (tmp_path / "ro").exists():
        (tmp_path / "ro").chmod(0o755)


class TestStoredSites:
    """The table holds the tree's sites, so a classifier needn't work them out again."""

    @staticmethod
    def _index(clf: HaplogroupClassifier) -> tuple:
        i = clf._index
        return (
            i.positions.tolist(),
            i.at,
            i.pairs,
            i.site_position.tolist(),
            i.site_node.tolist(),
            i.site_pair.tolist(),
            i.n_sites.tolist(),
            clf.polarity_conflicts,
        )

    def _from_table(self, data: Path, tree: Tree, build: str = "grch38") -> SNPDatabase:
        snp_table.load_for_tree(_csv(data, build), tree)
        return snp_table.load_for_tree(_csv(data, build), tree)

    @pytest.mark.parametrize("build", list(SEQID))
    def test_they_are_the_sites_worked_out_from_the_whole_file(
        self, data: Path, tree: Tree, build: str, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        full = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data, build)), reference=build)
        cached = self._from_table(data, tree, build)
        assert cached.stored_index(tree, build) is not None

        def refuse(*_: object) -> None:
            raise AssertionError("the sites were worked out again")

        monkeypatch.setattr(classifier_module, "tree_sites", refuse)
        from_table = HaplogroupClassifier(tree, cached, reference=build)

        assert self._index(from_table) == self._index(full)
        assert len(full._index.positions) > 0

    @staticmethod
    def _move_snps_up(tree: Tree) -> None:
        """Give one branch's SNPs to its parent, as a caller editing a loaded tree might."""
        node = next(n for n in tree.nodes.values() if n.snps and n.parent_name and n.depth > 1)
        parent = tree.get(node.parent_name)
        parent.snps = [*parent.snps, *node.snps]
        node.snps = []

    def test_a_tree_edited_after_the_table_was_read_gets_its_own_sites(
        self, data: Path, tree: Tree
    ) -> None:
        cached = self._from_table(data, tree)
        self._move_snps_up(tree)
        full = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data)), reference="grch38")

        assert cached.stored_index(tree, "grch38") is None
        from_table = HaplogroupClassifier(tree, cached, reference="grch38")
        assert self._index(from_table) == self._index(full)

    def test_a_table_written_for_an_edited_tree_isnt_read_for_the_file_s_tree(
        self, data: Path, tree: Tree
    ) -> None:
        full = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data)), reference="grch38")
        edited = Tree.from_json(data / "yfull_tree.json")
        self._move_snps_up(edited)
        assert edited.sha256 == tree.sha256
        snp_table.load_for_tree(_csv(data), edited)

        from_table = HaplogroupClassifier(
            tree, snp_table.load_for_tree(_csv(data), tree), reference="grch38"
        )
        assert self._index(from_table) == self._index(full)
        meta = snp_table.read_metadata(snp_table.table_path(_csv(data), tree.sha256))
        assert meta is not None and meta["tree_content"] == tree.content_sha256()

    def test_a_position_whose_synonyms_disagree_is_stored_as_left_out(
        self, data: Path, tree: Tree
    ) -> None:
        plain = HaplogroupClassifier(tree, SNPDatabase.load(_csv(data)), reference="grch38")
        branch, sites = next(
            (n, s)
            for n, s in plain._node_to_snp_info.items()
            if len(s) > 1 and n not in plain.polarity_conflicts
        )
        position, name = sites[0]
        snp = plain._snp_name_to_snp[name]
        fields = ["chrY", "point", "snp", position, position, ".", "+", ".", "FLIPPED", "FLIPPED"]
        row = [*fields, snp.derived, snp.ancestral, *[""] * 7]
        with _csv(data).open("a") as f:
            f.write(",".join(f'"{field}"' for field in row) + "\n")
        tree_path = data / "yfull_tree.json"
        nested = json.loads(tree_path.read_text())
        stack = [nested]
        while stack:
            node = stack.pop()
            if node["id"] == branch:
                node["snps"] += ", FLIPPED"
            stack += node.get("children", [])
        tree_path.write_text(json.dumps(nested))
        edited = Tree.from_json(tree_path)

        full = HaplogroupClassifier(edited, SNPDatabase.load(_csv(data)), reference="grch38")
        from_table = HaplogroupClassifier(
            edited, self._from_table(data, edited), reference="grch38"
        )

        assert branch not in plain.polarity_conflicts
        assert full.polarity_conflicts[branch] == [position]
        assert self._index(from_table) == self._index(full)

    def test_another_tree_or_build_gets_none(self, data: Path, tree: Tree) -> None:
        cached = self._from_table(data, tree)

        assert cached.stored_index(Tree.from_dict({"ROOT": ["A"]}), "grch38") is None
        assert cached.stored_index(tree, "grch37") is None

    def test_they_go_once_the_snps_can_have_been_changed(self, data: Path, tree: Tree) -> None:
        cached = self._from_table(data, tree)
        full = SNPDatabase.load(_csv(data))

        assert list(cached)  # makes the SNP objects, which a caller can then edit
        assert cached.stored_index(tree, "grch38") is None
        after = HaplogroupClassifier(tree, cached, reference="grch38")
        assert self._index(after) == self._index(
            HaplogroupClassifier(tree, full, reference="grch38")
        )

    @staticmethod
    def _sections(table: Path) -> tuple[bytes, dict[str, bytes]]:
        """A table's first line and its sections by name."""
        meta = snp_table.read_metadata(table)
        assert meta is not None
        first, body = table.read_bytes().split(b"\n", 1)
        parts = snp_table._split(body, meta["sections"])
        return first, dict(zip(snp_table.SECTIONS, parts, strict=True))

    @pytest.mark.parametrize(
        ("section", "damage"),
        [
            ("pairs", lambda b: b.replace(b"\t", b" ", 1)),  # a line with one field
            ("conflicts", lambda b: b"x\t1\n" + b),  # a node that isn't a number
            ("site_node", lambda b: b[:-1]),  # an array that isn't whole
            ("site_pair", lambda b: b[8:]),  # one site short
            ("parent", lambda b: b + b"\0" * 8),  # one node too many
            ("positions", lambda b: b[8:16] + b[:8] + b[16:]),  # out of order
        ],
        ids=lambda v: v if isinstance(v, str) else "",
    )
    def test_a_damaged_section_is_rebuilt(
        self, data: Path, tree: Tree, section: str, damage, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        self._from_table(data, tree)
        (table,) = _tables(data)
        first, sections = self._sections(table)
        assert damage(sections[section]) != sections[section]
        _rewrite_all(table, first, sections | {section: damage(sections[section])})
        full = SNPDatabase.load(_csv(data))
        loads = TestIntegrity._full_loads(monkeypatch)

        db = snp_table.load_for_tree(_csv(data), tree)

        assert loads == [_csv(data)]
        _same(db, full, tree, "grch38")

    @pytest.mark.parametrize(
        "sections",
        [None, [1, 2], [-1, *[5] * 13], "1,2,3", [10**9, *[0] * 13], [1.5, *[0] * 13]],
        ids=str,
    )
    def test_sizes_that_cant_be_the_sections_are_rebuilt(
        self, data: Path, tree: Tree, sections: object, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        assert len(snp_table.SECTIONS) == 14
        self._from_table(data, tree)
        (table,) = _tables(data)
        _rewrite_metadata(table, sections=sections)
        loads = TestIntegrity._full_loads(monkeypatch)

        snp_table.load_for_tree(_csv(data), tree)

        assert loads == [_csv(data)]

    @pytest.mark.parametrize("section", ["site_node", "site_position", "site_pair", "by_level"])
    def test_a_number_past_what_it_points_into_is_rebuilt(
        self, data: Path, tree: Tree, section: str, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        self._from_table(data, tree)
        (table,) = _tables(data)
        first, sections = self._sections(table)
        too_big = (10**6).to_bytes(8, "little")
        _rewrite_all(table, first, sections | {section: too_big + sections[section][8:]})
        loads = TestIntegrity._full_loads(monkeypatch)

        snp_table.load_for_tree(_csv(data), tree)

        assert loads == [_csv(data)]


def _rewrite_all(table: Path, first: bytes, sections: dict[str, bytes]) -> None:
    """Write a table whose metadata matches changed sections, so only the change is wrong."""
    meta = json.loads(first.decode().removeprefix(snp_table.MAGIC))
    body = b"".join(sections[name] for name in snp_table.SECTIONS)
    meta["body_sha256"] = hashlib.sha256(body).hexdigest()
    meta["sections"] = [len(sections[name]) for name in snp_table.SECTIONS]
    table.write_bytes((snp_table.MAGIC + json.dumps(meta)).encode() + b"\n" + body)


class TestSourceStat:
    """The CSV is hashed again only when its size or one of its times has changed."""

    @staticmethod
    def _count_hashes(monkeypatch: pytest.MonkeyPatch) -> list[Path]:
        hashed: list[Path] = []
        real = snp_table.file_sha256

        def counted(path: Path | str) -> str:
            hashed.append(Path(path))
            return real(path)

        monkeypatch.setattr(snp_table, "file_sha256", counted)
        return hashed

    def test_an_unchanged_csv_isnt_hashed_again(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        first = snp_table.load_for_tree(_csv(data), tree)
        hashed = self._count_hashes(monkeypatch)

        again = snp_table.load_for_tree(_csv(data), tree)

        assert not hashed
        assert again.source_sha256 == first.source_sha256 == snp_table.file_sha256(_csv(data))

    def test_a_touched_csv_is_hashed_once_and_the_table_kept(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        table = _tables(data)[0]
        body = table.read_bytes()[snp_table.METADATA_WIDTH :]
        os.utime(_csv(data), ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))
        hashed = self._count_hashes(monkeypatch)

        for _ in range(3):
            db = snp_table.load_for_tree(_csv(data), tree)

        assert hashed == [_csv(data)]
        assert isinstance(db, snp_table.TableDatabase)
        assert table.read_bytes()[snp_table.METADATA_WIDTH :] == body

    def test_a_csv_rewritten_at_the_same_size_is_read_anew(self, data: Path, tree: Tree) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        text = _csv(data).read_text()
        changed = text.replace('"NOTREE1"', '"NOTREX1"', 1)
        assert changed != text and len(changed) == len(text)
        _csv(data).write_text(changed)
        os.utime(_csv(data), ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))

        db = snp_table.load_for_tree(_csv(data), tree)

        assert db.source_sha256 == snp_table.file_sha256(_csv(data))
        meta = snp_table.read_metadata(_tables(data)[0])
        assert meta is not None and meta["source_sha256"] == db.source_sha256

    def test_a_csv_rewritten_at_the_same_size_with_its_old_time_is_read_anew(
        self, data: Path, tree: Tree
    ) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        before = _csv(data).stat()
        text = _csv(data).read_text()
        changed = text.replace('"NOTREE1"', '"NOTREX1"', 1)
        assert changed != text and len(changed) == len(text)
        time.sleep(0.01)  # so the change time moves on a coarse clock
        _csv(data).write_text(changed)
        os.utime(_csv(data), ns=(before.st_atime_ns, before.st_mtime_ns))
        assert _csv(data).stat().st_mtime_ns == before.st_mtime_ns

        db = snp_table.load_for_tree(_csv(data), tree)

        assert db.source_sha256 == snp_table.file_sha256(_csv(data))
        meta = snp_table.read_metadata(_tables(data)[0])
        assert meta is not None and meta["source_sha256"] == db.source_sha256

    def test_where_the_change_time_isnt_kept_the_csv_is_always_hashed(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(snp_table, "STAT_VOUCHES", False)
        snp_table.load_for_tree(_csv(data), tree)
        hashed = self._count_hashes(monkeypatch)

        for _ in range(2):
            db = snp_table.load_for_tree(_csv(data), tree)

        assert hashed == [_csv(data)] * 2
        assert isinstance(db, snp_table.TableDatabase)

    def test_a_table_the_caller_placed_is_never_rewritten_on_a_read(
        self, data: Path, tree: Tree, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        real = tmp_path / "kept" / "table.csv"
        real.parent.mkdir()
        snp_table.build_table(_csv(data), tree, real)
        real.chmod(0o640)
        link = tmp_path / "link.csv"
        link.symlink_to(real)
        content, inode = real.read_bytes(), real.stat().st_ino
        os.utime(_csv(data), ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))
        hashed = self._count_hashes(monkeypatch)

        for _ in range(2):
            db = snp_table.load_for_tree(_csv(data), tree, table=link)

        assert isinstance(db, snp_table.TableDatabase)
        assert link.is_symlink() and real.read_bytes() == content
        assert (real.stat().st_ino, real.stat().st_mode & 0o777) == (inode, 0o640)
        assert hashed == [_csv(data)] * 2

    def test_a_touched_csv_beside_a_table_that_cant_be_rewritten_still_loads(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        first = snp_table.load_for_tree(_csv(data), tree)
        os.utime(_csv(data), ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))

        def refuse(*_: object, **__: object) -> None:
            raise OSError("read-only")

        monkeypatch.setattr(snp_table.os, "replace", refuse)
        db = snp_table.load_for_tree(_csv(data), tree)

        assert isinstance(db, snp_table.TableDatabase)
        assert db.source_sha256 == first.source_sha256

    def test_a_csv_changed_while_it_was_hashed_isnt_recorded_as_seen(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        snp_table.load_for_tree(_csv(data), tree)
        os.utime(_csv(data), ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))
        real = snp_table.file_sha256

        def hash_then_touch(path: Path | str) -> str:
            found = real(path)
            os.utime(path, ns=(1_800_000_000_000_000_000, 1_800_000_000_000_000_000))
            return found

        with monkeypatch.context() as during:
            during.setattr(snp_table, "file_sha256", hash_then_touch)
            snp_table.load_for_tree(_csv(data), tree)
        hashed = self._count_hashes(monkeypatch)

        snp_table.load_for_tree(_csv(data), tree)

        assert hashed == [_csv(data)]

    def test_a_csv_changed_while_it_was_loaded_isnt_recorded_as_seen(
        self, data: Path, tree: Tree, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        real = SNPDatabase.load

        def load_then_touch(path: Path | str) -> SNPDatabase:
            db = real(path)
            os.utime(path, ns=(1_800_000_000_000_000_000, 1_800_000_000_000_000_000))
            return db

        with monkeypatch.context() as during:
            during.setattr(SNPDatabase, "load", staticmethod(load_then_touch))
            snp_table.load_for_tree(_csv(data), tree)

        meta = snp_table.read_metadata(_tables(data)[0])
        assert meta is not None and meta["source_stat"] is None
        hashed = self._count_hashes(monkeypatch)
        snp_table.load_for_tree(_csv(data), tree)
        assert hashed == [_csv(data)]
