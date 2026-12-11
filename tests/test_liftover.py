"""
Tests for building the GRCh37 SNP file by lifting the current GRCh38 one (task E2).

YBrowse's hg19 file has been frozen since 2017-12-17; its hg38 file is
current. The GRCh37 file is built from the hg38 one with UCSC's
hg38ToHg19 chain, and a 2017 file still in use is warned about.
"""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import pytest

from yallhap.liftover import (
    CHAIN_SHA256,
    LIFTED_SOURCE,
    lift_ybrowse,
    lift_ybrowse_to_grch37,
    unpublished_chain,
)
from yallhap.snps import SNPDatabase

HEADER = (
    '"seqid","source","type","start","end","score","strand","phase","Name","ID",'
    '"allele_anc","allele_der","YCC_haplogroup","ISOGG_haplogroup","mutation",'
    '"count_tested","count_derived","ref","comment"\n'
)

# hg38 chrY [0, 1000) -> [100, 1100) on the plus strand; [2000, 3000) -> the
# minus strand; [4000, 4500) -> chrX
CHAIN = (
    "chain 1000 chrY 57227415 + 0 1000 chrY 59373566 + 100 1100 1\n1000\n\n"
    "chain 1000 chrY 57227415 + 2000 3000 chrY 59373566 - 0 1000 2\n1000\n\n"
    "chain 1000 chrY 57227415 + 4000 4500 chrX 156040895 + 0 500 3\n500\n\n"
)


def _row(seqid: str, pos: int, name: str, source: str = "point") -> str:
    return (
        f'"{seqid}","{source}","snp","{pos}","{pos}",".","+",".","{name}","{name}",'
        f'"C","T","R1b","R1b","C to T","0","0","ref","."\n'
    )


FIXTURE_CHAINS = Path(__file__).parent / "fixtures" / "liftover"
T2T_CHRY = 62460029


def _files(tmp_path: Path, target_chry: int = 59373566) -> tuple[Path, Path]:
    hg38 = tmp_path / "ybrowse_snps_grch38.csv"
    hg38.write_text(
        HEADER
        + _row("chrY", 10, "S10")  # lifts to 110
        + _row("chrY", 5000, "S5000")  # outside the chain
        + _row("chrY", 2500, "S2500")  # minus strand
        + _row("chrY", 4100, "S4100")  # lands on chrX
        + _row("CP086569.1", 10, "OTHER")  # not GRCh38 chrY
    )
    chain = tmp_path / "hg38ToHg19.over.chain"
    chain.write_text(CHAIN.replace("chrY 59373566", f"chrY {target_chry}"))
    return hg38, chain


class TestLift:
    def test_plus_strand_sites_are_lifted_and_the_rest_counted(self, tmp_path: Path) -> None:
        hg38, chain = _files(tmp_path)
        dest = tmp_path / "ybrowse_snps_grch37.csv"

        summary = lift_ybrowse_to_grch37(hg38, chain, dest)

        assert (summary.rows, summary.lifted) == (4, 1)
        assert (summary.unmapped, summary.other_strand, summary.other_contig) == (1, 1, 1)
        with open(dest, newline="") as f:
            rows = list(csv.DictReader(f))
        assert [(r["Name"], r["seqid"], r["start"], r["end"]) for r in rows] == [
            ("S10", "hg19ChrY", "110", "110")
        ]
        assert rows[0]["source"] == LIFTED_SOURCE
        assert not dest.with_name(dest.name + ".part").exists()

    def test_lifted_file_loads_as_grch37_and_says_where_it_came_from(self, tmp_path: Path) -> None:
        hg38, chain = _files(tmp_path)
        dest = tmp_path / "ybrowse_snps_grch37.csv"
        lift_ybrowse_to_grch37(hg38, chain, dest)

        db = SNPDatabase.from_ybrowse_gff_csv(dest)

        assert db.get_by_name("S10").position_grch37 == 110
        assert db.lifted_from == "hg38ToHg19"

    def test_2017_ybrowse_file_is_not_marked_lifted(self) -> None:
        minitree37 = Path(__file__).parent / "fixtures" / "minitree" / "snps_grch37.csv"

        assert SNPDatabase.from_ybrowse_gff_csv(minitree37).lifted_from is None


class TestFrozenFileWarning:
    def test_loading_the_2017_file_warns(self, capsys) -> None:
        from yallhap.cli import _load_snp_database

        _load_snp_database(Path(__file__).parent / "fixtures" / "minitree" / "snps_grch37.csv")

        err = capsys.readouterr().err
        assert "2017-12-17" in err
        assert "yallhap download" in err

    def test_lifted_file_does_not_warn(self, tmp_path: Path, capsys) -> None:
        from yallhap.cli import _load_snp_database

        hg38, chain = _files(tmp_path)
        dest = tmp_path / "ybrowse_snps_grch37.csv"
        lift_ybrowse_to_grch37(hg38, chain, dest)

        _load_snp_database(dest)

        assert "2017" not in capsys.readouterr().err


class TestT2T:
    """E5: T2T positions are lifted once, into a file of their own."""

    def test_t2t_file_is_marked_and_loads_as_t2t(self, tmp_path: Path) -> None:
        hg38, chain = _files(tmp_path, T2T_CHRY)
        dest = tmp_path / "ybrowse_snps_t2t.csv"

        summary = lift_ybrowse(hg38, chain, dest, "t2t")

        assert summary.lifted == 1
        db = SNPDatabase.from_ybrowse_gff_csv(dest)
        snp = db.get_by_name("S10")
        assert (snp.position_t2t, snp.position_grch38) == (110, None)
        assert db.lifted_from == "grch38-chm13v2"

    def test_t2t_file_is_used_without_lifting_again(self, tmp_path: Path) -> None:
        from yallhap.cli import _prepare_t2t_database

        hg38, chain = _files(tmp_path, T2T_CHRY)
        dest = tmp_path / "ybrowse_snps_t2t.csv"
        lift_ybrowse(hg38, chain, dest, "t2t")
        db = SNPDatabase.from_ybrowse_gff_csv(dest)

        # no chains in this data directory: they aren't needed
        assert _prepare_t2t_database(db, tmp_path / "empty") is db


class TestChainDirection:
    """A1b: a chain that maps the wrong way, or to the wrong build, is refused before any row is written."""

    M269_GRCH38, M269_T2T = 20577481, 21452686

    def _m269(self, tmp_path: Path) -> Path:
        hg38 = tmp_path / "ybrowse_snps_grch38.csv"
        hg38.write_text(HEADER + _row("chrY", self.M269_GRCH38, "M269"))
        return hg38

    def test_the_t2t_chain_lifts_m269_to_its_published_position(self, tmp_path: Path) -> None:
        dest = tmp_path / "ybrowse_snps_t2t.csv"

        lift_ybrowse(
            self._m269(tmp_path), FIXTURE_CHAINS / "grch38-chm13v2.chrY.chain", dest, "t2t"
        )

        assert SNPDatabase.from_ybrowse_gff_csv(dest).get_by_name("M269").position_t2t == (
            self.M269_T2T
        )

    def test_a_reversed_t2t_chain_is_refused_and_nothing_is_written(self, tmp_path: Path) -> None:
        # 1.x saved the CHM13 -> GRCh38 chain under the name grch38-chm13v2.chain
        dest = tmp_path / "ybrowse_snps_t2t.csv"

        with pytest.raises(ValueError, match="wrong direction"):
            lift_ybrowse(
                self._m269(tmp_path), FIXTURE_CHAINS / "chm13v2-grch38.chrY.chain", dest, "t2t"
            )

        assert not dest.exists()
        assert not dest.with_name(dest.name + ".part").exists()

    def test_a_gzipped_reversed_chain_is_refused(self, tmp_path: Path) -> None:
        chain = tmp_path / "chain.gz"
        chain.write_bytes(
            gzip.compress((FIXTURE_CHAINS / "chm13v2-grch38.chrY.chain").read_bytes())
        )

        with pytest.raises(ValueError, match="wrong direction"):
            lift_ybrowse(self._m269(tmp_path), chain, tmp_path / "out.csv", "t2t")

    def test_a_chain_to_another_build_is_refused(self, tmp_path: Path) -> None:
        # the T2T chain handed to the GRCh37 lift: right source, wrong target
        with pytest.raises(ValueError, match="GRCh37"):
            lift_ybrowse(
                self._m269(tmp_path),
                FIXTURE_CHAINS / "grch38-chm13v2.chrY.chain",
                tmp_path / "out.csv",
                "grch37",
            )

    def test_a_chain_without_chry_is_refused(self, tmp_path: Path) -> None:
        chain = tmp_path / "chrX.chain"
        chain.write_text("chain 1000 chrX 156040895 + 0 1000 chrX 156040895 + 0 1000 1\n1000\n\n")

        with pytest.raises(ValueError, match="no chrY"):
            lift_ybrowse(self._m269(tmp_path), chain, tmp_path / "out.csv", "t2t")

    def test_a_truncated_gzipped_chain_is_refused_cleanly(self, tmp_path: Path) -> None:
        whole = gzip.compress((FIXTURE_CHAINS / "grch38-chm13v2.chrY.chain").read_bytes())
        chain = tmp_path / "chain.gz"
        chain.write_bytes(whole[: len(whole) // 2])

        with pytest.raises(ValueError, match="chain.gz"):
            lift_ybrowse(self._m269(tmp_path), chain, tmp_path / "out.csv", "t2t")


class TestUnpublishedChain:
    """A1b: a lifted file records which chain built it; one built from another chain is found."""

    def _lifted(self, tmp_path: Path, chain_sha256: str) -> Path:
        csv_path = tmp_path / "ybrowse_snps_t2t.csv"
        csv_path.write_text(HEADER)
        derived = {"liftover/grch38-chm13v2.chain": chain_sha256, "ybrowse_snps_grch38.csv": "a"}
        (tmp_path / "MANIFEST.json").write_text(
            json.dumps({csv_path.name: {"derived_from": derived}})
        )
        return csv_path

    def test_built_from_the_published_chain(self, tmp_path: Path) -> None:
        path = self._lifted(tmp_path, CHAIN_SHA256["grch38-chm13v2.chain"])
        assert unpublished_chain(path) is None

    def test_built_from_another_chain(self, tmp_path: Path) -> None:
        path = self._lifted(tmp_path, "0" * 64)
        assert unpublished_chain(path) == "liftover/grch38-chm13v2.chain"

    def test_no_record_is_not_flagged(self, tmp_path: Path) -> None:
        path = tmp_path / "ybrowse_snps_t2t.csv"
        path.write_text(HEADER)
        assert unpublished_chain(path) is None

    def test_an_unreadable_manifest_is_not_flagged(self, tmp_path: Path) -> None:
        path = self._lifted(tmp_path, "0" * 64)
        (tmp_path / "MANIFEST.json").write_text("{not json")
        assert unpublished_chain(path) is None

    def test_loading_a_file_built_from_another_chain_fails(self, tmp_path: Path) -> None:
        from yallhap.cli import _load_snp_database

        dest = tmp_path / "ybrowse_snps_t2t.csv"
        hg38 = tmp_path / "ybrowse_snps_grch38.csv"
        hg38.write_text(HEADER + _row("chrY", 20577481, "M269"))
        lift_ybrowse(hg38, FIXTURE_CHAINS / "grch38-chm13v2.chrY.chain", dest, "t2t")
        (tmp_path / "MANIFEST.json").write_text(
            json.dumps({dest.name: {"derived_from": {"liftover/grch38-chm13v2.chain": "0" * 64}}})
        )

        with pytest.raises(ValueError, match="yallhap download --t2t"):
            _load_snp_database(dest)
        # the Python API refuses it too
        with pytest.raises(ValueError, match="not the published chain"):
            SNPDatabase.load(dest)
