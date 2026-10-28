"""
Tests for building the GRCh37 SNP file by lifting the current GRCh38 one (task E2).

YBrowse's hg19 file has been frozen since 2017-12-17; its hg38 file is
current. The GRCh37 file is built from the hg38 one with UCSC's
hg38ToHg19 chain, and a 2017 file still in use is warned about.
"""

from __future__ import annotations

import csv
from pathlib import Path

from yallhap.liftover import LIFTED_SOURCE, lift_ybrowse, lift_ybrowse_to_grch37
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


def _files(tmp_path: Path) -> tuple[Path, Path]:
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
    chain.write_text(CHAIN)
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
        hg38, chain = _files(tmp_path)
        dest = tmp_path / "ybrowse_snps_t2t.csv"

        summary = lift_ybrowse(hg38, chain, dest, "t2t")

        assert summary.lifted == 1
        db = SNPDatabase.from_ybrowse_gff_csv(dest)
        snp = db.get_by_name("S10")
        assert (snp.position_t2t, snp.position_grch38) == (110, None)
        assert db.lifted_from == "grch38-chm13v2"

    def test_t2t_file_is_used_without_lifting_again(self, tmp_path: Path) -> None:
        from yallhap.cli import _prepare_t2t_database

        hg38, chain = _files(tmp_path)
        dest = tmp_path / "ybrowse_snps_t2t.csv"
        lift_ybrowse(hg38, chain, dest, "t2t")
        db = SNPDatabase.from_ybrowse_gff_csv(dest)

        # no chains in this data directory: they aren't needed
        assert _prepare_t2t_database(db, tmp_path / "empty") is db
