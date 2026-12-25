"""A site split over several VCF records reads as the one call it is (gnomAD, `bcftools norm -m -`)."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest
from minitree import load_snp_db, load_tree, site_alleles, true_calls

from yallhap.classifier import HaplogroupClassifier, read_batches
from yallhap.vcf import Variant, merge_split_records

BASES = "ACGT"


def _snp(alt: str, genotype: int | None, ref: str = "G", depth: int = 15) -> Variant:
    return Variant("Y", 100, ref, (alt,), genotype=genotype, depth=depth, quality=45)


class TestMergeSplitRecords:
    def test_alt_wins_in_either_order(self) -> None:
        carrier, other = _snp("C", 1), _snp("A", 0)
        for records in ([carrier, other], [other, carrier]):
            assert merge_split_records(records) is carrier

    def test_reference_on_every_record_is_reference(self) -> None:
        merged = merge_split_records([_snp("C", 0), _snp("A", 0)])
        assert merged is not None and merged.called_allele == "G"

    def test_a_missing_record_does_not_hide_a_call(self) -> None:
        called = _snp("C", 0)
        assert merge_split_records([called, _snp("A", None)]) is called
        assert merge_split_records([_snp("A", None), called]) is called

    def test_two_different_alts_are_no_call(self) -> None:
        merged = merge_split_records([_snp("C", 1), _snp("A", 1), _snp("T", 0)])
        assert merged is not None and merged.called_allele is None and merged.heterozygous

    def test_an_unresolved_call_is_not_read_as_reference(self) -> None:
        unresolved = Variant("Y", 100, "G", ("C",), depth=15, quality=45, heterozygous=True)
        assert merge_split_records([unresolved, _snp("A", 0)]) is unresolved

    def test_repeated_alt_is_that_alt(self) -> None:
        merged = merge_split_records([_snp("C", 1), _snp("C", 1)])
        assert merged is not None and merged.called_allele == "C"

    def test_indels_are_left_out(self) -> None:
        indel = Variant("Y", 100, "GA", ("G",), genotype=1, depth=15, quality=45)
        snp = _snp("C", 0)
        assert merge_split_records([snp, indel]) is snp
        assert merge_split_records([indel]) is None


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")


def _write(path: Path, rows: list[str]) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tman",
    ]
    path.write_text("\n".join(head + rows) + "\n")
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return Path(f"{path}.gz")


@pytest.fixture(scope="module", params=["alt first", "alt last"])
def split_vcf(
    clf: HaplogroupClassifier, tmp_path_factory: pytest.TempPathFactory, request
) -> tuple[Path, Path]:
    """The same R-L21 man with one record per site, and with every site split in two."""
    alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
    single, split = [], []
    for pos in sorted(calls):
        anc, der = alleles[pos]
        row = "chrY\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT:DP:GQ\t{}:30:99"
        true = row.format(pos, anc, der, calls[pos])
        other = row.format(pos, anc, next(b for b in BASES if b not in (anc, der)), 0)
        single.append(true)
        split += [true, other] if request.param == "alt first" else [other, true]
    folder = tmp_path_factory.mktemp("split")
    return _write(folder / "single.vcf", single), _write(folder / "split.vcf", split)


@pytest.mark.parametrize("bayesian", [False, True])
def test_split_and_joined_files_give_the_same_call(
    clf: HaplogroupClassifier, split_vcf: tuple[Path, Path], bayesian: bool
) -> None:
    engine = HaplogroupClassifier(clf.tree, clf.snp_db, reference="grch38", bayesian=bayesian)
    joined, split = (engine.classify(p) for p in split_vcf)
    assert joined.haplogroup == "R-L21"
    assert (split.haplogroup, split.confidence) == (joined.haplogroup, joined.confidence)


def test_batch_reads_split_records_too(
    clf: HaplogroupClassifier, split_vcf: tuple[Path, Path]
) -> None:
    joined, split = (read_batches([clf], p, ["man"])[0]["man"] for p in split_vcf)
    assert {p: v.called_allele for p, v in split.items()} == {
        p: v.called_allele for p, v in joined.items()
    }


def test_low_quality_alt_is_not_read_as_reference(
    clf: HaplogroupClassifier, tmp_path: Path
) -> None:
    pos, (anc, der) = next(iter(sorted(site_alleles(clf).items())))
    other = next(b for b in BASES if b not in (anc, der))
    rows = [
        f"chrY\t{pos}\t.\t{anc}\t{der}\t.\tPASS\t.\tGT:DP:GQ\t1:30:5",
        f"chrY\t{pos}\t.\t{anc}\t{other}\t.\tPASS\t.\tGT:DP:GQ\t0:30:99",
    ]
    assert read_batches([clf], _write(tmp_path / "low.vcf", rows), ["man"])[0]["man"] == {}
