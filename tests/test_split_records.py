"""A site split over several VCF records reads as the one call it is (gnomAD, `bcftools norm -m -`)."""

from __future__ import annotations

from itertools import permutations
from pathlib import Path

import pysam
import pytest
from minitree import load_snp_db, load_tree, site_alleles, true_calls

from yallhap.classifier import HaplogroupClassifier, read_batches
from yallhap.vcf import Variant, VCFReader, merge_split_records

BASES = "ACGT"


def _snp(
    alt: str,
    genotype: int | None,
    quality: int | None = 45,
    depth: int | None = 15,
    reads: tuple[int, ...] | None = None,
) -> Variant:
    return Variant("Y", 100, "G", (alt,), genotype, depth, quality, reads)


def _merge(*records: Variant) -> Variant:
    """The merged call, checked to be the same for every order of the records."""
    merged = [merge_split_records(order) for order in permutations(records)]
    assert merged[0] is not None and all(m == merged[0] for m in merged)
    return merged[0]


class TestMergeSplitRecords:
    def test_alt_wins(self) -> None:
        merged = _merge(_snp("C", 1), _snp("A", 0), _snp("T", 0))
        assert merged.called_allele == "C" and merged.alt == ("A", "C", "T")

    def test_reference_on_every_record_is_reference(self) -> None:
        assert _merge(_snp("C", 0), _snp("A", 0)).called_allele == "G"

    def test_a_missing_record_does_not_hide_a_call(self) -> None:
        merged = _merge(_snp("C", 0), _snp("A", None, quality=None, depth=None))
        assert (merged.called_allele, merged.quality, merged.depth) == ("G", 45, 15)

    def test_lowest_quality_and_depth_of_the_calling_records_count(self) -> None:
        merged = _merge(_snp("C", 0, 5, 9), _snp("A", 0, 99, 30), _snp("T", 0, None, None))
        assert (merged.quality, merged.depth) == (5, 9)
        carrier = _merge(_snp("C", 1, 60, 20), _snp("A", 0, 5, 9))
        assert (carrier.quality, carrier.depth) == (60, 20)

    def test_two_different_alts_are_no_call(self) -> None:
        merged = _merge(_snp("C", 1), _snp("A", 1), _snp("T", 0))
        assert merged.called_allele is None and merged.heterozygous

    def test_two_alts_with_a_clear_majority_of_reads_are_the_larger(self) -> None:
        merged = _merge(_snp("C", 1, reads=(0, 15)), _snp("A", 1, reads=(0, 3)))
        assert merged.called_allele == "C" and merged.heterozygous

    def test_an_unresolved_call_is_not_read_as_reference(self) -> None:
        unresolved = Variant("Y", 100, "G", ("C",), None, 15, 45, heterozygous=True)
        merged = _merge(unresolved, _snp("A", 0))
        assert merged.called_allele is None and merged.heterozygous

    def test_a_withheld_call_with_alt_reads_is_not_read_as_reference(self) -> None:
        # HG01051, chrY:11214389 in gnomAD v3.1.2: G>A "./." with reads 3,15; G>T 0 with 18,0
        withheld = _snp("A", None, reads=(3, 15))
        assert _merge(withheld, _snp("T", 0, reads=(18, 0))).called_allele is None
        no_alt_reads = _snp("A", None, reads=(18, 0))
        assert _merge(no_alt_reads, _snp("T", 0, reads=(18, 0))).called_allele == "G"

    def test_repeated_alt_is_that_alt(self) -> None:
        merged = _merge(_snp("C", 1), _snp("C", 1))
        assert merged.called_allele == "C" and merged.alt == ("C",)

    @pytest.mark.parametrize("other_reference", [15, 0], ids=["gnomAD", "subset"])
    def test_reads_of_a_carrier(self, other_reference: int) -> None:
        # gnomAD counts the C reads as reference on the A record
        merged = _merge(_snp("C", 1, reads=(0, 15)), _snp("A", 0, reads=(other_reference, 0)))
        assert merged.allele_depth == (0, 0, 15) and merged.support_ratio == 1.0

    def test_reads_of_a_reference_call_keep_every_alt(self) -> None:
        merged = _merge(_snp("C", 0, reads=(24, 6)), _snp("A", 0, reads=(30, 0)))
        assert (merged.alt, merged.allele_depth) == (("A", "C"), (24, 0, 6))

    def test_reads_are_unknown_when_the_calling_record_has_none(self) -> None:
        merged = _merge(_snp("C", 1), _snp("A", 0, reads=(15, 0)))
        assert merged.called_allele == "C" and merged.allele_depth is None

    def test_a_record_without_reads_keeps_the_callers_reads(self) -> None:
        merged = _merge(_snp("C", 1, reads=(1, 14)), _snp("A", None))
        assert (merged.alt, merged.allele_depth) == (("C",), (1, 14))

    def test_spanning_deletion_is_neither_allele(self) -> None:
        assert _merge(_snp("C", 0), _snp("*", 1)).called_allele == "*"

    def test_one_snp_record_is_returned_as_it_is(self) -> None:
        indel = Variant("Y", 100, "GA", ("G",), genotype=1, depth=15, quality=45)
        snp = _snp("C", 0)
        assert merge_split_records([snp, indel]) is snp
        assert merge_split_records([indel, snp]) is snp
        assert merge_split_records([indel]) is None


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38")


def _write(path: Path, rows: list[str], samples: tuple[str, ...] = ("man",)) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">',
        "\t".join(
            ["#CHROM", *["POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"], *samples]
        ),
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


def test_each_man_keeps_his_own_allele(clf: HaplogroupClassifier, tmp_path: Path) -> None:
    pos = min(site_alleles(clf))
    rows = [
        f"chrY\t{pos}\t.\tG\tC\t.\tPASS\t.\tGT:DP:GQ\t1:30:99\t0:30:99\t0:30:99\t.:.:.",
        f"chrY\t{pos}\t.\tG\tA\t.\tPASS\t.\tGT:DP:GQ\t0:30:99\t1:30:99\t0:30:99\t.:.:.",
    ]
    men = {"c": "C", "a": "A", "g": "G", "none": None}
    vcf = _write(tmp_path / "men.vcf", rows, tuple(men))
    batch = read_batches([clf], vcf, list(men))[0]
    for man, allele in men.items():
        assert batch[man][pos].called_allele == allele
        assert clf._read_vcf_variants(vcf, man)[0][pos].called_allele == allele
        with VCFReader(vcf, man) as reader:
            found = reader.get_variant_at_position(pos)
        assert found is not None and found.called_allele == allele


def test_low_quality_alt_is_not_read_as_reference(tmp_path: Path) -> None:
    clf = HaplogroupClassifier(load_tree(), load_snp_db(), reference="grch38", min_quality=20)
    pos, (anc, der) = next(iter(sorted(site_alleles(clf).items())))
    other = next(b for b in BASES if b not in (anc, der))
    rows = [
        f"chrY\t{pos}\t.\t{anc}\t{der}\t.\tPASS\t.\tGT:DP:GQ\t1:30:5",
        f"chrY\t{pos}\t.\t{anc}\t{other}\t.\tPASS\t.\tGT:DP:GQ\t0:30:99",
    ]
    vcf = _write(tmp_path / "low.vcf", rows)
    assert read_batches([clf], vcf, ["man"])[0]["man"] == {}
    assert clf._read_vcf_variants(vcf)[0] == {}
