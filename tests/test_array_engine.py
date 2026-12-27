"""
The array engine against the code it replaced, call for call.

`_score_haplogroups`, `BayesianClassifier.compute_posteriors` and `read_batch` are the
reference: they read and score one Variant at a time. Classifying goes through
yallhap.fast_vcf, yallhap.fast_bam and yallhap.engine instead, and must give the same
counts, the same posteriors and the same call.
"""

from __future__ import annotations

import gzip
import itertools
import random
from pathlib import Path

import pysam
import pytest
from minitree import VARIED_TARGETS, load_snp_db, load_tree, site_alleles, true_calls

from yallhap import fast_vcf
from yallhap.calls import SampleCalls
from yallhap.classifier import HaplogroupClassifier
from yallhap.damage_evidence import damage_rate_is_low
from yallhap.vcf import VCFReader

TARGETS = sorted(set(VARIED_TARGETS))
OPTIONS = [
    dict(zip(("bayesian", "ancient_mode", "transversions_only"), flags, strict=True))
    for flags in itertools.product([False, True], repeat=3)
]
FILTERS = [{}, {"min_depth": 1, "min_quality": 0}, {"damage_rescale": "moderate"}]
FORMATS = [
    ("GT", "{g}"),
    ("GT:DP:GQ", "{g}:{dp}:{gq}"),
    ("GT:AD:DP:GQ", "{g}:{ad}:{dp}:{gq}"),
    ("GT:AD", "{g}:{ad}"),
]


def _noisy_vcf(path: Path, clf: HaplogroupClassifier, seed: int, n_samples: int = 6) -> Path:
    """
    A VCF of men with errors, gaps, shallow calls, several FORMATs, third alleles and
    positions split over two records.
    """
    rng = random.Random(seed)
    alleles = site_alleles(clf)
    names = [f"S{i}" for i in range(n_samples)]
    truth = [true_calls(clf, rng.choice(TARGETS)) for _ in names]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrY,length=57227415>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]
        ),
    ]

    def cell(template: str, allele: int | None, n_alleles: int) -> str:
        if allele is None or rng.random() < 0.1:
            return template.format(g=".", ad=",".join("." * n_alleles), dp=".", gq=".")
        dp = rng.choice([1, 3, 9, 10, 30])
        wrong = rng.choice([0, 0, 0, 1, dp // 2])
        counts = [0] * n_alleles
        counts[allele] = dp - wrong
        counts[(allele + 1) % n_alleles] += wrong
        gq = rng.choice([0, 5, 19, 20, 60, "."])
        return template.format(g=allele, ad=",".join(map(str, counts)), dp=dp, gq=gq)

    for pos in sorted(alleles):
        ref, alt = alleles[pos]
        fmt, template = rng.choice(FORMATS)
        called = [
            (1 - c if rng.random() < 0.05 else c) if rng.random() < 0.8 else None
            for c in (t.get(pos) for t in truth)
        ]
        called = [c if c in (0, 1) else None for c in called]
        kind = rng.random()
        if kind < 0.1:  # a third allele, which some men carry
            other = next(b for b in "ACGT" if b not in (ref, alt))
            cells = [
                cell(template, rng.choice([c, 2]) if c is not None else None, 3) for c in called
            ]
            lines.append(
                "\t".join(
                    ["chrY", str(pos), ".", ref, f"{alt},{other}", ".", ".", ".", fmt, *cells]
                )
            )
        elif kind < 0.2:  # the position split over two records
            other = next(b for b in "ACGT" if b not in (ref, alt))
            for record_alt, carried in (
                (alt, called),
                (other, [0 if c == 0 else None for c in called]),
            ):
                cells = [cell(template, c, 2) for c in carried]
                lines.append(
                    "\t".join(["chrY", str(pos), ".", ref, record_alt, ".", ".", ".", fmt, *cells])
                )
        else:
            cells = [cell(template, c, 2) for c in called]
            lines.append("\t".join(["chrY", str(pos), ".", ref, alt, ".", ".", ".", fmt, *cells]))
    path.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(path), preset="vcf", force=True))


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def noisy(tree, tmp_path_factory) -> list[Path]:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    folder = tmp_path_factory.mktemp("noisy")
    return [_noisy_vcf(folder / f"n{seed}.vcf", clf, seed) for seed in range(4)]


def _reference_call_parts(clf: HaplogroupClassifier, variants: dict) -> tuple:
    """The counts, and for the Bayesian engine the posteriors, as the replaced code gives them."""
    bayes = clf._bayesian_classifier
    counts = clf._score_haplogroups(variants, damage_filter=clf.ancient_mode and bayes is None)
    posteriors = None
    if bayes is not None:
        posteriors = bayes.compute_posteriors(variants, is_ancient=clf.ancient_mode)
    return counts, posteriors


@pytest.mark.parametrize("options", OPTIONS, ids=str)
@pytest.mark.parametrize("filters", FILTERS, ids=str)
def test_counts_and_posteriors_are_the_replaced_codes(tree, noisy, options, filters) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", **options, **filters)
    for vcf in noisy:
        samples = list(pysam.VariantFile(str(vcf)).header.samples)
        old = clf.read_batch(vcf, samples)
        with VCFReader(vcf) as reader:
            new = {s: c for c, s in clf._read_calls(reader, samples)}
        for sample in samples:
            assert new[sample].variants() == old[sample]
            counts, posteriors = _reference_call_parts(clf, old[sample])
            hits = clf._engine.hits(new[sample])
            if clf._bayesian_classifier is None:
                low = damage_rate_is_low if clf.ancient_mode else None
                assert dict(clf._engine.scores(hits, low)) == {
                    name: c for name, c in counts.items() if _touched(c)
                }
            else:
                got = clf._engine.posteriors(clf._engine.evidence(hits), clf._log_prior)
                assert got == posteriors


def _touched(counts: dict) -> bool:
    return bool(counts["derived"] or counts["ancestral"] or counts.get("damage"))


@pytest.mark.parametrize("options", OPTIONS, ids=str)
def test_every_route_gives_one_call(tree, noisy, options) -> None:
    """classify, classify_batch and classify_variants agree, field for field."""
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", **options)
    vcf = noisy[0]
    samples = list(pysam.VariantFile(str(vcf)).header.samples)
    batch = clf.classify_batch(vcf, samples)
    old = clf.read_batch(vcf, samples)
    for sample, call in zip(samples, batch, strict=True):
        assert clf.classify(vcf, sample).to_dict() == call.to_dict()
        assert clf.classify_variants(old[sample], sample).to_dict() == call.to_dict()
    assert [c.sample for c in clf.classify_batch(vcf, samples[::-1])] == samples[::-1]
    assert [c.sample for c in clf.classify_batch(vcf, [samples[2], samples[2]])] == [samples[2]] * 2


def test_text_and_pysam_read_the_same_calls(tree, noisy, monkeypatch) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    for vcf in noisy:
        samples = list(pysam.VariantFile(str(vcf)).header.samples)[::2]
        with VCFReader(vcf) as reader:
            text = [c.variants() for c, _ in clf._read_calls(reader, samples)]

        def not_plain(*_args: object) -> None:
            raise fast_vcf.NotPlain("for this test")

        with monkeypatch.context() as patched, VCFReader(vcf) as reader:
            patched.setattr(fast_vcf, "_read_text", not_plain)
            through_pysam = [c.variants() for c, _ in clf._read_calls(reader, samples)]
        assert text == through_pysam and any(text)


@pytest.mark.parametrize(
    "change",
    [
        ('Type=Integer,Description="d"', 'Type=Float,Description="d"'),  # DP and GQ as floats
        ("ID=AD,Number=R,Type=Integer", "ID=AD,Number=.,Type=String"),
        ('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n', ""),  # GQ undeclared
    ],
)
def test_a_header_the_text_cant_be_trusted_under_goes_through_pysam(
    tree, noisy, tmp_path, change
) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    text = gzip.decompress(noisy[1].read_bytes()).decode()
    assert change[0] in text
    odd = tmp_path / "odd.vcf"
    odd.write_text(text.replace(*change))
    vcf = Path(pysam.tabix_index(str(odd), preset="vcf", force=True))
    samples = list(pysam.VariantFile(str(vcf)).header.samples)

    def new_route() -> dict:
        with VCFReader(vcf) as reader:
            return {s: c.variants() for c, s in clf._read_calls(reader, samples)}

    # pysam gives such a field as text, which the replaced code can't compare with a
    # number: whatever it does, a value or that error, the new route does too
    old, new = _outcome(lambda: clf.read_batch(vcf, samples)), _outcome(new_route)
    assert old == new


def _outcome(run) -> object:
    try:
        return run()
    except TypeError as e:
        return type(e)


def test_a_bcf_reads_as_the_vcf_it_was_made_from(tree, noisy, tmp_path) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    bcf = tmp_path / "n.bcf"
    with (
        pysam.VariantFile(str(noisy[2])) as source,
        pysam.VariantFile(str(bcf), "wb", header=source.header) as out,
    ):
        for record in source:
            out.write(record)
    pysam.tabix_index(str(bcf), preset="bcf", force=True)
    expected = [c.to_dict() for c in clf.classify_batch(noisy[2], ["S1", "S4"])]

    assert [c.to_dict() for c in clf.classify_batch(bcf, ["S1", "S4"])] == expected


def _plain_copy(source: Path, folder: Path, change=lambda text: text, **index: bool) -> Path:
    """A bgzipped copy of a VCF with its text changed, indexed as asked."""
    plain = folder / "copy.vcf"
    plain.write_bytes(change(gzip.decompress(source.read_bytes()).decode()).encode("latin-1"))
    return Path(pysam.tabix_index(str(plain), preset="vcf", force=True, **index))


def _through_pysam(monkeypatch) -> list[int]:
    """Counts the reads that leave the text route."""
    calls: list[int] = []
    real = fast_vcf._read_pysam

    def counted(*args: object) -> object:
        calls.append(1)
        return real(*args)

    monkeypatch.setattr(fast_vcf, "_read_pysam", counted)
    return calls


def test_a_csi_index_is_read_as_a_tbi_one(tree, noisy, tmp_path, monkeypatch) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    vcf = _plain_copy(noisy[0], tmp_path, csi=True)
    assert vcf.with_name(vcf.name + ".csi").exists()
    assert not vcf.with_name(vcf.name + ".tbi").exists()
    expected = [c.to_dict() for c in clf.classify_batch(noisy[0], ["S1", "S3"])]
    left = _through_pysam(monkeypatch)

    assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S3"])] == expected
    assert not left


def test_the_csi_index_is_used_when_a_tbi_lies_beside_it(tree, noisy, tmp_path) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    short = tmp_path / "short"
    short.mkdir()
    stale = _plain_copy(noisy[0], short, lambda text: "\n".join(text.split("\n")[:40]) + "\n")
    vcf = _plain_copy(noisy[0], tmp_path, csi=True)
    stale.with_name(stale.name + ".tbi").rename(vcf.with_name(vcf.name + ".tbi"))
    expected = [c.to_dict() for c in clf.classify_batch(noisy[0], ["S1", "S3"])]

    assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S3"])] == expected


def test_an_index_the_text_reader_cant_find_goes_through_pysam(tree, noisy, tmp_path) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    vcf = _plain_copy(noisy[0], tmp_path)
    index = vcf.with_name(vcf.name + ".tbi")
    index.rename(vcf.with_suffix(".tbi"))  # copy.vcf.tbi beside copy.vcf.gz, which htslib finds
    expected = [c.to_dict() for c in clf.classify_batch(noisy[0], ["S1", "S3"])]

    assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S3"])] == expected


def test_a_bcf_is_read_in_several_chunks_of_samples(tree, noisy, tmp_path, monkeypatch) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    bcf = tmp_path / "n.bcf"
    with (
        pysam.VariantFile(str(noisy[2])) as source,
        pysam.VariantFile(str(bcf), "wb", header=source.header) as out,
    ):
        for record in source:
            out.write(record)
    pysam.tabix_index(str(bcf), preset="bcf", force=True)
    samples = list(pysam.VariantFile(str(bcf)).header.samples)
    expected = [c.to_dict() for c in clf.classify_batch(noisy[2], samples)]
    monkeypatch.setattr("yallhap.classifier.SAMPLES_AT_ONCE", 2)

    assert [c.to_dict() for c in clf.classify_batch(bcf, samples)] == expected


def test_a_byte_that_isnt_utf8_away_from_the_calls_is_read_past(
    tree, noisy, tmp_path, monkeypatch
) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    vcf = _plain_copy(
        noisy[0], tmp_path, lambda text: text.replace("\t.\t.\t.\tGT", "\t.\t.\tN=\xe9\tGT")
    )
    assert b"N=\xe9" in gzip.decompress(vcf.read_bytes())
    expected = [c.to_dict() for c in clf.classify_batch(noisy[0], ["S1", "S3"])]
    left = _through_pysam(monkeypatch)

    assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S3"])] == expected
    assert not left


def _first_record(text: str, change) -> str:
    """The text with `change` applied to the fields of every record at the first position."""
    lines = text.split("\n")
    start = next(i for i, line in enumerate(lines) if line and not line.startswith("#"))
    first = lines[start].split("\t")[1]
    for i in range(start, len(lines)):
        fields = lines[i].split("\t")
        if len(fields) > 9 and fields[1] == first:
            lines[i] = "\t".join(change(fields))
    return "\n".join(lines)


def _allele_past_the_alts(fields: list[str]) -> list[str]:
    cells = [":".join(["7/1", *cell.split(":")[1:]]) for cell in fields[9:]]
    return fields[:9] + cells


def _gt_second(fields: list[str]) -> list[str]:
    keys = fields[8].split(":")
    if len(keys) < 2:
        return fields
    swap = lambda text: ":".join((lambda v: [v[1], v[0], *v[2:]])(text.split(":")))  # noqa: E731
    return fields[:8] + [swap(fields[8])] + [swap(c) if c.count(":") else c for c in fields[9:]]


def _empty_alt(fields: list[str]) -> list[str]:
    return fields[:4] + [fields[4] + ","] + fields[5:]


@pytest.mark.parametrize("change", [_allele_past_the_alts, _gt_second, _empty_alt])
@pytest.mark.parametrize("source", range(4))
def test_text_pysam_reads_its_own_way_goes_through_pysam(
    tree, noisy, tmp_path, change, source
) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    vcf = _plain_copy(noisy[source], tmp_path, lambda text: _first_record(text, change))
    samples = list(pysam.VariantFile(str(vcf)).header.samples)

    def new_route() -> dict:
        with VCFReader(vcf) as reader:
            return {s: c.variants() for c, s in clf._read_calls(reader, samples)}

    assert _outcome(new_route) == _outcome(lambda: clf.read_batch(vcf, samples))


def _read(header, name: str, start: int, sequence: str, cigar, flag: int = 0, **fields):
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.query_sequence = sequence
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = fields.get("mapq", 60)
    read.cigar = cigar
    quality = fields.get("quality", "I" * len(sequence))
    read.query_qualities = pysam.qualitystring_to_array(quality)
    read.set_tag("RG", "rg1")
    if flag & 1:
        read.next_reference_id = 0
        read.next_reference_start = fields.get("mate", start)
        read.template_length = fields.get("tlen", 0)
    return read


def _hard_bam(path: Path, alleles: dict, calls: dict, seed: int, deep: int = 0) -> Path:
    """
    A BAM whose reads test every filter of the pileup: indels, clips and skips at and
    beside a site, low base and mapping quality, flagged reads, mates that overlap and
    agree or disagree, mates not properly paired, and one site with `deep` reads.
    """
    rng = random.Random(seed)
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chrY", "LN": 57227415}],
            "RG": [{"ID": "rg1", "SM": "S1"}],
        }
    )
    reads = []
    sites = sorted(p for p, c in calls.items() if c is not None)
    for n, pos in enumerate(sites):
        own, other = alleles[pos][calls[pos]], alleles[pos][1 - calls[pos]]
        for i in range(deep if n == 0 else rng.choice([1, 2, 4, 12])):
            name, base = f"r{pos}_{i}", own if rng.random() < 0.85 else rng.choice([other, "N"])
            kind = rng.choice(["plain"] * 6 + ["del", "ins", "clip", "skip", "lowq", "lowmap"])
            kind = rng.choice([kind, "flag", "pair", "orphan"]) if rng.random() < 0.3 else kind
            if kind == "del":  # the site is deleted
                reads.append(_read(header, name, pos - 3, "AC" + "GT", [(0, 2), (2, 2), (0, 2)]))
            elif kind == "ins":  # an insertion just before the site
                reads.append(
                    _read(header, name, pos - 3, "ACTT" + base + "G", [(0, 2), (1, 2), (0, 2)])
                )
            elif kind == "clip":
                reads.append(
                    _read(header, name, pos - 1, "TT" + base + "GA", [(4, 2), (0, 2), (4, 1)])
                )
            elif kind == "skip":  # the site is inside a skipped region
                reads.append(_read(header, name, pos - 3, "ACGT", [(0, 2), (3, 3), (0, 2)]))
            elif kind == "lowq":
                reads.append(
                    _read(
                        header,
                        name,
                        pos - 2,
                        "A" + base + "C",
                        [(0, 3)],
                        quality="I" + rng.choice("!4") + "I",
                    )
                )
            elif kind == "lowmap":
                reads.append(
                    _read(
                        header,
                        name,
                        pos - 2,
                        "A" + base + "C",
                        [(0, 3)],
                        mapq=rng.choice([0, 19, 20]),
                    )
                )
            elif kind == "flag":
                flag = rng.choice([0x400, 0x100, 0x200, 0x800, 0x10])
                reads.append(_read(header, name, pos - 2, "A" + base + "C", [(0, 3)], flag))
            elif kind == "pair":  # both mates cover the site
                second = base if rng.random() < 0.7 else other
                quality = "I" + rng.choice("I5!") + "I"
                reads.append(
                    _read(
                        header,
                        name,
                        pos - 2,
                        "A" + base + "C",
                        [(0, 3)],
                        0x63,
                        mate=pos - 1,
                        tlen=3,
                    )
                )
                reads.append(
                    _read(
                        header,
                        name,
                        pos - 1,
                        second + "CA",
                        [(0, 3)],
                        0x93,
                        mate=pos - 2,
                        tlen=-3,
                        quality=quality[1:] + "I",
                    )
                )
            elif kind == "orphan":
                reads.append(
                    _read(
                        header, name, pos - 2, "A" + base + "C", [(0, 3)], rng.choice([0x41, 0x49])
                    )
                )
            else:
                reads.append(_read(header, name, pos - 1, base, [(0, 1)]))
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for read in reads:
            bam.write(read)
    pysam.index(str(path))
    return path


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("quality", [(20, 20), (0, 0), (30, 1)])
def test_a_bams_calls_are_the_python_pileups(tree, tmp_path, seed, quality) -> None:
    from yallhap.bam import BAMReader

    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38", min_depth=1)
    alleles = site_alleles(clf)
    calls = true_calls(clf, TARGETS[seed % len(TARGETS)])
    bam = _hard_bam(tmp_path / "s.bam", alleles, calls, seed, deep=9000 if seed == 0 else 0)
    with BAMReader(bam, min_base_quality=quality[0], min_mapping_quality=quality[1]) as reader:
        old = reader.get_variants_at_snp_positions(clf._bam_alleles())

    new, sample = clf._read_bam_calls(bam, *quality)

    assert isinstance(new, SampleCalls) and sample == "S1"
    assert new.variants() == old and old
    assert clf.read_bam_variants(bam, *quality) == (old, "S1")
    assert (
        clf.classify_from_bam(bam, *quality).to_dict()
        == clf.classify_variants(
            {p: v for p, v in old.items() if v.depth >= clf.min_depth}, "S1"
        ).to_dict()
    )


class _NeverWalked(dict):
    """The positions' places, failing a reader that goes through all of them."""

    def items(self):
        raise AssertionError("a read went through every position of the tree")

    __iter__ = keys = values = items


def test_a_read_makes_nothing_the_size_of_the_tree(tree, noisy) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    expected = clf.classify(noisy[0]).to_dict()
    clf._index.__dict__["at"] = _NeverWalked(clf._index.at)

    assert clf.classify(noisy[0]).to_dict() == expected


def _signed_position(fields: list[str]) -> list[str]:
    return [fields[0], "+" + fields[1], *fields[2:]]


def test_a_tree_site_written_with_a_sign_goes_through_pysam(
    tree, noisy, tmp_path, monkeypatch
) -> None:
    clf = HaplogroupClassifier(tree, load_snp_db(), reference="grch38")
    expected = [c.to_dict() for c in clf.classify_batch(noisy[0], ["S1", "S3"])]
    vcf = _plain_copy(noisy[0], tmp_path, lambda text: _first_record(text, _signed_position))
    left = _through_pysam(monkeypatch)

    assert [c.to_dict() for c in clf.classify_batch(vcf, ["S1", "S3"])] == expected
    assert left
