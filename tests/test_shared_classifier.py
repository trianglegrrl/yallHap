"""One classifier used from several threads, or sent to another process, calls as a fresh one does."""

from __future__ import annotations

import pickle
import random
import sys
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import minitree
import pysam
import pytest

from yallhap.classifier import HaplogroupClassifier

TARGETS = ("R-L21", "E-M2", "I-FTB22815", "J-Y8975")
FILES = 16
ROUNDS = 6
THREADS = 8
HEADER = (
    "##fileformat=VCFv4.2",
    "##contig=<ID=chrY,length=57227415>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">',
)


def _classifier(bayesian: bool) -> HaplogroupClassifier:
    return HaplogroupClassifier(
        minitree.load_tree(), minitree.load_snp_db("grch38"), "grch38", bayesian=bayesian
    )


def _write(path: Path, alleles: dict, calls: dict, rng: random.Random) -> Path:
    """A VCF whose depths, qualities and read counts vary, so most calls are new to a table."""
    lines = [*HEADER, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + path.stem]
    for pos in sorted(calls):
        call, depth, other = calls[pos], rng.randint(5, 60), rng.randint(0, 2)
        reads = (other, depth - other) if call else (depth - other, other)
        anc, der = alleles[pos]
        field = f"{call}:{depth}:{rng.randint(10, 99)}:{reads[0]},{reads[1]}"
        lines.append(f"chrY\t{pos}\t.\t{anc}\t{der}\t50\tPASS\t.\tGT:DP:GQ:AD\t{field}")
    path.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(path), preset="vcf", force=True))


@pytest.fixture(scope="module")
def files(tmp_path_factory: pytest.TempPathFactory) -> list[Path]:
    clf = _classifier(False)
    alleles = minitree.site_alleles(clf)
    tmp = tmp_path_factory.mktemp("shared")
    return [
        _write(
            tmp / f"s{i}.vcf",
            alleles,
            minitree.true_calls(clf, TARGETS[i % len(TARGETS)]),
            random.Random(i),
        )
        for i in range(FILES)
    ]


@pytest.fixture
def quick_switches() -> Iterator[None]:
    """Threads change over far more often, so a race shows in a few rounds."""
    before = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    yield
    sys.setswitchinterval(before)


def _in_threads(shared: HaplogroupClassifier, files: list[Path]) -> list[dict]:
    with ThreadPoolExecutor(THREADS) as pool:
        return list(pool.map(lambda f: shared.classify(f).to_dict(), files))


@pytest.mark.usefixtures("quick_switches")
@pytest.mark.parametrize("bayesian", [False, True])
def test_threads_sharing_a_classifier_get_a_fresh_classifiers_results(
    files: list[Path], bayesian: bool
) -> None:
    expected = [_classifier(bayesian).classify(f).to_dict() for f in files]
    for _ in range(ROUNDS):
        assert _in_threads(_classifier(bayesian), files) == expected


@pytest.mark.parametrize("bayesian", [False, True])
def test_a_pickled_classifier_classifies_as_before(files: list[Path], bayesian: bool) -> None:
    clf = _classifier(bayesian)
    expected = clf.classify(files[0]).to_dict()
    assert pickle.loads(pickle.dumps(clf)).classify(files[0]).to_dict() == expected
