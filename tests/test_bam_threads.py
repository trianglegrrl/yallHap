"""Threads past a BAM's first decompress it: the options, the plan, the hint and the calls."""

from __future__ import annotations

import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_bam

from yallhap import cli, cli_common, fast_bam
from yallhap.batch_jobs import plan
from yallhap.classifier import HaplogroupClassifier

TREE, DB38 = str(MINITREE_DIR / "tree.json"), str(MINITREE_DIR / "snps_grch38.csv")
HINT = "--threads"


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")


@pytest.fixture(scope="module")
def bam(clf: HaplogroupClassifier, tmp_path_factory: pytest.TempPathFactory) -> Path:
    out = tmp_path_factory.mktemp("bam") / "s.bam"
    return write_bam(out, site_alleles(clf), true_calls(clf, "R-L21"))


@pytest.fixture
def options(monkeypatch: pytest.MonkeyPatch) -> list[tuple[str, ...]]:
    """The options of each mpileup run, which still runs."""
    seen: list[tuple[str, ...]] = []
    real = pysam.samtools.mpileup

    def recorded(*args: str, **kwargs: object) -> object:
        seen.append(args)
        return real(*args, **kwargs)

    monkeypatch.setattr(pysam.samtools, "mpileup", recorded)
    return seen


def _threads_given(args: tuple[str, ...]) -> str | None:
    return args[args.index("--input-fmt-option") + 1] if "--input-fmt-option" in args else None


class TestPileupOptions:
    def test_one_thread_asks_for_no_decompression_threads(self, clf, bam, options) -> None:
        clf.classify_from_bam(bam)

        assert _threads_given(options[0]) is None

    def test_threads_past_the_first_decompress(self, clf, bam, options) -> None:
        clf.classify_from_bam(bam, threads=3)

        assert _threads_given(options[0]) == "nthreads=2"

    def test_no_more_decompress_than_the_most_that_was_measured(self, clf, bam, options) -> None:
        clf.classify_from_bam(bam, threads=64)

        assert _threads_given(options[0]) == f"nthreads={fast_bam.MAX_DECOMPRESSION_THREADS}"

    @pytest.mark.parametrize("threads", [2, 5])
    def test_the_call_is_the_one_thread_call(self, clf, bam, threads) -> None:
        one = clf.classify_from_bam(bam).to_dict()

        assert clf.classify_from_bam(bam, threads=threads).to_dict() == one
        assert clf.read_bam_variants(bam, threads=threads) == clf.read_bam_variants(bam)


class TestPlan:
    def test_bams_share_the_threads_no_job_needs_as_a_worker(self) -> None:
        paths = [Path("a.bam"), Path("b.bam"), Path("c.vcf.gz")]

        jobs = plan(paths, [None, None, ["x"]], False, 10, 20, 20)

        assert [j.threads for j in jobs] == [3, 3, 3]

    def test_with_no_thread_to_spare_each_job_has_one(self) -> None:
        paths = [Path("a.bam"), Path("b.bam")]

        assert [j.threads for j in plan(paths, [None, None], False, 2, 20, 20)] == [1, 1]
        assert [j.threads for j in plan(paths, [None, None], False, 1, 20, 20)] == [1, 1]


def _run(command: str, bam: Path, tmp_path: Path, *args: object) -> tuple[int, str, str]:
    out = tmp_path / "out"
    argv = [command, str(bam), "-t", TREE, "-s", DB38, "-o", str(out), *map(str, args)]
    result = CliRunner().invoke(cli.main, argv)
    return result.exit_code, result.stderr, out.read_text() if out.exists() else ""


class TestCommands:
    def test_classify_takes_threads_and_gives_the_same_result(self, bam, tmp_path, options) -> None:
        _, _, one = _run("classify", bam, tmp_path)

        code, _, four = _run("classify", bam, tmp_path, "--threads", 4)

        assert code == 0 and json.loads(four) == json.loads(one)
        assert [_threads_given(o) for o in options] == [None, "nthreads=3"]

    def test_batch_gives_a_bam_the_spare_threads(self, bam, tmp_path, options) -> None:
        code, _, _ = _run("batch", bam, tmp_path, "--threads", 3)

        assert code == 0
        assert _threads_given(options[0]) == "nthreads=2"

    @pytest.mark.parametrize("command", ["classify", "batch"])
    def test_a_large_bam_on_one_thread_gets_the_hint_once(
        self, command, bam, tmp_path, monkeypatch
    ) -> None:
        monkeypatch.setattr(cli_common, "LARGE_BAM_BYTES", 1)
        inputs = [bam] if command == "classify" else [bam, bam]

        code, printed, _ = _run(command, inputs[0], tmp_path, *inputs[1:])

        assert code == 0
        assert printed.count("Tip:") == 1 and HINT in printed

    @pytest.mark.parametrize("command", ["classify", "batch"])
    def test_a_small_bam_gets_no_hint(self, command, bam, tmp_path) -> None:
        code, printed, _ = _run(command, bam, tmp_path)

        assert code == 0 and "Tip:" not in printed

    @pytest.mark.parametrize("command", ["classify", "batch"])
    def test_a_bam_with_threads_to_spare_gets_no_hint(
        self, command, bam, tmp_path, monkeypatch
    ) -> None:
        monkeypatch.setattr(cli_common, "LARGE_BAM_BYTES", 1)

        code, printed, _ = _run(command, bam, tmp_path, "--threads", 2)

        assert code == 0 and "Tip:" not in printed

    def test_threads_on_a_vcf_are_noted_as_unused(self, clf, tmp_path) -> None:
        from minitree import write_vcf

        vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S": true_calls(clf, "E-M2")})

        code, printed, _ = _run("classify", vcf, tmp_path, "--threads", 4)

        assert code == 0
        assert "--threads is ignored for VCF input" in printed
