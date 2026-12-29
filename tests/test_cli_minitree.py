"""
CLI tests on the real-format fixture, with no mocked classifier.
"""

from __future__ import annotations

import csv
import json
import multiprocessing as mp
import os
import signal
import subprocess
import sys
import weakref
from pathlib import Path

import pytest
from click.testing import CliRunner
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap import cli, cli_batch
from yallhap.classifier import HaplogroupClassifier
from yallhap.download import FetchResult
from yallhap.liftover import CHAIN_SHA256

TREE = str(MINITREE_DIR / "tree.json")
DB38 = str(MINITREE_DIR / "snps_grch38.csv")


@pytest.fixture(scope="module")
def l21_vcf(tmp_path_factory: pytest.TempPathFactory) -> Path:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    out = tmp_path_factory.mktemp("vcf") / "l21.vcf.gz"
    return write_vcf(out, site_alleles(clf), {"S1": true_calls(clf, "R-L21")})


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestBatchLoadsYBrowseDatabase:
    """Task A5: batch at the default --threads 1 must read the YBrowse CSV."""

    @pytest.mark.parametrize("threads", ["1", "2"])
    def test_batch_calls_are_not_na(self, l21_vcf: Path, tmp_path: Path, threads: str) -> None:
        out = tmp_path / f"b{threads}.tsv"
        res = CliRunner().invoke(
            cli.main,
            ["batch", str(l21_vcf), "-t", TREE, "-s", DB38, "-o", str(out), "--threads", threads],
        )

        assert res.exit_code == 0, res.output
        (row,) = _rows(out)
        assert row["haplogroup"].startswith("R-")

    def test_empty_database_is_an_error(self, l21_vcf: Path, tmp_path: Path) -> None:
        bad = tmp_path / "bad.csv"
        bad.write_text("not,a,db\n")

        res = CliRunner().invoke(
            cli.main, ["classify", str(l21_vcf), "-t", TREE, "-s", str(bad), "-r", "grch38"]
        )

        assert res.exit_code != 0
        assert "No SNPs" in res.output


class TestDamageRateRange:
    """Review of M4: --damage-rate must be at least 0 and below 0.5."""

    @pytest.mark.parametrize("command", ["classify", "batch"])
    @pytest.mark.parametrize("damage", ["-0.1", "0.5", "0.65"])
    def test_out_of_range_is_a_usage_error(
        self, l21_vcf: Path, tmp_path: Path, command: str, damage: str
    ) -> None:
        extra = ["-o", str(tmp_path / "out.tsv")] if command == "batch" else ["-r", "grch38"]
        res = CliRunner().invoke(
            cli.main,
            [command, str(l21_vcf), "-t", TREE, "-s", DB38, "--damage-rate", damage, *extra],
        )

        assert res.exit_code == 2
        assert "--damage-rate" in res.output


class TestWorkerPreparesT2T:
    """Task A6: worker processes must lift the database to T2T."""

    def test_init_worker_lifts_for_t2t(self, monkeypatch: pytest.MonkeyPatch) -> None:
        lifted = []

        def fake_lift(db, _data_dir):
            # Stand-in liftover: reuse GRCh38 coordinates as T2T ones
            lifted.append(db)
            for snp in db:
                snp.position_t2t = snp.position_grch38
            db._rebuild_t2t_index()
            return db

        monkeypatch.setattr(cli_batch, "_prepare_t2t_database", fake_lift)
        # _init_worker sets a module global; restored, so no later test (or mutmut's
        # forks, which inherit it) sees this classifier
        monkeypatch.setattr(cli_batch, "_worker_classifier", None)

        cli._init_worker(Path(TREE), Path(DB38), {"reference": "t2t"}, Path("data"))

        assert len(lifted) == 1


class TestContaminationFlag:
    """Task B1: --estimate-contamination must not crash."""

    def test_estimate_contamination_runs(self, l21_vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "c.json"
        res = CliRunner().invoke(
            cli.main,
            [
                "classify",
                str(l21_vcf),
                "-t",
                TREE,
                "-s",
                DB38,
                "-r",
                "grch38",
                "--min-depth",
                "1",
                "--estimate-contamination",
                "-o",
                str(out),
            ],
        )

        assert res.exit_code == 0, res.output
        assert "contamination_rate" in json.loads(out.read_text())


@pytest.fixture(scope="module")
def lowdp_vcf(tmp_path_factory: pytest.TempPathFactory) -> Path:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    out = tmp_path_factory.mktemp("vcf") / "lowdp.vcf.gz"
    return write_vcf(out, site_alleles(clf), {"S1": true_calls(clf, "R-L21")}, depth=3)


def _classify_tsv(*args: str) -> dict[str, str]:
    res = CliRunner().invoke(
        cli.main, ["classify", *args, "-t", TREE, "-s", DB38, "-r", "grch38", "--format", "tsv"]
    )
    lines = [line for line in res.output.splitlines() if "\t" in line]
    return dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))


class TestAncientFilterDefaults:
    """Task A15: --ancient alone relaxes the depth/quality defaults; explicit values win."""

    def test_ancient_alone_uses_low_coverage_sites(self, lowdp_vcf: Path) -> None:
        assert _classify_tsv(str(lowdp_vcf), "--ancient")["haplogroup"].startswith("R-")

    def test_explicit_min_depth_is_kept(self, lowdp_vcf: Path) -> None:
        row = _classify_tsv(str(lowdp_vcf), "--ancient", "--min-depth", "10")
        assert row["haplogroup"] == "NA"


class TestBatchSharesClassifyFilters:
    """Task A17: batch and classify apply the same default filters."""

    def test_batch_matches_classify_on_low_depth(self, lowdp_vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "b.tsv"
        CliRunner().invoke(
            cli.main, ["batch", str(lowdp_vcf), "-t", TREE, "-s", DB38, "-o", str(out)]
        )

        (row,) = _rows(out)
        assert row["haplogroup"] == _classify_tsv(str(lowdp_vcf))["haplogroup"]


class TestBranchPValueOption:
    """B6c: --branch-p-value reaches the classifier from both classify and batch."""

    @pytest.fixture
    def flipped_vcf(self, tmp_path: Path) -> Path:
        clf = HaplogroupClassifier(
            load_tree(), load_snp_db("grch38"), reference="grch38", min_depth=1
        )
        calls = true_calls(clf, "R-L21")
        for pos, _ in clf._node_to_snp_info["R-M269"][:2]:  # two true-path sites read ancestral
            calls[pos] = 0
        return write_vcf(tmp_path / "flip.vcf.gz", site_alleles(clf), {"S1": calls})

    @pytest.mark.parametrize(("p_value", "expected"), [("0.001", "R-L21"), ("1", "R-P297")])
    def test_classify_and_batch_apply_it(
        self, flipped_vcf: Path, tmp_path: Path, p_value: str, expected: str
    ) -> None:
        options = ("--ancient", "--branch-p-value", p_value)
        assert _classify_tsv(str(flipped_vcf), *options)["haplogroup"] == expected

        code, rows = _batch(str(flipped_vcf), *options, output=tmp_path / "o.tsv")
        assert code == 0
        assert [r["haplogroup"] for r in rows] == [expected]

    @pytest.mark.parametrize("command", ["classify", "batch"])
    def test_the_removed_max_tolerance_is_refused_with_its_replacement(
        self, flipped_vcf: Path, tmp_path: Path, command: str
    ) -> None:
        extra = ["-o", str(tmp_path / "o.tsv")] if command == "batch" else []
        res = CliRunner().invoke(
            cli.main,
            [command, str(flipped_vcf), "-t", TREE, "-s", DB38, "--max-tolerance", "3", *extra],
        )

        assert res.exit_code == 2
        assert "--branch-p-value" in res.output
        assert not (tmp_path / "o.tsv").exists()


class TestPriorOption:
    """Task A10: --prior edge-length reaches the Bayesian engine from the CLI."""

    def test_edge_length_prior_changes_posterior(self, l21_vcf: Path) -> None:
        # The call's clade posterior rounds to 1 under both priors here, so compare the
        # posteriors of the other regions
        def alternatives(prior: str) -> list[dict]:
            res = CliRunner().invoke(
                cli.main,
                ["classify", str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38"]
                + ["--min-depth", "1", "--bayesian", "--prior", prior],
            )
            return json.loads(res.stdout)["alternative_calls"]

        assert alternatives("edge-length") != alternatives("uniform")


@pytest.fixture(scope="module")
def three_vcfs(tmp_path_factory: pytest.TempPathFactory) -> list[Path]:
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    out = tmp_path_factory.mktemp("many")
    alleles = site_alleles(clf)
    return [
        write_vcf(out / f"{name}.vcf.gz", alleles, {name: true_calls(clf, hg)})
        for name, hg in (("a", "R-L21"), ("b", "E-M2"), ("c", "R-P312"))
    ]


def _batch(*args: str, output: Path) -> tuple[int, list[dict[str, str]]]:
    res = CliRunner().invoke(
        cli.main, ["batch", *args, "-t", TREE, "-s", DB38, "-o", str(output), "--min-depth", "1"]
    )
    rows = _rows(output) if output.exists() else []
    return res.exit_code, rows


SUBPROCESS_TIMEOUT_S = 120
# Runs `batch --threads 2` with forked workers, logging the pid of each classifier load
FORKED_BATCH = """
import json, multiprocessing as mp, os
from click.testing import CliRunner
from yallhap import cli, cli_batch

real = cli_batch._build_classifier

def logged(*args, **kwargs):
    with open({log!r}, "a") as f:
        f.write(f"{{os.getpid()}}\\n")
    return real(*args, **kwargs)

cli_batch._build_classifier = logged
cli_batch._pool_context = lambda: mp.get_context("fork")
res = CliRunner().invoke(cli.main, {argv!r} + ["--threads", "2"])
print(json.dumps({{
    "exit_code": res.exit_code,
    "output": res.output,
    "pid": os.getpid(),
    "forks": cli_batch._forks(),
}}))
"""


def _run_in_its_own_session(argv: list[str], env: dict[str, str]) -> tuple[int, str, str]:
    """Runs `argv`, and on a timeout kills its whole process group, pool workers and all."""
    proc = subprocess.Popen(
        argv,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        start_new_session=True,
    )
    try:
        out, err = proc.communicate(timeout=SUBPROCESS_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        out, err = proc.communicate()
        pytest.fail(f"{argv[:3]} timed out after {SUBPROCESS_TIMEOUT_S} s:\n{err}")
    return proc.returncode, out, err


class TestBatchWorkersShareTheParentsReference:
    """F3: with fork, workers use the classifier the parent built; with spawn they load their own."""

    @pytest.mark.skipif("fork" not in mp.get_all_start_methods(), reason="no fork here")
    def test_forked_workers_do_not_load_the_reference_again(
        self, three_vcfs: list[Path], tmp_path: Path
    ) -> None:
        # Forked in a fresh interpreter: this one is multi-threaded under xdist, and a fork
        # here warns (an error under -W error) after the child exists, which leaves the child
        # waiting on its queue forever and the run's stdout open
        log, out = tmp_path / "loads.txt", tmp_path / "o.tsv"
        argv = ["batch", *map(str, three_vcfs), "-t", TREE, "-s", DB38, "-o", str(out)]
        script = FORKED_BATCH.format(log=str(log), argv=argv + ["--min-depth", "1"])
        env = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}

        code, out_text, err = _run_in_its_own_session(
            [sys.executable, "-W", "error", "-c", script], env
        )

        assert code == 0, err
        parent = json.loads(out_text.splitlines()[-1])
        assert parent["forks"] is True
        assert parent["exit_code"] == 0, parent["output"]
        assert log.read_text().split() == [str(parent["pid"])]
        paths = [str(p) for p in three_vcfs]
        assert _rows(out) == _batch(*paths, "--threads", "1", output=tmp_path / "o1.tsv")[1]

    def test_spawned_workers_load_their_own_and_agree(
        self, three_vcfs: list[Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(cli_batch, "_pool_context", lambda: mp.get_context("spawn"))
        paths = [str(p) for p in three_vcfs]

        code, rows = _batch(*paths, "--threads", "2", output=tmp_path / "o.tsv")

        assert code == 0
        assert rows == _batch(*paths, "--threads", "1", output=tmp_path / "o1.tsv")[1]

    def test_without_fork_the_parent_frees_its_classifier_first(
        self, three_vcfs: list[Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # The Bayesian classifier is in a reference cycle (its site_filter is a bound
        # method of the classifier that owns it), so only a collection frees it
        built: list[weakref.ref] = []
        real_build = cli_batch._build_classifier

        def recorded(*args, **kwargs):
            classifier = real_build(*args, **kwargs)
            built.append(weakref.ref(classifier))
            return classifier

        alive_in_pool: list[bool] = []

        def pool(vcf_files, _threads, shared, _initargs):
            assert shared is None
            alive_in_pool.append(built[0]() is not None)
            return [RuntimeError("not run")] * len(vcf_files)

        monkeypatch.setattr(cli_batch, "_build_classifier", recorded)
        monkeypatch.setattr(cli_batch, "_forks", lambda: False)
        monkeypatch.setattr(cli_batch, "_classify_in_pool", pool)
        paths = [str(p) for p in three_vcfs]

        _batch(*paths, "--bayesian", "--threads", "2", output=tmp_path / "o.tsv")

        assert alive_in_pool == [False]

    @pytest.mark.parametrize(
        "platform, available, method",
        [
            ("linux", ["fork", "spawn", "forkserver"], "fork"),
            # macOS can fork, but its system libraries may start threads a fork breaks
            ("darwin", ["spawn", "fork", "forkserver"], None),
            ("win32", ["spawn"], None),
        ],
    )
    def test_fork_is_used_where_it_is_safe(
        self,
        monkeypatch: pytest.MonkeyPatch,
        platform: str,
        available: list[str],
        method: str | None,
    ) -> None:
        monkeypatch.setattr(cli_batch.sys, "platform", platform)
        monkeypatch.setattr(cli_batch.mp, "get_all_start_methods", lambda: available)

        context = cli_batch._pool_context()

        assert (context and context.get_start_method()) == method


class TestBatchOutputIsJoinable:
    """Task B4: rows are in input order with input/status columns, and one bad file is survivable."""

    @pytest.mark.parametrize("threads", ["1", "3"])
    def test_rows_follow_input_order(
        self, three_vcfs: list[Path], tmp_path: Path, threads: str
    ) -> None:
        paths = [str(p) for p in three_vcfs]
        code, rows = _batch(*paths, "--threads", threads, output=tmp_path / f"o{threads}.tsv")

        assert code == 0
        assert [r["input"] for r in rows] == paths
        assert [r["sample"] for r in rows] == ["a", "b", "c"]
        assert {r["status"] for r in rows} == {"ok"}

    def test_one_bad_file_keeps_the_others(self, three_vcfs: list[Path], tmp_path: Path) -> None:
        bad = tmp_path / "bad.vcf.gz"
        bad.write_bytes(b"not a vcf")
        code, rows = _batch(str(three_vcfs[0]), str(bad), output=tmp_path / "o.tsv")

        assert code != 0
        assert [r["status"] for r in rows] == ["ok", "error"]
        assert rows[1]["error"]
        assert rows[0]["haplogroup"].startswith("R-")

    def test_no_input_files_is_an_error(self, tmp_path: Path) -> None:
        code, _ = _batch("--threads", "3", output=tmp_path / "o.tsv")

        assert code != 0

    def test_no_call_has_its_own_status(self, three_vcfs: list[Path], tmp_path: Path) -> None:
        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        empty = write_vcf(tmp_path / "empty.vcf.gz", site_alleles(clf), {"e": {}})
        code, rows = _batch(str(three_vcfs[0]), str(empty), output=tmp_path / "o.tsv")

        assert code == 0
        assert [r["status"] for r in rows] == ["ok", "no_call"]


def _classify(*args: str, debug: bool = False):
    return CliRunner().invoke(cli.main, [*(["--debug"] if debug else []), "classify", *args])


class TestExitCodesAndMessages:
    """Task B5: each failure has its own exit code and a message that says what to do."""

    def test_html_snp_database_is_invalid_input(self, l21_vcf: Path, tmp_path: Path) -> None:
        html = tmp_path / "db.csv"
        html.write_text("<!DOCTYPE html><html><body>Not found</body></html>\n")
        res = _classify(str(l21_vcf), "-t", TREE, "-s", str(html), "-r", "grch38")

        assert res.exit_code == 11
        assert "No SNPs" in res.output

    def test_unindexed_vcf_says_how_to_index(self, l21_vcf: Path, tmp_path: Path) -> None:
        bare = tmp_path / "bare.vcf.gz"
        bare.write_bytes(l21_vcf.read_bytes())
        res = _classify(str(bare), "-t", TREE, "-s", DB38, "-r", "grch38")

        assert res.exit_code == 11
        assert "tabix" in res.output

    def test_unwritable_output_fails_before_the_run(self, l21_vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "missing-dir" / "r.json"
        res = _classify(str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38", "-o", str(out))

        assert res.exit_code == 2
        assert "Loading tree" not in res.output

    def test_ctrl_c_exits_130(self, l21_vcf: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        def interrupt(*_a, **_k):
            raise KeyboardInterrupt

        monkeypatch.setattr(cli.Tree, "from_json", interrupt)
        res = _classify(str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38")

        assert res.exit_code == 130

    def test_debug_shows_traceback_for_internal_errors(
        self, l21_vcf: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def boom(*_a, **_k):
            raise RuntimeError("boom")

        monkeypatch.setattr(cli.Tree, "from_json", boom)
        quiet = _classify(str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38")
        loud = _classify(str(l21_vcf), "-t", TREE, "-s", DB38, "-r", "grch38", debug=True)

        assert quiet.exit_code == loud.exit_code == 99
        assert "Traceback" not in quiet.output
        assert "Traceback" in loud.output

    @pytest.mark.parametrize("command", ["classify", "batch"])
    def test_help_lists_exit_codes(self, command: str) -> None:
        res = CliRunner().invoke(cli.main, [command, "--help"])

        assert "Exit codes" in res.output
        assert "130" in res.output


FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def data_dir(tmp_path: Path) -> Path:
    """A downloaded-data directory holding the ISOGG list and a chrY liftover chain."""
    import shutil

    d = tmp_path / "yallhap-data"
    (d / "liftover").mkdir(parents=True)
    shutil.copy(MINITREE_DIR / "isogg_grch38.txt", d / "isogg_snps_grch38.txt")
    shutil.copy(
        FIXTURES / "liftover" / "grch38-chm13v2.chrY.chain", d / "liftover" / "grch38-chm13v2.chain"
    )
    return d


def _isogg_label(res) -> str | None:
    payload = res.output[res.output.index("{") :]
    return json.loads(payload).get("isogg_haplogroup")


class TestDataDirectory:
    """Task B7: data files are found through --data-dir / YALLHAP_DATA, not the working directory."""

    ARGS = ("-t", TREE, "-s", DB38, "-r", "grch38", "--min-depth", "1")

    def test_isogg_found_through_data_dir(
        self, l21_vcf: Path, data_dir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.chdir(tmp_path)
        res = _classify(str(l21_vcf), *self.ARGS, "--isogg", "--data-dir", str(data_dir))

        assert res.exit_code == 0, res.output
        assert _isogg_label(res) == "R1b1a1b1a1a2c1"
        payload = json.loads(res.output[res.output.index("{") :])
        assert payload["isogg_status"] == "mapped"

    def test_isogg_found_through_environment(
        self, l21_vcf: Path, data_dir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.chdir(tmp_path)
        monkeypatch.setenv("YALLHAP_DATA", str(data_dir))
        res = _classify(str(l21_vcf), *self.ARGS, "--isogg")

        assert _isogg_label(res) == "R1b1a1b1a1a2c1"

    def test_isogg_db_alone_turns_isogg_on(self, l21_vcf: Path, data_dir: Path) -> None:
        res = _classify(
            str(l21_vcf), *self.ARGS, "--isogg-db", str(data_dir / "isogg_snps_grch38.txt")
        )

        assert _isogg_label(res) == "R1b1a1b1a1a2c1"

    def test_t2t_chains_found_in_data_dir(self, data_dir: Path) -> None:
        db = cli._prepare_t2t_database(load_snp_db("grch38"), data_dir)

        assert any(snp.position_t2t for snp in db)

    def test_missing_chains_say_how_to_download(self, tmp_path: Path) -> None:
        with pytest.raises(FileNotFoundError, match="yallhap download --t2t"):
            cli._prepare_t2t_database(load_snp_db("grch38"), tmp_path)

    def test_download_t2t_fetches_chains(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        fetched: list[tuple[str, Path]] = []

        def fake_fetch(url: str, path: Path, _label: str, **_k) -> FetchResult:
            fetched.append((url, path))
            path.write_text("x")
            # a chain is fetched as the published file, so it passes the pin
            return FetchResult(url, path, 1, CHAIN_SHA256.get(path.name, "0" * 64))

        monkeypatch.setattr(cli, "fetch", fake_fetch)
        monkeypatch.setattr(
            cli, "fetch_yfull_tree", lambda release, path: fake_fetch(release, path, "")
        )
        monkeypatch.setattr(cli, "latest_yfull_release", lambda: "14.06.0")
        monkeypatch.setattr(
            cli, "_build_lifted", lambda d, target: fake_fetch("lift", d / f"{target}.csv", "")
        )
        res = CliRunner().invoke(cli.main, ["download", "--data-dir", str(tmp_path), "--t2t"])

        assert res.exit_code == 0, res.output
        names = {path.relative_to(tmp_path).as_posix() for _, path in fetched}
        assert {"liftover/grch38-chm13v2.chain", "liftover/hg19-chm13v2.chain"} <= names


class TestContaminationFromCli:
    """Task B2: the CLI reports a lineage-based estimate with an interval, for VCF and BAM."""

    ARGS = ("-t", TREE, "-s", DB38, "-r", "grch38", "--min-depth", "1", "--estimate-contamination")

    @pytest.mark.parametrize("fmt", ["vcf", "bam"])
    def test_estimate_with_interval(self, tmp_path: Path, fmt: str) -> None:
        from minitree import write_bam

        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
        if fmt == "vcf":
            path = write_vcf(tmp_path / "s.vcf.gz", alleles, {"S1": calls}, contamination=0.2)
        else:
            path = write_bam(tmp_path / "s.bam", alleles, calls, contamination=0.2)
        out = tmp_path / "r.json"

        res = _classify(str(path), *self.ARGS, "-o", str(out))

        assert res.exit_code == 0, res.output
        got = json.loads(out.read_text())
        assert got["contamination_rate"] == pytest.approx(0.2, abs=0.01)
        assert (
            got["contamination_ci_low"] < got["contamination_rate"] < got["contamination_ci_high"]
        )
        assert got["contamination_sites"] > 20

    def _l21_vcf(self, tmp_path: Path) -> Path:
        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
        return write_vcf(tmp_path / "s.vcf.gz", alleles, {"S1": calls}, contamination=0.2)

    def test_also_reports_the_deepest_branches_alone(self, tmp_path: Path) -> None:
        out = tmp_path / "r.json"

        res = _classify(str(self._l21_vcf(tmp_path)), *self.ARGS, "-o", str(out))

        assert res.exit_code == 0, res.output
        got = json.loads(out.read_text())
        assert got["contamination_deep_rate"] == pytest.approx(0.2, abs=0.02)
        assert 0 < got["contamination_deep_sites"] < got["contamination_sites"]
        assert got["contamination_deep_ci_low"] < got["contamination_deep_rate"]

    def test_ancient_uses_transversions_only_by_default(self, tmp_path: Path) -> None:
        vcf = str(self._l21_vcf(tmp_path))
        modern, ancient = tmp_path / "m.json", tmp_path / "a.json"

        assert _classify(vcf, *self.ARGS, "-o", str(modern)).exit_code == 0
        assert _classify(vcf, *self.ARGS, "--ancient", "-o", str(ancient)).exit_code == 0

        assert (
            json.loads(ancient.read_text())["contamination_sites"]
            < json.loads(modern.read_text())["contamination_sites"]
        )

    def test_no_call_reports_no_estimate(self, tmp_path: Path) -> None:
        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        empty = write_vcf(tmp_path / "e.vcf.gz", site_alleles(clf), {"S1": {}})
        out = tmp_path / "r.json"

        _classify(str(empty), *self.ARGS, "-o", str(out))

        got = json.loads(out.read_text())
        assert "contamination_rate" in got and got["contamination_rate"] is None


class TestBatchSetupErrors:
    """B5b: a setup error exits 11 with its cause at any --threads, not 'pool terminated'."""

    @pytest.mark.parametrize("threads", ["1", "2"])
    def test_unusable_snp_database(self, three_vcfs: list[Path], tmp_path: Path, threads) -> None:
        html = tmp_path / "snps.csv"
        html.write_text("<!DOCTYPE html><html><body>Not found</body></html>\n")
        out = tmp_path / "o.tsv"
        res = CliRunner().invoke(
            cli.main,
            ["batch", *map(str, three_vcfs[:2]), "-t", TREE, "-s", str(html), "-o", str(out)]
            + ["--threads", threads],
        )

        assert res.exit_code == 11, res.output
        assert "terminated abruptly" not in res.output
        assert not out.exists()

    @pytest.mark.parametrize("threads", ["1", "2"])
    def test_t2t_without_chains(self, three_vcfs: list[Path], tmp_path: Path, threads) -> None:
        out = tmp_path / "o.tsv"
        res = CliRunner().invoke(
            cli.main,
            ["batch", *map(str, three_vcfs[:2]), "-t", TREE, "-s", DB38, "-o", str(out)]
            + ["-r", "t2t", "--data-dir", str(tmp_path), "--threads", threads],
        )

        assert res.exit_code in (10, 11), res.output
        assert "terminated abruptly" not in res.output


class TestOutputGuards:
    """B8: an output path never overwrites an input, and outputs are written whole."""

    @pytest.mark.parametrize("which", ["input", "index", "tree", "db"])
    def test_classify_refuses_to_overwrite_what_it_reads(
        self, l21_vcf: Path, tmp_path: Path, which: str
    ) -> None:
        import shutil

        vcf = tmp_path / "s.vcf.gz"
        shutil.copy(l21_vcf, vcf)
        shutil.copy(str(l21_vcf) + ".tbi", str(vcf) + ".tbi")
        tree = tmp_path / "tree.json"
        db = tmp_path / "snps.csv"
        shutil.copy(TREE, tree)
        shutil.copy(DB38, db)
        target = {"input": vcf, "index": Path(str(vcf) + ".tbi"), "tree": tree, "db": db}[which]
        before = target.read_bytes()

        res = CliRunner().invoke(
            cli.main,
            ["classify", str(vcf), "-t", str(tree), "-s", str(db), "-o", str(target)],
        )

        assert res.exit_code == 2, res.output
        assert "reads" in res.output
        assert target.read_bytes() == before

    def test_tsv_out_is_guarded_too(self, l21_vcf: Path, tmp_path: Path) -> None:
        import shutil

        vcf = tmp_path / "s.vcf.gz"
        shutil.copy(l21_vcf, vcf)
        shutil.copy(str(l21_vcf) + ".tbi", str(vcf) + ".tbi")
        before = vcf.read_bytes()
        res = CliRunner().invoke(
            cli.main,
            ["classify", str(vcf), "-t", TREE, "-s", DB38, "--tsv-out", str(vcf)],
        )

        assert res.exit_code == 2
        assert vcf.read_bytes() == before

    def test_batch_refuses_to_overwrite_an_input(
        self, three_vcfs: list[Path], tmp_path: Path
    ) -> None:
        import shutil

        vcf = tmp_path / "b.vcf.gz"
        shutil.copy(three_vcfs[1], vcf)
        before = vcf.read_bytes()
        res = CliRunner().invoke(
            cli.main,
            ["batch", str(three_vcfs[0]), str(vcf), "-t", TREE, "-s", DB38, "-o", str(vcf)],
        )

        assert res.exit_code == 2
        assert vcf.read_bytes() == before

    def test_a_failed_write_keeps_the_old_output(
        self, l21_vcf: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        out = tmp_path / "r.json"
        out.write_text("old\n")

        def boom(*_args, **_kwargs):
            raise OSError("disk full")

        monkeypatch.setattr("yallhap.report.json.dump", boom)
        CliRunner().invoke(
            cli.main, ["classify", str(l21_vcf), "-t", TREE, "-s", DB38, "-o", str(out)]
        )

        assert out.read_text() == "old\n"
        assert not list(tmp_path.glob("*.part"))


def test_a_worker_setup_error_is_raised_for_each_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # B5b review: an error only a worker meets stays with that worker's rows
    monkeypatch.setattr(cli_batch, "_worker_classifier", None)
    monkeypatch.setattr(cli_batch, "_worker_error", None)
    missing = tmp_path / "gone.csv"

    cli._init_worker(Path(TREE), missing, {"reference": "grch38"}, tmp_path)

    with pytest.raises(FileNotFoundError):
        cli._classify_file(tmp_path / "s.vcf.gz")


class TestLowEvidenceThroughTheCli:
    """G2 review: low_evidence reaches the JSON, TSV, batch status, stderr and exit code."""

    @pytest.fixture(scope="class")
    @classmethod
    def sparse_vcf(cls, tmp_path_factory: pytest.TempPathFactory) -> Path:
        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        positions = [pos for pos, _ in clf._node_to_snp_info["R-L21"]][:2]
        out = tmp_path_factory.mktemp("sparse") / "two.vcf.gz"
        return write_vcf(out, site_alleles(clf), {"S1": dict.fromkeys(positions, 1)})

    def test_classify(self, sparse_vcf: Path, tmp_path: Path) -> None:
        out, tsv = tmp_path / "r.json", tmp_path / "r.tsv"
        res = CliRunner().invoke(
            cli.main,
            ["classify", str(sparse_vcf), "-t", TREE, "-s", DB38, "--min-depth", "1"]
            + ["-o", str(out), "--tsv-out", str(tsv)],
        )

        assert res.exit_code == 1
        assert "low_evidence" in res.output and "--min-path-derived 3" in res.output
        result = json.loads(out.read_text())
        assert (result["call_status"], result["min_path_derived"]) == ("low_evidence", 3)
        assert _rows(tsv)[0]["call_status"] == "low_evidence"

    def test_option_reaches_the_classifier(self, sparse_vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "r.json"
        res = CliRunner().invoke(
            cli.main,
            ["classify", str(sparse_vcf), "-t", TREE, "-s", DB38, "--min-depth", "1"]
            + ["--min-path-derived", "2", "-o", str(out)],
        )

        assert res.exit_code == 0
        assert json.loads(out.read_text())["call_status"] == "ok"

    def test_batch(self, sparse_vcf: Path, l21_vcf: Path, tmp_path: Path) -> None:
        out = tmp_path / "b.tsv"
        res = CliRunner().invoke(
            cli.main,
            ["batch", str(l21_vcf), str(sparse_vcf), "-t", TREE, "-s", DB38, "-o", str(out)]
            + ["--min-depth", "1"],
        )

        assert res.exit_code == 0
        assert [r["status"] for r in _rows(out)] == ["ok", "low_evidence"]
        assert "NA (low_evidence)" in res.output


class TestOutputGuardsReview:
    """B8 review: guards a writable directory and the data directory's files."""

    def test_an_unwritable_directory_fails_before_the_run(
        self, l21_vcf: Path, tmp_path: Path
    ) -> None:
        ro = tmp_path / "ro"
        ro.mkdir()
        out = ro / "r.json"
        out.write_text("old\n")
        out.chmod(0o666)
        ro.chmod(0o555)
        try:
            res = CliRunner().invoke(
                cli.main, ["classify", str(l21_vcf), "-t", TREE, "-s", DB38, "-o", str(out)]
            )
        finally:
            ro.chmod(0o755)

        assert res.exit_code == 2, res.output
        assert "Classifying" not in res.output
        assert out.read_text() == "old\n"

    def test_the_default_isogg_list_is_guarded(self, l21_vcf: Path, tmp_path: Path) -> None:
        import shutil

        data = tmp_path / "data"
        data.mkdir()
        isogg = data / "isogg_snps_grch38.txt"
        shutil.copy(MINITREE_DIR.parent / "sample_isogg.txt", isogg)
        before = isogg.read_bytes()
        res = CliRunner().invoke(
            cli.main,
            ["classify", str(l21_vcf), "-t", TREE, "-s", DB38, "--isogg"]
            + ["--data-dir", str(data), "-o", str(isogg)],
        )

        assert res.exit_code == 2, res.output
        assert isogg.read_bytes() == before


def test_a_tolerance_na_is_explained_as_inconsistent() -> None:
    # G2 review N3: --branch-p-value can leave no candidate, with no counts to report
    from yallhap.classifier import CALL_LOW_EVIDENCE, HaplogroupCall

    na = HaplogroupCall(sample="S", haplogroup="NA", confidence=0.0, call_status=CALL_LOW_EVIDENCE)

    assert "--branch-p-value" in cli._na_note(na, 3)
    assert "0 derived" not in cli._na_note(na, 3)


def test_atomic_write_keeps_a_symlink_and_the_mode(tmp_path: Path) -> None:
    # B8 review N8
    target = tmp_path / "real.json"
    target.write_text("old\n")
    target.chmod(0o640)
    link = tmp_path / "link.json"
    link.symlink_to(target)

    with cli._atomic_write(link) as f:
        f.write("new\n")

    assert link.is_symlink()
    assert target.read_text() == "new\n"
    assert target.stat().st_mode & 0o777 == 0o640
