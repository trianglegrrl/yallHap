"""
K13: the validation harness's output does not depend on how its men are split.

scripts/validate_concordance.py and scripts/score_attainable.py run as scripts (their
worker pools pickle functions by module, so they can't run from an imported copy), on
a generated multi-sample VCF, in one process and in a pool with small chunks.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from minitree import MINITREE_DIR, VARIED_TARGETS, load_snp_db, load_tree, write_varied_vcf

from yallhap.classifier import HaplogroupClassifier

SCRIPTS = Path(__file__).parent.parent / "scripts"


def _load(name: str):  # type: ignore[no-untyped-def]
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def inputs(tmp_path_factory) -> tuple[Path, Path, Path]:
    """A bundle (minitree, GRCh38), the varied VCF and its men's labels."""
    root = tmp_path_factory.mktemp("harness")
    bundle = root / "bundle"
    bundle.mkdir()
    shutil.copy(MINITREE_DIR / "tree.json", bundle / "yfull_tree.json")
    shutil.copy(MINITREE_DIR / "snps_grch38.csv", bundle / "ybrowse_snps_grch38.csv")
    clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
    vcf = write_varied_vcf(root / "varied.vcf", clf)
    labels = root / "labels.tsv"
    labels.write_text("".join(f"M{i}\t{t}\n" for i, t in enumerate(VARIED_TARGETS)))
    return bundle, vcf, labels


def _run(script: str, *args: object) -> None:
    result = subprocess.run(
        [sys.executable, str(SCRIPTS / script), *map(str, args)],
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr


def test_calls_and_attainable_scores_do_not_depend_on_the_split(inputs, tmp_path) -> None:
    bundle, vcf, labels = inputs
    outputs = {}
    memory = {}
    for name, workers, chunk in (("serial", 1, 100), ("pooled", 2, 2)):
        out = tmp_path / name / "results"  # summary_attainable.json records the name
        _run(
            "validate_concordance.py",
            *("--vcf", vcf, "--labels", labels, "--reference", "grch38", "--bundle", bundle),
            *("--out", out, "--workers", workers, "--chunk", chunk, "--allow-dirty"),
        )
        _run(
            "score_attainable.py",
            *(out, "--vcf", vcf, "--bundle", bundle, "--reference", "grch38"),
            *("--workers", workers, "--chunk", chunk),
        )
        attainable = json.loads((out / "summary_attainable.json").read_text())
        memory[name] = (
            json.loads((out / "summary.json").read_text())["peak_rss_gb"],
            attainable.pop("peak_rss_gb"),
        )
        # Everything but the memory record, which differs from run to run
        outputs[name] = ((out / "calls.tsv").read_text(), attainable)

    assert outputs["pooled"] == outputs["serial"]
    for records in memory.values():
        for record in records:
            assert "don't add them up" in record["note"]
            assert record["parent"] > 0
            assert all(gb > 0 for gb in record["workers"])
    # validate_concordance always runs a pool; score_attainable only with --workers 2
    assert len(memory["serial"][0]["workers"]) == 1
    assert memory["serial"][1]["workers"] == []
    assert 1 <= len(memory["pooled"][1]["workers"]) <= 2
    calls = outputs["serial"][0].splitlines()
    assert len(calls) == 1 + len(VARIED_TARGETS)
    assert any("\texact\t" in row for row in calls[1:])


@pytest.mark.parametrize(
    ("n", "workers", "chunk", "sizes"),
    [
        (10, 1, None, [5, 5]),
        (11, 2, None, [3, 3, 3, 2]),
        (3, 8, None, [1, 1, 1]),
        (10, 4, 4, [4, 4, 2]),
        (0, 4, None, []),
    ],
)
def test_chunks_default_to_two_a_worker(n, workers, chunk, sizes) -> None:
    men = [f"S{i}" for i in range(n)]
    chunks = _load("validate_concordance").chunks_of(men, workers, chunk)
    assert [len(c) for c in chunks] == sizes
    assert [m for c in chunks for m in c] == men


FORKS = sys.platform not in ("darwin", "win32")


@pytest.fixture
def gc_calls(monkeypatch) -> list[str]:
    """gc.freeze and gc.unfreeze calls, recorded instead of made.

    A count of frozen objects can't be asserted: CPython 3.12 starts with some frozen.
    """
    import gc

    calls: list[str] = []
    monkeypatch.setattr(gc, "freeze", lambda: calls.append("freeze"))
    monkeypatch.setattr(gc, "unfreeze", lambda: calls.append("unfreeze"))
    return calls


@pytest.fixture(params=["platform", "no-fork"])
def path(request, monkeypatch):  # type: ignore[no-untyped-def]
    """validate_concordance, on this platform's path, or with fork unavailable."""
    mod = _load("validate_concordance")
    if request.param == "no-fork":
        monkeypatch.setattr(mod.mp, "get_all_start_methods", lambda: ["spawn"])
    return mod, FORKS and request.param == "platform"


def test_worker_pool_loads_once_in_the_parent_where_it_forks(path, gc_calls) -> None:
    mod, forks = path
    loads: list[str] = []
    with mod.worker_pool(2, loads.append, ("loaded",)) as pool:
        assert pool.submit(abs, -3).result() == 3
    assert loads == (["loaded"] if forks else [])
    # Frozen before the fork and unfrozen after the pool; untouched without a fork
    assert gc_calls == (["freeze", "unfreeze"] if forks else [])


def test_worker_pool_unfreezes_when_its_body_fails(path, gc_calls) -> None:
    mod, forks = path
    with pytest.raises(RuntimeError, match="boom"), mod.worker_pool(1, len, ((),)):
        raise RuntimeError("boom")
    assert gc_calls == (["freeze", "unfreeze"] if forks else [])


def test_worker_pool_cancels_waiting_chunks_when_its_body_fails(path) -> None:
    """A failure surfaces after the chunks running finish, not after every chunk queued."""
    import time

    mod, _ = path
    with pytest.raises(RuntimeError, match="boom"), mod.worker_pool(1, len, ((),)) as pool:
        futures = [pool.submit(time.sleep, 0.2) for _ in range(20)]
        futures[0].result()
        raise RuntimeError("boom")
    assert sum(f.cancelled() for f in futures) >= 15


def test_worker_pool_keeps_queued_chunks_on_a_normal_exit(path) -> None:
    """Leaving the body without waiting still runs every chunk it queued."""
    import time

    mod, _ = path
    with mod.worker_pool(1, len, ((),)) as pool:
        futures = [pool.submit(time.sleep, 0.01) for _ in range(8)]
    assert not any(f.cancelled() for f in futures)
    assert all(f.done() and f.exception() is None for f in futures)


def test_validate_concordance_refuses_zero_workers(inputs, tmp_path) -> None:
    from click.testing import CliRunner

    bundle, vcf, labels = inputs
    result = CliRunner().invoke(
        _load("validate_concordance").main,
        ["--vcf", str(vcf), "--labels", str(labels), "--bundle", str(bundle)]
        + ["--out", str(tmp_path / "out"), "--workers", "0", "--allow-dirty"],
    )
    assert result.exit_code == 2
    assert "--workers" in result.output
