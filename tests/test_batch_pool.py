"""
K13: how batch starts its worker processes, without starting any.

_classify_in_pool is run against a stand-in pool that records how it was built, so the
shared-classifier path (forked workers), the loading path and the cleanup after each can
be checked on any platform.
"""

from __future__ import annotations

import gc
from pathlib import Path
from types import SimpleNamespace

import pytest

from yallhap import cli_batch

CONTEXT = object()
INITARGS = (Path("tree"), Path("snps"), {"option": 1}, Path("cache"))


class _Future:
    def __init__(self, fn, arg) -> None:
        self._fn, self._arg = fn, arg

    def result(self):
        return self._fn(self._arg)


class _Pool:
    """A ProcessPoolExecutor that runs each task when its result is asked for."""

    made: list[dict] = []

    def __init__(self, **kwargs) -> None:
        self.kwargs = kwargs
        self.frozen = gc.get_freeze_count() > 0
        self.worker_classifier = cli_batch._worker_classifier
        _Pool.made.append(self.__dict__)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def submit(self, fn, arg):
        return _Future(fn, arg)


@pytest.fixture
def pool(monkeypatch):
    gc.unfreeze()  # mutmut freezes the collector before it forks; these tests count freezes
    _Pool.made = []
    monkeypatch.setattr(cli_batch, "ProcessPoolExecutor", _Pool)
    monkeypatch.setattr(cli_batch, "_pool_context", lambda: CONTEXT)
    monkeypatch.setattr(cli_batch, "_echo_outcome", lambda *_: None)
    yield _Pool
    gc.unfreeze()


def _classify(vcf: Path):
    if vcf.name == "bad.vcf":
        raise ValueError("bad file")
    return f"called {vcf.name}"


def test_shared_classifier_pool_forks_with_it_and_cleans_up(pool, monkeypatch) -> None:
    monkeypatch.setattr(cli_batch, "_classify_file", _classify)
    shared = object()
    files = (Path("a.vcf"), Path("bad.vcf"), Path("c.vcf"))

    outcomes = cli_batch._classify_in_pool(files, 3, shared, INITARGS)  # type: ignore[arg-type]

    (made,) = pool.made
    assert made["kwargs"]["max_workers"] == 3
    assert made["kwargs"]["mp_context"] is CONTEXT
    assert "initializer" not in made["kwargs"]
    assert made["worker_classifier"] is shared
    assert made["frozen"]
    assert outcomes[0] == "called a.vcf" and outcomes[2] == "called c.vcf"
    assert isinstance(outcomes[1], ValueError) and str(outcomes[1]) == "bad file"
    assert cli_batch._worker_classifier is None
    assert gc.get_freeze_count() == 0


def test_without_a_shared_classifier_each_worker_loads_its_own(pool, monkeypatch) -> None:
    monkeypatch.setattr(cli_batch, "_classify_file", _classify)

    outcomes = cli_batch._classify_in_pool((Path("a.vcf"),), 2, None, INITARGS)

    (made,) = pool.made
    assert made["kwargs"]["max_workers"] == 2
    assert made["kwargs"]["mp_context"] is CONTEXT
    assert made["kwargs"]["initializer"] is cli_batch._init_worker
    assert made["kwargs"]["initargs"] == INITARGS
    assert made["worker_classifier"] is None
    assert not made["frozen"]
    assert outcomes == ["called a.vcf"]


def test_pool_forks_where_it_can_and_is_left_to_the_platform_on_macos(monkeypatch) -> None:
    asked: list[str | None] = []
    monkeypatch.setattr(cli_batch.mp, "get_context", lambda method=None: asked.append(method))
    monkeypatch.setattr(cli_batch.mp, "get_all_start_methods", lambda: ["spawn", "fork"])

    monkeypatch.setattr(cli_batch.sys, "platform", "linux")
    cli_batch._pool_context()
    assert asked == ["fork"]

    monkeypatch.setattr(cli_batch.sys, "platform", "darwin")
    assert cli_batch._pool_context() is None
    assert asked == ["fork"]


@pytest.mark.parametrize(
    ("context", "expected"),
    [
        (None, False),
        (SimpleNamespace(get_start_method=lambda: "spawn"), False),
        (SimpleNamespace(get_start_method=lambda: "forkserver"), False),
        (SimpleNamespace(get_start_method=lambda: "fork"), True),
    ],
)
def test_forks_only_for_a_fork_context(monkeypatch, context, expected) -> None:
    monkeypatch.setattr(cli_batch, "_pool_context", lambda: context)

    assert cli_batch._forks() is expected


def test_the_real_pool_context_matches_the_platform() -> None:
    context = cli_batch._pool_context()

    if context is not None:
        assert context.get_start_method() == "fork"
