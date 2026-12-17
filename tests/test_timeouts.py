"""
Every test has a time limit, so a hang fails the run instead of stalling it.

On Linux, batch's pool forks next to xdist's IO thread with no warning, and a fork there
can deadlock. pytest-timeout fails such a test; the conftest guard then kills its workers.
"""

from __future__ import annotations

import pytest
from conftest import DEFAULT_TIMEOUT_S, TIER_TIMEOUT_S, tier_timeouts


def test_pytest_timeout_is_loaded_with_the_default_limit(request: pytest.FixtureRequest) -> None:
    assert request.config.pluginmanager.hasplugin("timeout")
    assert float(request.config.getini("timeout")) == DEFAULT_TIMEOUT_S


def test_a_default_run_test_has_the_default_limit(request: pytest.FixtureRequest) -> None:
    assert request.node.get_closest_marker("timeout") is None


class _Item:
    """The part of a pytest.Item that the tier limit reads and writes."""

    def __init__(self, *markers: pytest.MarkDecorator) -> None:
        self.own_markers = [m.mark for m in markers]

    def get_closest_marker(self, name: str) -> pytest.Mark | None:
        return next((m for m in self.own_markers if m.name == name), None)

    def add_marker(self, marker: pytest.MarkDecorator) -> None:
        self.own_markers.append(marker.mark)


@pytest.mark.parametrize("tier", [pytest.mark.vm, pytest.mark.release])
def test_a_tier_test_gets_the_tier_limit(tier: pytest.MarkDecorator) -> None:
    item = _Item(tier)
    tier_timeouts([item])
    assert item.get_closest_marker("timeout").args == (TIER_TIMEOUT_S,)


def test_a_tier_test_keeps_its_own_limit() -> None:
    item = _Item(pytest.mark.vm, pytest.mark.timeout(5))
    tier_timeouts([item])
    assert [m.args for m in item.own_markers if m.name == "timeout"] == [(5,)]


def test_a_default_run_test_gets_no_marker() -> None:
    item = _Item()
    tier_timeouts([item])
    assert item.own_markers == []
