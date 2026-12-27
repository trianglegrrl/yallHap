"""
What lets one classifier serve several threads, or be sent to another process.

A classifier numbers the distinct calls it has seen in one table that its engine and
filter read. Two threads adding to it at once could number a call twice, so the
classifier's methods take its lock. A pickled classifier leaves the lock and the table
behind, and its copy starts them anew.
"""

from __future__ import annotations

import threading

# What a pickled classifier leaves behind
PER_COPY = ("_lock", "_table", "_engine", "_table_filter")


class OneAtATime:
    """A lock for the methods that read or classify, and pickling without it or the table."""

    _lock: threading.RLock

    def _new_call_table(self) -> None:
        raise NotImplementedError

    def _start_sharing(self) -> None:
        self._lock = threading.RLock()
        self._new_call_table()

    def __getstate__(self) -> dict[str, object]:
        return {k: v for k, v in self.__dict__.items() if k not in PER_COPY}

    def __setstate__(self, state: dict[str, object]) -> None:
        self.__dict__.update(state)
        self._start_sharing()
