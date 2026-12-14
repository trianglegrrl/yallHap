"""
Pickling for the slotted dataclasses (F8): SNP, Variant and Node.

Before 2.2 they had a __dict__, so their pickles hold a dict of fields. A slotted
class has no __dict__ to restore that into, and without __getstate__ it can't be
pickled at protocol 0 or 1 at all. The base below writes a dict of fields and reads
that dict, or (None, dict), the default state of a slotted object.
"""

from __future__ import annotations

from dataclasses import MISSING, fields
from typing import Any


class SlottedState:
    """A base for slotted dataclasses: their pickles are a dict of fields, as before slots."""

    __slots__ = ()

    def __getstate__(self) -> dict[str, Any]:
        """The fields, plus a subclass's own attributes if it has a __dict__."""
        state = {f.name: getattr(self, f.name) for f in fields(self)}  # type: ignore[arg-type]
        state.update(getattr(self, "__dict__", {}))
        return state

    def __setstate__(self, state: dict[str, Any] | tuple[None, dict[str, Any]]) -> None:
        """
        Restore from a dict, or from (None, dict). A field the state lacks (a pickle
        from a version without it) takes its default, where it has one.
        """
        if isinstance(state, tuple):
            state = state[1]
        for f in fields(self):  # type: ignore[arg-type]
            if f.name in state:
                continue
            if f.default is not MISSING:
                object.__setattr__(self, f.name, f.default)
            elif f.default_factory is not MISSING:
                object.__setattr__(self, f.name, f.default_factory())
        for name, value in state.items():
            object.__setattr__(self, name, value)
