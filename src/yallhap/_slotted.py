"""
Pickling for the slotted dataclasses (F8): SNP, Variant and Node.

Before 2.2 they had a __dict__, so their pickles hold a dict of fields. A slotted
class has no __dict__ to restore that into, and without __getstate__ it can't be
pickled at protocol 0 or 1 at all. The base below writes a dict of fields and reads
that dict, or (None, dict), the default state of a slotted object.
"""

from __future__ import annotations

from dataclasses import fields
from typing import Any


class SlottedState:
    """A base for slotted dataclasses: their pickles are a dict of fields, as before slots."""

    __slots__ = ()

    def __getstate__(self) -> dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self)}  # type: ignore[arg-type]

    def __setstate__(self, state: dict[str, Any] | tuple[None, dict[str, Any]]) -> None:
        if isinstance(state, tuple):
            state = state[1]
        for name, value in state.items():
            object.__setattr__(self, name, value)
