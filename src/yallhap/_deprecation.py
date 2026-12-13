"""
Deprecation warnings for the public names that have no caller (Decision 22).

Each is deprecated in 2.2 and removed in 3.0.
"""

from __future__ import annotations

import warnings

REMOVED_IN = "3.0"
NO_REPLACEMENT = "there is no replacement"


def warn_deprecated(name: str, instead: str, stacklevel: int = 3) -> None:
    """Warn that `name` is deprecated; `instead` names its replacement, or NO_REPLACEMENT."""
    warnings.warn(
        f"{name} is deprecated and will be removed in {REMOVED_IN}; {instead}",
        DeprecationWarning,
        stacklevel=stacklevel,
    )
