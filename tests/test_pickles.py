"""
SNP, Variant and Node use slots (F8), and still load the pickles made before them.

A dataclass without slots pickles its __dict__. A slotted one has no __dict__ to
restore that into, so each class takes its state from a dict (what the older code
wrote, and what __getstate__ now writes) or from (None, dict), the default state of
a slotted object, as the slots commit wrote it. Protocols 0 and 1 need __getstate__.
"""

from __future__ import annotations

import base64
import copy
import pickle
from dataclasses import fields

import pytest

from yallhap.snps import SNP
from yallhap.tree import Node
from yallhap.vcf import Variant

OBJECTS = {
    "SNP": SNP(
        name="L21",
        aliases=["M529", "S145"],
        position_grch37=2887478,
        position_grch38=2655229,
        ancestral="C",
        derived="T",
        haplogroup="R-L21",
    ),
    "Variant": Variant(
        chrom="Y",
        position=2655229,
        ref="C",
        alt=("T",),
        genotype=1,
        depth=12,
        quality=99,
        allele_depth=(0, 12),
    ),
    "Node": Node(
        name="R-L21",
        snps=["L21", "M529"],
        parent_name="R-P312",
        children_names=["R-DF13"],
        depth=7,
        formed=4700,
        tmrca=4400,
        mutation_count=3,
    ),
}

# pickle.dumps(OBJECTS[kind], protocol), base64, made with the code at b2d4b8b,
# before the slots
OLD_PICKLES: dict[tuple[str, int], str] = {
    ("SNP", 0): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnAwCihjeWFsbGhhcC5zbnBzClNOUApwMQpjX19idWlsdGlu"
        "X18Kb2JqZWN0CnAyCk50cDMKUnA0CihkcDUKVm5hbWUKcDYKVkwyMQpwNwpzVmFsaWFzZXMKcDgKKGxw"
        "OQpWTTUyOQpwMTAKYVZTMTQ1CnAxMQphc1Zwb3NpdGlvbl9ncmNoMzcKcDEyCkkyODg3NDc4CnNWcG9z"
        "aXRpb25fZ3JjaDM4CnAxMwpJMjY1NTIyOQpzVnBvc2l0aW9uX3QydApwMTQKTnNWYW5jZXN0cmFsCnAx"
        "NQpWQwpwMTYKc1ZkZXJpdmVkCnAxNwpWVApwMTgKc1ZoYXBsb2dyb3VwCnAxOQpWUi1MMjEKcDIwCnNi"
        "Lg=="
    ),
    ("SNP", 1): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnEAKGN5YWxsaGFwLnNucHMKU05QCnEBY19fYnVpbHRpbl9f"
        "Cm9iamVjdApxAk50cQNScQR9cQUoWAQAAABuYW1lcQZYAwAAAEwyMXEHWAcAAABhbGlhc2VzcQhdcQko"
        "WAQAAABNNTI5cQpYBAAAAFMxNDVxC2VYDwAAAHBvc2l0aW9uX2dyY2gzN3EMSjYPLABYDwAAAHBvc2l0"
        "aW9uX2dyY2gzOHENSv2DKABYDAAAAHBvc2l0aW9uX3QydHEOTlgJAAAAYW5jZXN0cmFscQ9YAQAAAENx"
        "EFgHAAAAZGVyaXZlZHERWAEAAABUcRJYCgAAAGhhcGxvZ3JvdXBxE1gFAAAAUi1MMjFxFHViLg=="
    ),
    ("SNP", 2): (
        "gAJjeWFsbGhhcC5zbnBzClNOUApxACmBcQF9cQIoWAQAAABuYW1lcQNYAwAAAEwyMXEEWAcAAABhbGlh"
        "c2VzcQVdcQYoWAQAAABNNTI5cQdYBAAAAFMxNDVxCGVYDwAAAHBvc2l0aW9uX2dyY2gzN3EJSjYPLABY"
        "DwAAAHBvc2l0aW9uX2dyY2gzOHEKSv2DKABYDAAAAHBvc2l0aW9uX3QydHELTlgJAAAAYW5jZXN0cmFs"
        "cQxYAQAAAENxDVgHAAAAZGVyaXZlZHEOWAEAAABUcQ9YCgAAAGhhcGxvZ3JvdXBxEFgFAAAAUi1MMjFx"
        "EXViLg=="
    ),
    ("SNP", 3): (
        "gANjeWFsbGhhcC5zbnBzClNOUApxACmBcQF9cQIoWAQAAABuYW1lcQNYAwAAAEwyMXEEWAcAAABhbGlh"
        "c2VzcQVdcQYoWAQAAABNNTI5cQdYBAAAAFMxNDVxCGVYDwAAAHBvc2l0aW9uX2dyY2gzN3EJSjYPLABY"
        "DwAAAHBvc2l0aW9uX2dyY2gzOHEKSv2DKABYDAAAAHBvc2l0aW9uX3QydHELTlgJAAAAYW5jZXN0cmFs"
        "cQxYAQAAAENxDVgHAAAAZGVyaXZlZHEOWAEAAABUcQ9YCgAAAGhhcGxvZ3JvdXBxEFgFAAAAUi1MMjFx"
        "EXViLg=="
    ),
    ("SNP", 4): (
        "gASVugAAAAAAAACMDHlhbGxoYXAuc25wc5SMA1NOUJSTlCmBlH2UKIwEbmFtZZSMA0wyMZSMB2FsaWFz"
        "ZXOUXZQojARNNTI5lIwEUzE0NZRljA9wb3NpdGlvbl9ncmNoMzeUSjYPLACMD3Bvc2l0aW9uX2dyY2gz"
        "OJRK/YMoAIwMcG9zaXRpb25fdDJ0lE6MCWFuY2VzdHJhbJSMAUOUjAdkZXJpdmVklIwBVJSMCmhhcGxv"
        "Z3JvdXCUjAVSLUwyMZR1Yi4="
    ),
    ("SNP", 5): (
        "gAWVugAAAAAAAACMDHlhbGxoYXAuc25wc5SMA1NOUJSTlCmBlH2UKIwEbmFtZZSMA0wyMZSMB2FsaWFz"
        "ZXOUXZQojARNNTI5lIwEUzE0NZRljA9wb3NpdGlvbl9ncmNoMzeUSjYPLACMD3Bvc2l0aW9uX2dyY2gz"
        "OJRK/YMoAIwMcG9zaXRpb25fdDJ0lE6MCWFuY2VzdHJhbJSMAUOUjAdkZXJpdmVklIwBVJSMCmhhcGxv"
        "Z3JvdXCUjAVSLUwyMZR1Yi4="
    ),
    ("Variant", 0): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnAwCihjeWFsbGhhcC52Y2YKVmFyaWFudApwMQpjX19idWls"
        "dGluX18Kb2JqZWN0CnAyCk50cDMKUnA0CihkcDUKVmNocm9tCnA2ClZZCnA3CnNWcG9zaXRpb24KcDgK"
        "STI2NTUyMjkKc1ZyZWYKcDkKVkMKcDEwCnNWYWx0CnAxMQooVlQKcDEyCnRwMTMKc1ZnZW5vdHlwZQpw"
        "MTQKSTEKc1ZkZXB0aApwMTUKSTEyCnNWcXVhbGl0eQpwMTYKSTk5CnNWYWxsZWxlX2RlcHRoCnAxNwoo"
        "STAKSTEyCnRwMTgKc1ZoZXRlcm96eWdvdXMKcDE5CkkwMApzYi4="
    ),
    ("Variant", 1): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnEAKGN5YWxsaGFwLnZjZgpWYXJpYW50CnEBY19fYnVpbHRp"
        "bl9fCm9iamVjdApxAk50cQNScQR9cQUoWAUAAABjaHJvbXEGWAEAAABZcQdYCAAAAHBvc2l0aW9ucQhK"
        "/YMoAFgDAAAAcmVmcQlYAQAAAENxClgDAAAAYWx0cQsoWAEAAABUcQx0cQ1YCAAAAGdlbm90eXBlcQ5L"
        "AVgFAAAAZGVwdGhxD0sMWAcAAABxdWFsaXR5cRBLY1gMAAAAYWxsZWxlX2RlcHRocREoSwBLDHRxElgM"
        "AAAAaGV0ZXJvenlnb3VzcRNJMDAKdWIu"
    ),
    ("Variant", 2): (
        "gAJjeWFsbGhhcC52Y2YKVmFyaWFudApxACmBcQF9cQIoWAUAAABjaHJvbXEDWAEAAABZcQRYCAAAAHBv"
        "c2l0aW9ucQVK/YMoAFgDAAAAcmVmcQZYAQAAAENxB1gDAAAAYWx0cQhYAQAAAFRxCYVxClgIAAAAZ2Vu"
        "b3R5cGVxC0sBWAUAAABkZXB0aHEMSwxYBwAAAHF1YWxpdHlxDUtjWAwAAABhbGxlbGVfZGVwdGhxDksA"
        "SwyGcQ9YDAAAAGhldGVyb3p5Z291c3EQiXViLg=="
    ),
    ("Variant", 3): (
        "gANjeWFsbGhhcC52Y2YKVmFyaWFudApxACmBcQF9cQIoWAUAAABjaHJvbXEDWAEAAABZcQRYCAAAAHBv"
        "c2l0aW9ucQVK/YMoAFgDAAAAcmVmcQZYAQAAAENxB1gDAAAAYWx0cQhYAQAAAFRxCYVxClgIAAAAZ2Vu"
        "b3R5cGVxC0sBWAUAAABkZXB0aHEMSwxYBwAAAHF1YWxpdHlxDUtjWAwAAABhbGxlbGVfZGVwdGhxDksA"
        "SwyGcQ9YDAAAAGhldGVyb3p5Z291c3EQiXViLg=="
    ),
    ("Variant", 4): (
        "gASVnQAAAAAAAACMC3lhbGxoYXAudmNmlIwHVmFyaWFudJSTlCmBlH2UKIwFY2hyb22UjAFZlIwIcG9z"
        "aXRpb26USv2DKACMA3JlZpSMAUOUjANhbHSUjAFUlIWUjAhnZW5vdHlwZZRLAYwFZGVwdGiUSwyMB3F1"
        "YWxpdHmUS2OMDGFsbGVsZV9kZXB0aJRLAEsMhpSMDGhldGVyb3p5Z291c5SJdWIu"
    ),
    ("Variant", 5): (
        "gAWVnQAAAAAAAACMC3lhbGxoYXAudmNmlIwHVmFyaWFudJSTlCmBlH2UKIwFY2hyb22UjAFZlIwIcG9z"
        "aXRpb26USv2DKACMA3JlZpSMAUOUjANhbHSUjAFUlIWUjAhnZW5vdHlwZZRLAYwFZGVwdGiUSwyMB3F1"
        "YWxpdHmUS2OMDGFsbGVsZV9kZXB0aJRLAEsMhpSMDGhldGVyb3p5Z291c5SJdWIu"
    ),
    ("Node", 0): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnAwCihjeWFsbGhhcC50cmVlCk5vZGUKcDEKY19fYnVpbHRp"
        "bl9fCm9iamVjdApwMgpOdHAzClJwNAooZHA1ClZuYW1lCnA2ClZSLUwyMQpwNwpzVnNucHMKcDgKKGxw"
        "OQpWTDIxCnAxMAphVk01MjkKcDExCmFzVnBhcmVudF9uYW1lCnAxMgpWUi1QMzEyCnAxMwpzVmNoaWxk"
        "cmVuX25hbWVzCnAxNAoobHAxNQpWUi1ERjEzCnAxNgphc1ZkZXB0aApwMTcKSTcKc1Zmb3JtZWQKcDE4"
        "Ckk0NzAwCnNWdG1yY2EKcDE5Ckk0NDAwCnNWbXV0YXRpb25fY291bnQKcDIwCkkzCnNiLg=="
    ),
    ("Node", 1): (
        "Y2NvcHlfcmVnCl9yZWNvbnN0cnVjdG9yCnEAKGN5YWxsaGFwLnRyZWUKTm9kZQpxAWNfX2J1aWx0aW5f"
        "XwpvYmplY3QKcQJOdHEDUnEEfXEFKFgEAAAAbmFtZXEGWAUAAABSLUwyMXEHWAQAAABzbnBzcQhdcQko"
        "WAMAAABMMjFxClgEAAAATTUyOXELZVgLAAAAcGFyZW50X25hbWVxDFgGAAAAUi1QMzEycQ1YDgAAAGNo"
        "aWxkcmVuX25hbWVzcQ5dcQ9YBgAAAFItREYxM3EQYVgFAAAAZGVwdGhxEUsHWAYAAABmb3JtZWRxEk1c"
        "ElgFAAAAdG1yY2FxE00wEVgOAAAAbXV0YXRpb25fY291bnRxFEsDdWIu"
    ),
    ("Node", 2): (
        "gAJjeWFsbGhhcC50cmVlCk5vZGUKcQApgXEBfXECKFgEAAAAbmFtZXEDWAUAAABSLUwyMXEEWAQAAABz"
        "bnBzcQVdcQYoWAMAAABMMjFxB1gEAAAATTUyOXEIZVgLAAAAcGFyZW50X25hbWVxCVgGAAAAUi1QMzEy"
        "cQpYDgAAAGNoaWxkcmVuX25hbWVzcQtdcQxYBgAAAFItREYxM3ENYVgFAAAAZGVwdGhxDksHWAYAAABm"
        "b3JtZWRxD01cElgFAAAAdG1yY2FxEE0wEVgOAAAAbXV0YXRpb25fY291bnRxEUsDdWIu"
    ),
    ("Node", 3): (
        "gANjeWFsbGhhcC50cmVlCk5vZGUKcQApgXEBfXECKFgEAAAAbmFtZXEDWAUAAABSLUwyMXEEWAQAAABz"
        "bnBzcQVdcQYoWAMAAABMMjFxB1gEAAAATTUyOXEIZVgLAAAAcGFyZW50X25hbWVxCVgGAAAAUi1QMzEy"
        "cQpYDgAAAGNoaWxkcmVuX25hbWVzcQtdcQxYBgAAAFItREYxM3ENYVgFAAAAZGVwdGhxDksHWAYAAABm"
        "b3JtZWRxD01cElgFAAAAdG1yY2FxEE0wEVgOAAAAbXV0YXRpb25fY291bnRxEUsDdWIu"
    ),
    ("Node", 4): (
        "gASVsAAAAAAAAACMDHlhbGxoYXAudHJlZZSMBE5vZGWUk5QpgZR9lCiMBG5hbWWUjAVSLUwyMZSMBHNu"
        "cHOUXZQojANMMjGUjARNNTI5lGWMC3BhcmVudF9uYW1llIwGUi1QMzEylIwOY2hpbGRyZW5fbmFtZXOU"
        "XZSMBlItREYxM5RhjAVkZXB0aJRLB4wGZm9ybWVklE1cEowFdG1yY2GUTTARjA5tdXRhdGlvbl9jb3Vu"
        "dJRLA3ViLg=="
    ),
    ("Node", 5): (
        "gAWVsAAAAAAAAACMDHlhbGxoYXAudHJlZZSMBE5vZGWUk5QpgZR9lCiMBG5hbWWUjAVSLUwyMZSMBHNu"
        "cHOUXZQojANMMjGUjARNNTI5lGWMC3BhcmVudF9uYW1llIwGUi1QMzEylIwOY2hpbGRyZW5fbmFtZXOU"
        "XZSMBlItREYxM5RhjAVkZXB0aJRLB4wGZm9ybWVklE1cEowFdG1yY2GUTTARjA5tdXRhdGlvbl9jb3Vu"
        "dJRLA3ViLg=="
    ),
}


def _state(obj: object) -> dict[str, object]:
    return {f.name: getattr(obj, f.name) for f in fields(obj)}  # type: ignore[arg-type]


@pytest.mark.parametrize("kind, protocol", sorted(OLD_PICKLES))
def test_a_pickle_from_before_the_slots_loads(kind: str, protocol: int) -> None:
    loaded = pickle.loads(base64.b64decode(OLD_PICKLES[(kind, protocol)]))

    assert type(loaded) is type(OBJECTS[kind])
    assert _state(loaded) == _state(OBJECTS[kind])


@pytest.mark.parametrize("kind", sorted(OBJECTS))
@pytest.mark.parametrize("protocol", range(pickle.HIGHEST_PROTOCOL + 1))
def test_each_class_round_trips(kind: str, protocol: int) -> None:
    obj = OBJECTS[kind]

    assert _state(pickle.loads(pickle.dumps(obj, protocol=protocol))) == _state(obj)


@pytest.mark.parametrize("kind", sorted(OBJECTS))
def test_the_default_state_of_a_slotted_object_loads(kind: str) -> None:
    obj = OBJECTS[kind]
    restored = object.__new__(type(obj))

    restored.__setstate__((None, _state(obj)))

    assert _state(restored) == _state(obj)


class PlainSNP(SNP):
    """A subclass without slots: it has a __dict__ for attributes of its own."""


@pytest.mark.parametrize(
    "dump",
    [
        lambda obj: pickle.loads(pickle.dumps(obj, protocol=0)),
        lambda obj: pickle.loads(pickle.dumps(obj, protocol=2)),
        lambda obj: pickle.loads(pickle.dumps(obj, protocol=5)),
        copy.copy,
        copy.deepcopy,
    ],
    ids=["pickle-0", "pickle-2", "pickle-5", "copy", "deepcopy"],
)
def test_a_subclass_keeps_its_own_attributes(dump) -> None:
    obj = PlainSNP(name="L21", position_grch38=2655229, ancestral="C", derived="T")
    obj.note = "an extra attribute"

    restored = dump(obj)

    assert type(restored) is PlainSNP
    assert restored.note == "an extra attribute"
    assert _state(restored) == _state(obj)


def test_a_state_missing_a_field_takes_its_default() -> None:
    # As from a version without the field: haplogroup and aliases are left out
    state = _state(OBJECTS["SNP"])
    del state["haplogroup"], state["aliases"]
    restored = object.__new__(SNP)

    restored.__setstate__(state)

    assert (restored.haplogroup, restored.aliases) == ("", [])
    assert restored.name == "L21"


@pytest.mark.parametrize("cls", [SNP, Variant, Node])
def test_each_class_pickles_with_slotted_state(cls) -> None:
    """
    Frozen slotted dataclasses get pickle methods of their own from @dataclass: from
    Python 3.10 over any the class defines, from 3.11 only where it defines none
    (Variant is frozen since K13). Every class must keep SlottedState's.
    """
    from yallhap._slotted import SlottedState

    assert cls.__getstate__ is SlottedState.__getstate__
    assert cls.__setstate__ is SlottedState.__setstate__
