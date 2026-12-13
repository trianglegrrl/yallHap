"""The result types' home after the I4 move from yallhap.classifier to yallhap.call.

They live in yallhap.call, so inspect.getsource finds them and a 2.2 pickle names
yallhap.call (2.1 and earlier can't load it). A pickle from before the move names
yallhap.classifier, which still exports them, so it loads here.
"""

from __future__ import annotations

import base64
import inspect
import pickle

import pytest

from yallhap.call import HaplogroupCall, QCScores, SNPStats

# pickle.dumps(protocol=2) of the call below, made with the code at 9a7f252, before the
# result types moved out of classifier.py
OLD_PICKLE = base64.b64decode(
    "gAJjeWFsbGhhcC5jbGFzc2lmaWVyCkhhcGxvZ3JvdXBDYWxsCnEAKYFxAX1xAihYBgAAAHNhbXBsZXEDWAIAAABT"
    "MXEEWAoAAABoYXBsb2dyb3VwcQVYBQAAAFItTDIxcQZYCgAAAGNvbmZpZGVuY2VxB0c/7MzMzMzMzVgPAAAAY29u"
    "ZmlkZW5jZV90eXBlcQhYDQAAAHN1cHBvcnRfc2NvcmVxCVgJAAAAcWNfc2NvcmVzcQpjeWFsbGhhcC5jbGFzc2lm"
    "aWVyClFDU2NvcmVzCnELKYFxDH1xDShYDAAAAHFjMV9iYWNrYm9uZXEORz/wAAAAAAAAWAwAAABxYzJfdGVybWlu"
    "YWxxD05YCAAAAHFjM19wYXRocRBOdWJYBAAAAHBhdGhxEV1xEihYAQAAAFJxE2gGZVgNAAAAZGVmaW5pbmdfc25w"
    "c3EUXXEVWAwAAABhbHRlcm5hdGl2ZXNxFl1xF1gJAAAAc25wX3N0YXRzcRhjeWFsbGhhcC5jbGFzc2lmaWVyClNO"
    "UFN0YXRzCnEZKYFxGn1xGyhYEgAAAGluZm9ybWF0aXZlX3Rlc3RlZHEcSwBYBwAAAGRlcml2ZWRxHUsDWAkAAABh"
    "bmNlc3RyYWxxHksAWAcAAABtaXNzaW5ncR9LAFgPAAAAZmlsdGVyZWRfZGFtYWdlcSBLAFgLAAAAcGF0aF90ZXN0"
    "ZWRxIUsAWAwAAABwYXRoX2Rlcml2ZWRxIksAWA4AAABwYXRoX2FuY2VzdHJhbHEjSwBYDAAAAHBhdGhfbWlzc2lu"
    "Z3EkSwB1YlgJAAAAcmVmZXJlbmNlcSVYAAAAAHEmWAwAAAB0cmVlX3ZlcnNpb25xJ2gmWAkAAABwb3N0ZXJpb3Jx"
    "KE5YDwAAAGNyZWRpYmxlX3NldF85NXEpXXEqWA4AAABsb2dfbGlrZWxpaG9vZHErTlgOAAAAcmVmZXJlbmNlX2Rh"
    "dGFxLH1xLVgLAAAAY2FsbF9zdGF0dXNxLlgCAAAAb2txL1gNAAAAc3RvcHBlZF9hYm92ZXEwTnViLg=="
)


def _call() -> HaplogroupCall:
    return HaplogroupCall(
        "S1",
        "R-L21",
        0.9,
        path=["R", "R-L21"],
        snp_stats=SNPStats(derived=3),
        qc_scores=QCScores(qc1_backbone=1.0),
    )


@pytest.mark.parametrize("cls", [HaplogroupCall, SNPStats, QCScores])
def test_the_source_of_the_type_is_found(cls: type) -> None:
    assert cls.__module__ == "yallhap.call"
    assert inspect.getsource(cls).startswith(f"@dataclass\nclass {cls.__name__}:")


@pytest.mark.parametrize(
    "obj", [_call(), SNPStats(derived=3), QCScores(qc1_backbone=1.0)], ids=type
)
def test_a_pickle_names_yallhap_call(obj: object) -> None:
    data = pickle.dumps(obj, protocol=2)

    assert f"cyallhap.call\n{type(obj).__name__}\n".encode() in data
    assert b"yallhap.classifier" not in data


@pytest.mark.parametrize("protocol", range(pickle.HIGHEST_PROTOCOL + 1))
def test_a_call_round_trips(protocol: int) -> None:
    call = _call()

    assert pickle.loads(pickle.dumps(call, protocol=protocol)) == call


def test_a_pickle_from_before_the_move_loads() -> None:
    assert pickle.loads(OLD_PICKLE) == _call()
