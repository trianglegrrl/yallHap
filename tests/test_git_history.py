"""Tests that read a file from the checkout's history skip without it, unless told not to.

An sdist, a git archive tree and a shallow clone (CI's macOS and full-matrix jobs) don't
hold the history; YALLHAP_REQUIRE_GIT_HISTORY=1, set on the full-clone test job, turns the
skip into a failure so those checks run somewhere they can't skip.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest
from conftest import REQUIRE_GIT_HISTORY, read_git_object

ABSENT = "0" * 40  # no object has this id


def test_an_object_not_in_the_history_skips_without_the_flag(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.delenv(REQUIRE_GIT_HISTORY, raising=False)
    with pytest.raises(pytest.skip.Exception, match=ABSENT):
        read_git_object(ABSENT)


def test_an_object_not_in_the_history_fails_with_the_flag(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv(REQUIRE_GIT_HISTORY, "1")
    with pytest.raises(pytest.fail.Exception, match=REQUIRE_GIT_HISTORY):
        read_git_object(ABSENT)


def test_no_git_skips_without_the_flag_and_fails_with_it(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(shutil, "which", lambda _name: None)
    monkeypatch.delenv(REQUIRE_GIT_HISTORY, raising=False)
    with pytest.raises(pytest.skip.Exception, match="git is not installed"):
        read_git_object("HEAD:README.md")
    monkeypatch.setenv(REQUIRE_GIT_HISTORY, "1")
    with pytest.raises(pytest.fail.Exception, match="git is not installed"):
        read_git_object("HEAD:README.md")


def test_an_object_in_the_history_is_read(tmp_path: Path) -> None:
    if shutil.which("git") is None:
        pytest.skip("git is not installed")
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / "f.txt").write_bytes(b"one\n")
    blob = subprocess.run(
        ["git", "hash-object", "-w", "f.txt"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    assert read_git_object(blob, cwd=tmp_path) == b"one\n"
