"""Tool resolution, including the SignalP absolute-path trap."""
import os
import stat
from pathlib import Path

import pytest

from effectorhunt.utils import (PATH_SENSITIVE_TOOLS, ToolMissingError,
                                resolve_tool, tool_location)


def _make_exe(d: Path, name: str) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    p = d / name
    p.write_text("#!/bin/sh\nexit 0\n")
    p.chmod(p.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    return p


@pytest.fixture()
def bindir(tmp_path, monkeypatch):
    d = tmp_path / "bin"
    d.mkdir()
    monkeypatch.setenv("PATH", str(d), prepend=False)
    return d


def test_signalp_is_invoked_by_bare_name(bindir):
    """SignalP 5 breaks when handed an absolute path - we must invoke by name."""
    _make_exe(bindir, "signalp")
    assert resolve_tool("signalp") == "signalp"


def test_signalp_bare_name_even_when_configured_absolutely(bindir):
    p = _make_exe(bindir, "signalp")
    assert resolve_tool("signalp", str(p)) == "signalp"


def test_signalp_outside_path_keeps_absolute_path(bindir, tmp_path):
    """If the configured binary is NOT the one on PATH, we must not substitute."""
    _make_exe(bindir, "signalp")
    other = _make_exe(tmp_path / "opt", "signalp")
    assert resolve_tool("signalp", str(other)) == str(other)


def test_ordinary_tool_keeps_absolute_path(bindir):
    p = _make_exe(bindir, "hmmsearch")
    assert resolve_tool("hmmsearch") == str(p)
    assert "hmmsearch" not in PATH_SENSITIVE_TOOLS


def test_explicit_path_wins_for_ordinary_tool(bindir, tmp_path):
    _make_exe(bindir, "hmmsearch")
    other = _make_exe(tmp_path / "opt", "hmmsearch")
    assert resolve_tool("hmmsearch", str(other)) == str(other)


def test_tool_location_reports_the_real_file(bindir):
    p = _make_exe(bindir, "signalp")
    assert tool_location("signalp") == str(p)     # display path...
    assert resolve_tool("signalp") == "signalp"   # ...differs from invocation


def test_missing_tool_raises_with_guidance(bindir):
    with pytest.raises(ToolMissingError) as e:
        resolve_tool("tmhmm")
    assert "PATH" in str(e.value)


def test_missing_tool_optional_returns_none(bindir):
    assert resolve_tool("tmhmm", required=False) is None


def test_bad_configured_path_raises(bindir):
    with pytest.raises(ToolMissingError, match="does not exist"):
        resolve_tool("hmmsearch", "/nonexistent/hmmsearch")
