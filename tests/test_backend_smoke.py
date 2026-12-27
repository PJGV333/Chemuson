"""Diagnóstico del backend, instalado o empaquetado."""

from __future__ import annotations

import json
import sys

import pytest

import chemuson.__main__ as entry
from chemuson.clean2d import backend_smoke
from chemuson.core import backend


@pytest.mark.parametrize("mode", ["python", "auto"])
def test_report_compares_with_the_reference(mode) -> None:
    with backend.using(mode):
        report = backend_smoke.run_smoke()
        assert report["backend"]["active"] == backend.active()
    assert report["ok"], report
    assert sum(report["results"]["ring_edges"]) == 11


def test_command_line_writes_the_report(monkeypatch, tmp_path) -> None:
    path = tmp_path / "diagnóstico.json"
    monkeypatch.setattr(sys, "argv", ["chemuson", "--backend-diagnostics", str(path)])
    assert entry.main() == 0
    assert json.loads(path.read_text(encoding="utf-8"))["ok"] is True


def test_missing_required_extension_is_a_failure(monkeypatch, tmp_path) -> None:
    path = tmp_path / "diagnóstico.json"
    monkeypatch.setattr(sys, "argv", ["chemuson", "--backend-diagnostics", str(path)])
    monkeypatch.setattr(backend, "_load", lambda: (None, "la extensión no está instalada"))
    with backend.using("python"):
        pass  # Olvida el módulo resuelto.
    monkeypatch.setenv("CHEMUSON_BACKEND", "rust")
    assert entry.main() == 1
    assert "no está instalada" in json.loads(path.read_text(encoding="utf-8"))["error"]
