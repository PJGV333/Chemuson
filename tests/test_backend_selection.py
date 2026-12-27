"""Selección explícita del backend de cálculo, sin fallos ocultos."""

from __future__ import annotations

import importlib
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from chemuson.core import backend


@pytest.fixture(autouse=True)
def _restore(monkeypatch):
    monkeypatch.delenv("CHEMUSON_BACKEND_CHECK", raising=False)
    monkeypatch.setattr(backend, "_module", backend._UNRESOLVED)


def _install(monkeypatch, outcome) -> None:
    def load(name):
        assert name == backend.MODULE_NAME
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    monkeypatch.setattr(backend.importlib, "import_module", load)


MISSING = ModuleNotFoundError("No module named 'chemuson_native'", name="chemuson_native")


def test_automatic_mode_uses_python_when_the_extension_is_missing(monkeypatch, caplog) -> None:
    _install(monkeypatch, MISSING)
    with backend.using("auto"):
        assert backend.active() == "python"
        assert "no está instalada" in backend.diagnostics()["reason"]
    assert not caplog.records, "no tener la extensión es una situación normal"


@pytest.mark.parametrize("outcome", [
    MISSING, ImportError("símbolo no encontrado"), SimpleNamespace(API_VERSION=-1),
])
def test_rust_mode_fails_when_it_cannot_be_used(monkeypatch, outcome) -> None:
    _install(monkeypatch, outcome)
    with pytest.raises(backend.BackendError, match="CHEMUSON_BACKEND=rust"):
        with backend.using("rust"):
            pass


@pytest.mark.parametrize("outcome", [
    ImportError("símbolo no encontrado"), SimpleNamespace(API_VERSION=-1),
    ModuleNotFoundError("falta otro", name="otro"),
])
def test_a_broken_extension_is_reported(monkeypatch, caplog, outcome) -> None:
    _install(monkeypatch, outcome)
    with backend.using("auto"):
        assert backend.active() == "python"
    assert "Se usa el backend Python" in caplog.text


def test_python_mode_does_not_load_the_extension(monkeypatch) -> None:
    _install(monkeypatch, AssertionError("no debía cargarse"))
    with backend.using("python"):
        assert backend.active() == "python"


def test_unknown_mode() -> None:
    with pytest.raises(backend.BackendError, match="no es válido"):
        with backend.using("fortran"):
            pass


def test_errors_inside_rust_are_not_hidden(monkeypatch) -> None:
    _install(monkeypatch, SimpleNamespace(API_VERSION=backend.API_VERSION))

    def broken(_module):
        raise ValueError("fallo nativo")

    with backend.using("auto"):
        with pytest.raises(ValueError, match="fallo nativo"):
            backend.compute("prueba", broken, lambda: "resultado de Python")


def test_checking_mode_detects_a_difference(monkeypatch) -> None:
    _install(monkeypatch, SimpleNamespace(API_VERSION=backend.API_VERSION))
    monkeypatch.setenv("CHEMUSON_BACKEND_CHECK", "1")
    with backend.using("rust"):
        assert backend.compute("igual", lambda _m: 1, lambda: 1) == 1
        with pytest.raises(backend.BackendMismatch, match="distinto"):
            backend.compute("distinto", lambda _m: 1, lambda: 2)


def test_importing_the_application_does_not_load_the_extension() -> None:
    code = (
        "import json, sys, chemuson.core.backend, chemuson.core.model\n"
        "print(json.dumps('chemuson_native' in sys.modules))"
    )
    source = str(Path(__file__).resolve().parents[1] / "src")
    path = os.pathsep.join([source, os.environ.get("PYTHONPATH", "")])
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                            timeout=60, env={**os.environ, "PYTHONPATH": path})
    assert json.loads(result.stdout) is False, result.stderr


def test_the_installed_extension_matches_this_code() -> None:
    try:
        module = importlib.import_module(backend.MODULE_NAME)
    except ModuleNotFoundError:
        pytest.skip("la extensión Rust no está instalada")
    assert module.API_VERSION == backend.API_VERSION
