"""Selección del backend de cálculo: Python de referencia o extensión Rust.

`CHEMUSON_BACKEND`:

- `auto` (por defecto): Rust si la extensión está instalada y es compatible.
- `python`: siempre la referencia.
- `rust`: exige la extensión; si no puede usarse, falla y lo explica.

Un error producido *dentro* de Rust se propaga: nunca se repite el cálculo en
Python para taparlo. `CHEMUSON_BACKEND_CHECK=1` ejecuta las dos versiones en cada
llamada y falla si no coinciden; sirve para desarrollo y pruebas.
"""

from __future__ import annotations

import importlib
import logging
import os
from collections.abc import Callable
from contextlib import contextmanager
from typing import Any

MODULE_NAME = "chemuson_native"
API_VERSION = 1
MODES = ("auto", "python", "rust")

_log = logging.getLogger(__name__)


class BackendError(RuntimeError):
    """El backend pedido no puede usarse."""


class BackendMismatch(AssertionError):
    """Rust y Python han dado resultados distintos."""


_UNRESOLVED = object()
_module: Any = _UNRESOLVED
_reason = ""


def requested_mode() -> str:
    mode = os.environ.get("CHEMUSON_BACKEND", "auto").strip().lower() or "auto"
    if mode not in MODES:
        raise BackendError(f"CHEMUSON_BACKEND={mode!r} no es válido: use {', '.join(MODES)}.")
    return mode


def _load() -> tuple[Any, str]:
    """Extensión utilizable, o `None` y el motivo."""
    try:
        module = importlib.import_module(MODULE_NAME)
    except ModuleNotFoundError as error:
        if error.name != MODULE_NAME:
            return None, f"la extensión no se puede cargar: {error}"
        return None, "la extensión no está instalada"
    except ImportError as error:
        return None, f"la extensión no se puede cargar: {error}"
    version = getattr(module, "API_VERSION", None)
    if version != API_VERSION:
        return None, f"la extensión usa la interfaz {version} y se necesita la {API_VERSION}"
    return module, ""


def _resolve() -> Any:
    global _module, _reason
    mode = requested_mode()
    if mode == "python":
        module, reason = None, "elegido con CHEMUSON_BACKEND"
    else:
        module, reason = _load()
        if module is None and mode == "rust":
            raise BackendError(f"CHEMUSON_BACKEND=rust, pero {reason}.")
        if module is None and "no está instalada" not in reason:
            _log.warning("Se usa el backend Python: %s.", reason)
    _module, _reason = module, reason
    return module


def native() -> Any:
    """Módulo Rust en uso, o `None` si corresponde la referencia Python."""
    return _resolve() if _module is _UNRESOLVED else _module


def active() -> str:
    return "python" if native() is None else "rust"


def diagnostics() -> dict[str, Any]:
    """Qué se ha pedido, qué se usa y por qué."""
    module = native()
    return {
        "requested": requested_mode(),
        "active": active(),
        "reason": _reason,
        "native_version": getattr(module, "__version__", None),
        "native_profile": getattr(module, "BUILD_PROFILE", None),
        "api_version": API_VERSION,
        "checking": is_checking(),
    }


def is_checking() -> bool:
    return os.environ.get("CHEMUSON_BACKEND_CHECK", "").strip() == "1"


def compute(
    name: str,
    native_call: Callable[[Any], Any],
    python_call: Callable[[], Any],
    same: Callable[[Any, Any], bool] | None = None,
) -> Any:
    """Calcula con el backend activo; en modo de comprobación, con los dos."""
    module = native()
    if module is None:
        return python_call()
    result = native_call(module)
    if is_checking():
        reference = python_call()
        if not (same(result, reference) if same else result == reference):
            raise BackendMismatch(f"{name}: Rust da {result!r} y Python {reference!r}")
    return result


@contextmanager
def using(mode: str):
    """Cambia de backend dentro de un bloque. Para pruebas y mediciones."""
    global _module
    previous = os.environ.get("CHEMUSON_BACKEND")
    os.environ["CHEMUSON_BACKEND"] = mode
    _module = _UNRESOLVED
    try:
        yield native()
    finally:
        if previous is None:
            os.environ.pop("CHEMUSON_BACKEND", None)
        else:
            os.environ["CHEMUSON_BACKEND"] = previous
        _module = _UNRESOLVED


if __name__ == "__main__":
    import json

    print(json.dumps(diagnostics(), ensure_ascii=False, indent=2))
