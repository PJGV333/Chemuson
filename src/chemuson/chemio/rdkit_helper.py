"""Proceso auxiliar de RDKit reutilizable entre peticiones breves.

Arrancar Python e importar RDKit cuesta unos 80 ms; la petición, uno o dos. Este
módulo mantiene un solo proceso con el mismo worker aislado, una petición por
línea. Un fallo nativo sigue sin afectar a la aplicación: se devuelve el mismo
error que con un proceso por petición y el siguiente uso arranca otro.

- Termina tras `IDLE_SECONDS` sin uso, al salir o si desaparece el proceso padre.
- Atiende las peticiones de una en una; si está ocupado, quien llama usa el
  proceso de un solo uso y no espera.
- `CHEMUSON_RDKIT_HELPER=0` lo desactiva.
"""

from __future__ import annotations

import atexit
import json
import os
import queue
import subprocess
import sys
import tempfile
import threading
from pathlib import Path
from typing import Any

IDLE_SECONDS = 60.0
MAX_REQUESTS = 2000  # Renueva el proceso para acotar su memoria.

# Peticiones breves. El cálculo 3D conserva su propio proceso.
MODES = frozenset({
    "text", "to_molblock", "smiles_depict_candidates", "graph_to_molblock",
    "graph_stereo_extract", "graph_to_smiles", "validate_smiles", "graph_to_inchi",
    "cml_stereo", "cml_stereo_read", "compare_stereo", "graph_descriptors",
    "graph_clean2d", "graph", "advanced_graph",
})


class _Helper:
    def __init__(self, command: list[str], environment: dict[str, str]) -> None:
        self.command = command
        self.stderr = tempfile.TemporaryFile()
        self.process = subprocess.Popen(
            command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.stderr,
            env=environment, text=True, encoding="utf-8",
        )
        self.answers: queue.Queue[str] = queue.Queue()
        self.requests = 0
        threading.Thread(target=self._read, daemon=True, name="rdkit-helper").start()

    def _read(self) -> None:
        try:
            for line in self.process.stdout:
                self.answers.put(line)
        except (OSError, ValueError):
            pass
        self.answers.put("")  # Fin: el proceso terminó.

    def close(self, *, kill: bool = False) -> None:
        try:
            self.process.stdin.close()
        except OSError:
            pass
        try:
            if kill:
                self.process.kill()
            self.process.wait(timeout=1.0)
        except subprocess.TimeoutExpired:
            self.process.kill()
            self.process.wait()
        self.stderr.close()

    def error_output(self) -> str:
        self.stderr.seek(0)
        return self.stderr.read().decode("utf-8", errors="replace")[-4000:].strip()


_lock = threading.Lock()
_helper: _Helper | None = None
_idle_timer: threading.Timer | None = None


def _command() -> tuple[list[str], dict[str, str]]:
    environment = os.environ.copy()
    if getattr(sys, "frozen", False):
        environment["CHEMUSON_INTERNAL_RDKIT_WORKER"] = "1"
        return [sys.executable, "--chemuson-internal-rdkit-worker", "--serve"], environment
    return [sys.executable, str(Path(__file__).with_name("_rdkit_worker.py")), "--serve"], environment


def is_enabled(mode: str) -> bool:
    if os.environ.get("CHEMUSON_RDKIT_HELPER", "1").strip() == "0" or mode not in MODES:
        return False
    # Un ejecutable de Windows sin consola no garantiza stdin y stdout.
    return not (getattr(sys, "frozen", False) and os.name == "nt")


def request(payload: dict[str, Any], timeout_s: float) -> dict[str, Any] | None:
    """Envía la petición. `None` si hay que usar el proceso de un solo uso."""
    if not is_enabled(str(payload.get("mode", "graph") or "graph")):
        return None
    if not _lock.acquire(blocking=False):
        return None
    try:
        return _request(payload, timeout_s)
    finally:
        _lock.release()


def _request(payload: dict[str, Any], timeout_s: float) -> dict[str, Any] | None:
    global _helper
    _cancel_idle_timer()
    line = json.dumps(payload) + "\n"
    command, environment = _command()
    if _helper is not None and (
        _helper.command != command
        or _helper.process.poll() is not None
        or _helper.requests >= MAX_REQUESTS
    ):
        _discard()
    try:
        if _helper is None:
            _helper = _Helper(command, environment)
        _helper.requests += 1
        _helper.process.stdin.write(line)
        _helper.process.stdin.flush()
    except OSError:
        _discard(kill=True)
        return None
    try:
        answer = _helper.answers.get(timeout=timeout_s)
    except queue.Empty:
        _discard(kill=True)
        return {"ok": False, "error": "timeout"}
    if not answer:
        return _crashed()
    _start_idle_timer()
    try:
        return json.loads(answer)
    except ValueError:
        _discard(kill=True)
        return {"ok": False, "error": "invalid_worker_json", "stdout": answer.strip()[-4000:]}


def _crashed() -> dict[str, Any]:
    code = _helper.process.wait()
    response = {
        "ok": False,
        "error": f"worker_exit_signal:{-code}" if code < 0 else f"worker_exit_code:{code}",
        "returncode": code,
        "stdout": "",
        "stderr": _helper.error_output(),
    }
    _discard()
    return response


def _discard(*, kill: bool = False) -> None:
    global _helper
    if _helper is not None:
        helper, _helper = _helper, None
        helper.close(kill=kill)


def _cancel_idle_timer() -> None:
    global _idle_timer
    if _idle_timer is not None:
        _idle_timer.cancel()
        _idle_timer = None


def _start_idle_timer() -> None:
    global _idle_timer
    _idle_timer = threading.Timer(IDLE_SECONDS, _close_if_idle, args=(_helper, _helper.requests))
    _idle_timer.daemon = True
    _idle_timer.start()


def _close_if_idle(helper: _Helper, requests: int) -> None:
    with _lock:
        if _helper is helper and helper.requests == requests:
            _discard()


def helper_pid() -> int | None:
    """Identificador del proceso auxiliar en marcha, para diagnóstico."""
    helper = _helper
    return helper.process.pid if helper is not None and helper.process.poll() is None else None


def shutdown() -> None:
    """Termina el proceso auxiliar; el siguiente uso arrancaría otro."""
    _cancel_idle_timer()
    with _lock:
        _discard()


atexit.register(shutdown)
