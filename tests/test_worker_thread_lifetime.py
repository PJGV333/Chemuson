"""Los hilos de trabajo no bloquean ni abortan la aplicación al destruirse.

Cada escenario usa su propio proceso: el fallo original es un interbloqueo o un
``abort`` de Qt, y ninguno puede comprobarse desde dentro.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    "scenario",
    [
        "finishing_then_destroyed",
        "owner_destroyed_while_running",
        "controller_destroyed_while_running",
        "controller_collected_while_running",
        "closing_a_tab_during_analysis",
        "closing_the_window_while_a_thread_ends",
        "destroying_a_window_with_every_worker_running",
        "leaving_the_application",
        "repeated_jobs",
    ],
)
def test_worker_threads_outlive_their_owner_safely(scenario, tmp_path) -> None:
    environment = dict(
        os.environ,
        QT_QPA_PLATFORM="offscreen",
        XDG_CONFIG_HOME=str(tmp_path),
        PYTHONPATH=str(ROOT / "src"),
    )
    process = subprocess.run(
        [sys.executable, str(ROOT / "tests/probes/worker_lifetime.py"), scenario],
        capture_output=True, text=True, timeout=60, env=environment, cwd=ROOT,
    )
    assert process.returncode == 0 and "OK" in process.stdout, process.stderr[-3000:]
