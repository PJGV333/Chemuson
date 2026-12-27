"""El auxiliar persistente de RDKit equivale al proceso de un solo uso."""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from chemuson.chemio import rdkit_helper, rdkit_safe  # noqa: E402

posix_only = pytest.mark.skipif(os.name == "nt", reason="usa señales POSIX")
LACTIC = "C[C@@H](C(=O)O)O"


@pytest.fixture(autouse=True)
def _fresh_helper(monkeypatch):
    monkeypatch.delenv("CHEMUSON_RDKIT_HELPER", raising=False)
    rdkit_helper.shutdown()
    yield
    rdkit_helper.shutdown()


def _lactic():
    graph, error = rdkit_safe.smiles_to_molgraph_isolated(LACTIC)
    assert error is None
    return graph


def _wait(condition, seconds: float = 10.0) -> bool:
    deadline = time.monotonic() + seconds
    while not condition() and time.monotonic() < deadline:
        time.sleep(0.02)
    return condition()


@pytest.mark.parametrize("smiles", [
    LACTIC, "F/C=C/F", "FC=CF", "[2H]/C=C/F", "CC[P@](C)c1ccccc1", "[Na+].[Cl-]", "no es SMILES",
])
def test_same_answers_as_one_process_per_request(monkeypatch, smiles) -> None:
    def answers():
        graph, error = rdkit_safe.smiles_to_molgraph_isolated(smiles)
        if graph is None:
            return error
        return (
            rdkit_safe.molgraph_to_molblock_isolated(graph),
            rdkit_safe.molgraph_to_smiles_isolated(graph),
            rdkit_safe.molgraph_to_inchi_isolated(graph),
            rdkit_safe.drawing_stereo_metadata_isolated(graph),
            rdkit_safe.molecular_descriptors_isolated(graph),
            rdkit_safe.clean2d_isolated(graph),
        )

    first = answers()
    assert rdkit_helper.helper_pid() is not None
    assert answers() == first, "la respuesta depende de las peticiones anteriores"
    monkeypatch.setenv("CHEMUSON_RDKIT_HELPER", "0")
    rdkit_safe._smiles_validation_error.cache_clear()
    assert answers() == first


def test_one_process_serves_consecutive_requests() -> None:
    graph = _lactic()
    pid = rdkit_helper.helper_pid()
    for _ in range(5):
        assert rdkit_safe.molgraph_to_smiles_isolated(graph)[1] is None
    assert rdkit_helper.helper_pid() == pid


@posix_only
def test_a_native_crash_is_reported_and_the_next_request_works() -> None:
    graph = _lactic()
    pid = rdkit_helper.helper_pid()
    os.kill(pid, signal.SIGSTOP)
    threading.Timer(0.3, os.kill, args=(pid, signal.SIGKILL)).start()
    assert rdkit_safe.molgraph_to_smiles_isolated(graph) == (None, "worker_exit_signal:9")
    assert rdkit_safe.molgraph_to_smiles_isolated(graph)[1] is None
    assert rdkit_helper.helper_pid() != pid


@posix_only
def test_a_timeout_kills_the_process_and_the_next_request_works() -> None:
    graph = _lactic()
    pid = rdkit_helper.helper_pid()
    os.kill(pid, signal.SIGSTOP)
    assert rdkit_safe.molgraph_to_smiles_isolated(graph, timeout_s=1.0) == (None, "timeout")
    with pytest.raises(ProcessLookupError):
        os.kill(pid, 0)
    assert rdkit_safe.molgraph_to_smiles_isolated(graph)[1] is None


def test_a_busy_helper_does_not_make_others_wait() -> None:
    graph = _lactic()
    with rdkit_helper._lock:
        assert rdkit_safe.molgraph_to_smiles_isolated(graph)[1] is None


def test_an_idle_helper_ends(monkeypatch) -> None:
    monkeypatch.setattr(rdkit_helper, "IDLE_SECONDS", 0.1)
    _lactic()
    assert _wait(lambda: rdkit_helper.helper_pid() is None)


def test_the_process_is_renewed_after_many_requests(monkeypatch) -> None:
    monkeypatch.setattr(rdkit_helper, "MAX_REQUESTS", 2)
    graph = _lactic()
    pid = rdkit_helper.helper_pid()
    for _ in range(2):
        assert rdkit_safe.molgraph_to_smiles_isolated(graph)[1] is None
    assert rdkit_helper.helper_pid() != pid


def test_long_calculations_keep_their_own_process() -> None:
    assert not rdkit_helper.is_enabled("graph_conformer3d")
    assert not rdkit_helper.is_enabled("graph_optimize3d_stream")


@posix_only
@pytest.mark.parametrize("ending", ["", "import os, signal; os.kill(os.getpid(), signal.SIGKILL)"])
def test_no_orphan_survives_the_application(ending) -> None:
    code = (
        "from chemuson.chemio import rdkit_helper, rdkit_safe\n"
        "rdkit_safe.smiles_to_molgraph_isolated('CC')\n"
        "print(rdkit_helper.helper_pid(), flush=True)\n" + ending
    )
    source = str(Path(__file__).resolve().parents[1] / "src")
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
        env={**os.environ, "PYTHONPATH": source},
    )
    pid = int(result.stdout)

    def gone() -> bool:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return True
        return False

    assert _wait(gone)
