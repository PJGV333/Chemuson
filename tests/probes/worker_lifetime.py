"""Escenarios de destrucción de hilos; cada uno en su proceso (ver la prueba)."""

from __future__ import annotations

import faulthandler
import gc
import os
import sys
import threading
import time

from PyQt6 import sip
from PyQt6.QtCore import QEventLoop, QObject, QPointF, Qt, QThread, QTimer, pyqtSignal, pyqtSlot
from PyQt6.QtWidgets import QApplication

from chemuson.core.model import MolGraph
from chemuson.gui.controllers import MolecularAssistantController
from chemuson.gui.worker_threads import ownerless_threads
from chemuson.molecular_assistant import MolecularAssistantResult, MolecularAssistantStatus

entered, release = threading.Event(), threading.Event()


def _result() -> MolecularAssistantResult:
    return MolecularAssistantResult(
        status=MolecularAssistantStatus.PROVIDER_ERROR,
        provider_id="fake", model_id="fake", reason_code="provider_error",
    )


def _held(*_args) -> MolecularAssistantResult:
    entered.set()
    release.wait(10.0)
    return _result()


def _pump(predicate, timeout_s: float = 10.0) -> None:
    deadline = time.monotonic() + timeout_s
    while not predicate():
        assert time.monotonic() < deadline, "la condición no se cumplió"
        QApplication.processEvents()
        time.sleep(0.002)


def _start(controller) -> QThread:
    job = controller.start_job("Dibuja", base_url="http://127.0.0.1:1/v1", model="m")
    return controller._jobs[job][0]


def _linger(thread: QThread) -> None:
    """Alarga el tramo entre ``finished`` y el final real, que necesita el GIL."""
    thread.finished.connect(lambda: time.sleep(0.3), Qt.ConnectionType.DirectConnection)


def finishing_then_destroyed() -> None:
    controller = MolecularAssistantController(generator=lambda *_a: _result())
    done = []
    controller.job_finished.connect(lambda *_a: done.append(thread.wait(0)))
    thread = _start(controller)
    _linger(thread)
    _pump(lambda: done)
    assert done == [True], "se anunció el resultado con el hilo aún vivo"
    del thread, controller
    gc.collect()


def _destroy_while_running(how: str) -> None:
    owner = QObject()
    controller = MolecularAssistantController(owner, generator=_held)
    delivered = []
    controller.job_finished.connect(lambda *_a: delivered.append(1))
    thread = _start(controller)
    assert entered.wait(5.0)
    if how == "owner":
        sip.delete(owner)
    elif how == "controller":
        sip.delete(controller)
    else:
        # Un trabajo en curso mantiene vivo su controlador: no hay nada que recoger.
        stopped = threading.Event()
        thread.finished.connect(stopped.set)
        controller.setParent(None)
        del thread, controller
        gc.collect()
        assert not stopped.is_set()
        release.set()
        _pump(stopped.is_set)
        return
    assert ownerless_threads() == (thread,)
    release.set()
    _pump(lambda: not ownerless_threads())
    assert not delivered


def _held_analysis_window():
    from chemuson.gui.canvas import canvas_structure
    from chemuson.gui.main_window import ChemusonWindow

    class HeldAnalysis(QObject):
        finished = pyqtSignal(int, str, str)

        def __init__(self, job_id, *_args) -> None:
            super().__init__()
            self.job_id = job_id

        @pyqtSlot()
        def run(self) -> None:
            _held()
            self.finished.emit(self.job_id, "tardío", "")

    canvas_structure._CanvasAnalysisWorker = HeldAnalysis
    window = ChemusonWindow()
    window._properties_update_timer.stop()
    window._confirm_discard_changes = lambda _canvas: True
    window._apply_pending_portable_update_on_exit = lambda: True
    window._apply_pending_windows_update_on_exit = lambda: True
    window.show()
    graph = MolGraph()
    graph.add_atom("C", 0.0, 0.0)
    window.canvas._start_analysis_job(graph, None, "name", QPointF(0.0, 0.0))
    assert entered.wait(5.0)
    return window


def closing_a_tab_during_analysis() -> None:
    window = _held_analysis_window()
    canvas = window.canvas
    # ``deleteLater`` sólo se atiende dentro de un bucle de eventos real.
    QTimer.singleShot(0, lambda: window._close_canvas_tab(canvas))
    loop = QEventLoop()
    canvas.destroyed.connect(loop.quit)
    QTimer.singleShot(5000, loop.quit)
    loop.exec()
    assert sip.isdeleted(canvas) and len(ownerless_threads()) == 1
    # La ventana espera también a ese hilo antes de cerrarse.
    assert not window.close()
    release.set()
    _pump(lambda: not window.isVisible())
    assert not ownerless_threads()


def closing_the_window_while_a_thread_ends() -> None:
    window = _held_analysis_window()
    thread = window.findChild(QThread)
    signalled = threading.Event()
    thread.finished.connect(
        lambda: (signalled.set(), time.sleep(0.3)), Qt.ConnectionType.DirectConnection
    )
    release.set()
    _pump(signalled.is_set)
    assert window.close() or not window.isVisible()
    assert sip.isdeleted(thread) or thread.wait(0), "la ventana se cerró con el hilo vivo"
    sip.delete(window)


def repeated_jobs() -> None:
    for _ in range(60):
        controller = MolecularAssistantController(generator=lambda *_a: _result())
        done = []
        controller.job_finished.connect(lambda *_a: done.append(1))
        _start(controller)
        _pump(lambda: done)
        del controller
        gc.collect()


SCENARIOS = {
    "finishing_then_destroyed": finishing_then_destroyed,
    "owner_destroyed_while_running": lambda: _destroy_while_running("owner"),
    "controller_destroyed_while_running": lambda: _destroy_while_running("controller"),
    "controller_collected_while_running": lambda: _destroy_while_running("gc"),
    "closing_a_tab_during_analysis": closing_a_tab_during_analysis,
    "closing_the_window_while_a_thread_ends": closing_the_window_while_a_thread_ends,
    "repeated_jobs": repeated_jobs,
}


if __name__ == "__main__":
    # Un interbloqueo no puede ejecutar Python: el volcado lo hace otro hilo nativo.
    faulthandler.dump_traceback_later(25, exit=True)
    app = QApplication([])
    SCENARIOS[sys.argv[1]]()
    print("OK", flush=True)
    os._exit(0)
