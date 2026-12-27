"""Vida de los ``QThread`` de trabajo respecto a su propietario Qt.

``QThread.finished`` se emite *antes* de que el hilo termine: después aún destruye
sus objetos con ``deleteLater()`` y, si son de Python, necesita el GIL. En ese tramo
``isRunning()`` ya es falso. Si el hilo principal destruye entonces el ``QThread``
desde Python, espera con el GIL tomado y ambos se bloquean para siempre. Si el hilo
sigue trabajando, Qt aborta el proceso.
"""

from __future__ import annotations

from PyQt6 import sip
from PyQt6.QtCore import QObject, QThread

_live_threads: set[QThread] = set()


def retain_until_stopped(thread: QThread, owner: QObject | None) -> None:
    """Impide destruir ``thread`` antes de que haya terminado por completo.

    Debe llamarse antes de conectar otros receptores a ``thread.finished``: así
    encuentran el hilo ya terminado. Si ``owner`` se destruye antes, el hilo queda
    sin propietario y se libera solo al acabar su trabajo; igual si no hay ``owner``.
    """
    _live_threads.add(thread)

    def detach(*_args) -> None:
        if thread in _live_threads and not sip.isdeleted(thread):
            thread.setParent(None)
            thread.requestInterruption()

    def release() -> None:
        # Sólo falta que el hilo destruya sus objetos; ``wait`` cede el GIL.
        thread.wait()
        _live_threads.discard(thread)
        if owner is not None and not sip.isdeleted(owner):
            owner.destroyed.disconnect(detach)

    if owner is not None:
        owner.destroyed.connect(detach)
    thread.finished.connect(release)


def ownerless_threads() -> tuple[QThread, ...]:
    """Hilos activos cuyo propietario ya se destruyó."""
    return tuple(
        thread
        for thread in _live_threads
        if not sip.isdeleted(thread) and thread.parent() is None
    )
