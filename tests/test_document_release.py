"""Un documento cerrado deja de ocupar memoria mientras la ventana sigue abierta."""

from __future__ import annotations

import gc
import itertools
import time
import weakref

import pytest
from PyQt6.QtCore import QEvent
from PyQt6.QtGui import QColor, QImage
from PyQt6.QtWidgets import QApplication

from chemuson.core.model import MolGraph
from chemuson.gui.main_window import ChemusonWindow


@pytest.fixture
def window(monkeypatch):
    window = ChemusonWindow()
    monkeypatch.setattr(window, "_confirm_discard_changes", lambda _canvas: True)
    yield window
    window.close()


def _chain(size: int) -> MolGraph:
    graph = MolGraph()
    ids = [graph.add_atom("C", 40.0 * i, 20.0 * (i % 2)).id for i in range(size)]
    for first, second in itertools.pairwise(ids):
        graph.add_bond(first, second)
    return graph


def _edit(window, canvas) -> None:
    canvas._insert_molgraph(_chain(6))
    for item in canvas.atom_items.values():
        item.setSelected(True)
    canvas.rotate_selection_degrees(15.0)
    canvas.copy_to_clipboard()
    canvas.paste_from_clipboard()
    canvas.undo_stack.undo()


def _paste_image(window, canvas) -> None:
    image = QImage(40, 40, QImage.Format.Format_ARGB32)
    image.fill(QColor("red"))
    QApplication.clipboard().setImage(image)
    canvas.paste_from_clipboard()


def _switch_tabs(window, canvas) -> None:
    window.tabs.setCurrentIndex(0)
    QApplication.processEvents()
    window.tabs.setCurrentWidget(canvas)


def _start_job(window, canvas) -> None:
    canvas._insert_molgraph(_chain(3))
    window._start_descriptor_job(canvas.model, [])


USES = {
    "vacío": lambda window, canvas: None,
    "editado": _edit,
    "grande": lambda window, canvas: canvas._insert_molgraph(_chain(60)),
    "con imagen": _paste_image,
    "cambiando de pestaña": _switch_tabs,
    "durante un cálculo": _start_job,
}


@pytest.mark.parametrize("use", USES)
def test_closed_documents_are_released(window, use) -> None:
    closed = []
    for _ in range(3):
        canvas = window._create_document_tab(make_current=True)
        USES[use](window, canvas)
        QApplication.processEvents()
        window._close_canvas_tab(canvas)
        closed.append(weakref.ref(canvas))
        del canvas
    deadline = time.monotonic() + 15.0
    while any(ref() is not None for ref in closed) and time.monotonic() < deadline:
        QApplication.processEvents()
        QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        gc.collect()  # Sólo para no esperar al recolector automático.
        time.sleep(0.01)
    assert [ref() for ref in closed] == [None, None, None]


def test_a_calculation_finishing_after_the_window_closed_is_ignored(monkeypatch) -> None:
    """Emitir desde un worker destruido lanzaba una excepción que abortaba el proceso."""
    from PyQt6 import sip

    from chemuson.chemio import rdkit_safe
    from chemuson.gui.background_workers import (
        _DescriptorWorker,
        _NameToStructureWorker,
    )

    descriptors = _DescriptorWorker(1, None)

    def slow(_graph, *, timeout_s):
        sip.delete(descriptors)
        return {"MolWt": 1.0}, None

    monkeypatch.setattr(rdkit_safe, "molecular_descriptors_isolated", slow)
    descriptors.run()

    names = _NameToStructureWorker(1, "")

    def failing(*_args, **_options):
        sip.delete(names)
        raise ValueError("sin resultado")

    monkeypatch.setattr("chemuson.name2structure.resolve_name_to_structure", failing)
    names.run()
