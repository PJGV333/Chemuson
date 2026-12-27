"""Copiar una selección ofrece lo mismo que copiar el documento entero."""

from __future__ import annotations

import math

import pytest
from PyQt6.QtCore import QMimeData
from PyQt6.QtGui import QImage
from PyQt6.QtWidgets import QApplication

from chemuson.core.model import MolGraph
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.canvas import canvas_selection


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _rings(count: int) -> MolGraph:
    """`count` hexágonos enlazados: 24 átomos con cuatro, como un esteroide."""
    graph = MolGraph()
    previous = None
    for ring in range(count):
        ids = [
            graph.add_atom("C", 130.0 * ring + 40.0 * math.cos(math.radians(60 * k)),
                           40.0 * math.sin(math.radians(60 * k))).id
            for k in range(6)
        ]
        for first, second in zip(ids, ids[1:] + ids[:1]):
            graph.add_bond(first, second)
        if previous is not None:
            graph.add_bond(previous, ids[3])
        previous = ids[0]
    return graph


def _canvas(count: int) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(_rings(count))
    canvas.scene.clearSelection()
    canvas._sync_selection_from_scene()
    return canvas


def _select_all(canvas) -> None:
    for item in [*canvas.atom_items.values(), *canvas.bond_items.values()]:
        item.setSelected(True)
    canvas._sync_selection_from_scene()


def _copied() -> dict:
    mime = QApplication.clipboard().mimeData()
    return {name: bytes(mime.data(name)) for name in mime.formats()}


@pytest.mark.parametrize("rings", [1, 4])
def test_selection_and_document_copies_are_equivalent(rings) -> None:
    canvas = _canvas(rings)
    canvas.copy_to_clipboard()
    document = _copied()
    _select_all(canvas)
    canvas.copy_to_clipboard()
    selection = _copied()

    assert set(selection) - set(document) == {"application/x-chemuson-selection"}
    assert set(document) <= set(selection)
    # El encuadre de una selección deja algo más de margen: cambia el origen, no el trazo.
    for tag in (b"<path", b"<polyline", b"<text"):
        assert selection["image/svg+xml"].count(tag) == document["image/svg+xml"].count(tag)
    first, second = (QImage.fromData(copy["image/png"]) for copy in (selection, document))
    assert abs(first.width() - second.width()) <= 2
    assert abs(first.height() - second.height()) <= 2
    # Los títulos MOL llevan la hora; el resto debe coincidir.
    assert selection["chemical/x-mdl-molfile"].splitlines()[3:] == (
        document["chemical/x-mdl-molfile"].splitlines()[3:])
    assert b"<path" in selection["image/svg+xml"] and b"<image" not in selection["image/svg+xml"]


def test_an_enormous_selection_reduces_the_image_and_keeps_the_vectors(monkeypatch) -> None:
    monkeypatch.setattr(canvas_selection, "CLIPBOARD_MAX_IMAGE_PIXELS", 60_000)
    canvas = _canvas(4)
    _select_all(canvas)
    canvas.copy_to_clipboard()
    copied = _copied()
    image = QImage.fromData(copied["image/png"])
    assert 0 < image.width() * image.height() <= 61_000
    assert {"image/svg+xml", "chemical/x-mdl-molfile"} <= set(copied)


def test_duplicating_leaves_the_clipboard_alone() -> None:
    canvas = _canvas(1)
    mine = QMimeData()
    mine.setText("texto del usuario")
    QApplication.clipboard().setMimeData(mine)
    _select_all(canvas)
    canvas.duplicate_selection()
    assert QApplication.clipboard().text() == "texto del usuario"
    assert len(canvas.model.atoms) == 12
    assert len(canvas.state.selected_atoms) == 6
    canvas.undo_stack.undo()
    assert len(canvas.model.atoms) == 6


def test_duplicate_matches_copy_and_paste() -> None:
    results = []
    for duplicate in (True, False):
        canvas = _canvas(4)
        _select_all(canvas)
        if duplicate:
            canvas.duplicate_selection()
        else:
            canvas.copy_to_clipboard()
            canvas.paste_from_clipboard()
        results.append((
            [(a.id, a.element, a.x, a.y) for a in canvas.model.atoms.values()],
            [(b.id, b.a1_id, b.a2_id, b.order) for b in canvas.model.bonds.values()],
        ))
    assert results[0] == results[1]
