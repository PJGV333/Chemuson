"""Copiar una selección ofrece lo mismo que copiar el documento entero."""

from __future__ import annotations

import math

import pytest
from PyQt6.QtCore import QMimeData
from PyQt6.QtGui import QImage
from PyQt6.QtWidgets import QApplication

from chemuson.core.model import MolGraph
from chemuson.gui.canvas import ChemusonCanvas, canvas_selection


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


def test_a_failed_smiles_does_not_discard_the_molfile(monkeypatch) -> None:
    from chemuson.gui import canvas as canvas_api

    def failing(_graph):
        raise ValueError("sin SMILES")

    monkeypatch.setattr(canvas_api, "molgraph_to_smiles", failing)
    canvas = _canvas(1)
    _select_all(canvas)
    canvas.copy_to_clipboard()
    mime = QApplication.clipboard().mimeData()
    assert b"V2000" in bytes(mime.data("chemical/x-mdl-molfile"))
    assert mime.hasFormat("image/png") and mime.hasFormat("image/svg+xml")


def test_a_failed_molfile_does_not_discard_the_smiles(monkeypatch) -> None:
    from chemuson.gui import canvas as canvas_api

    def failing(_graph):
        raise ValueError("sin MOL")

    monkeypatch.setattr(canvas_api, "molgraph_to_molfile", failing)
    canvas = _canvas(1)
    _select_all(canvas)
    canvas.copy_to_clipboard()
    mime = QApplication.clipboard().mimeData()
    assert not mime.hasFormat("chemical/x-mdl-molfile")
    assert 'alt="' in mime.html() and 'alt=""' not in mime.html()


def test_pasted_structure_in_a_new_tab_can_be_dragged_by_a_bond() -> None:
    from PyQt6.QtCore import QPointF, Qt
    from PyQt6.QtTest import QTest

    from chemuson.gui.main_window import ChemusonWindow

    window = ChemusonWindow()
    window.resize(1200, 800)
    window.show()
    source = window.canvas
    for x in range(4):
        source.model.add_atom("C", 300.0 + 40.0 * x, 300.0)
    ids = list(source.model.atoms)
    for first, second in zip(ids[:-1], ids[1:]):
        source.model.add_bond(first, second)
    for atom_id in ids:
        source.add_atom_item(source.model.atoms[atom_id])
    for bond in source.model.bonds.values():
        source.add_bond_item(bond)
    _select_all(source)
    window._on_copy()
    window._on_file_new()
    target = window.canvas
    window._on_paste()
    assert target is not source and target.current_tool == "tool_select"
    before = {key: (atom.x, atom.y) for key, atom in target.model.atoms.items()}
    bond = next(iter(target.model.bonds.values()))
    first, second = target.model.atoms[bond.a1_id], target.model.atoms[bond.a2_id]
    start = target.mapFromScene(QPointF((first.x + second.x) / 2, (first.y + second.y) / 2))
    viewport = target.viewport()
    QTest.mousePress(viewport, Qt.MouseButton.LeftButton, pos=start)
    for step in range(1, 9):
        moved = start + type(start)(5 * step, 5 * step)
        QTest.mouseMove(viewport, moved)
        target.mouseMoveEvent(_move_event(viewport, moved))
    QTest.mouseRelease(viewport, Qt.MouseButton.LeftButton, pos=moved)
    after = {key: (atom.x, atom.y) for key, atom in target.model.atoms.items()}
    shifts = {(round(after[k][0] - before[k][0], 3), round(after[k][1] - before[k][1], 3)) for k in before}
    assert len(shifts) == 1 and shifts != {(0.0, 0.0)}
    window._confirm_discard_changes = lambda _canvas: True
    window.close()


def _move_event(viewport, position):
    from PyQt6.QtCore import QEvent, QPointF, Qt
    from PyQt6.QtGui import QMouseEvent

    local = QPointF(position)
    return QMouseEvent(
        QEvent.Type.MouseMove, local, QPointF(viewport.mapToGlobal(position)),
        Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
    )
