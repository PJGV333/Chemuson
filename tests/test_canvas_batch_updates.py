"""Las operaciones sobre muchos elementos dan el mismo dibujo que hechas uno a uno."""

from __future__ import annotations

import random
import re

import pytest
from PyQt6.QtGui import QColor, QImage
from PyQt6.QtWidgets import QApplication

from chemuson.chemio.rdkit_safe import smiles_to_molgraph_isolated
from chemuson.core import backend
from chemuson.gui.canvas import ChemusonCanvas

MOLECULES = {
    "péptido": "NCC(=O)N[C@@H](CO)C(=O)N[C@@H](CC(N)=O)C(=O)O",
    "guanosina": "Nc1nc2c(ncn2[C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1",
    "esomeprazol": "COc1ccc2[nH]c(nc2c1)[S@](=O)Cc1ncc(C)c(OC)c1C",
    "hidracina": "NNC(=O)NNC(N)=NN",
}


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _canvas(smiles: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    graph, _notice = smiles_to_molgraph_isolated(smiles, timeout_s=20.0)
    canvas._insert_molgraph(graph, select_inserted=True)
    return canvas


def _transform(canvas: ChemusonCanvas) -> list[bytes]:
    drawings = []
    index = canvas.undo_stack.index()
    for step in (15.0, 97.3, -60.0, "reflejar", 200.0, "deshacer", "rehacer"):
        if step == "reflejar":
            canvas.flip_selection_horizontal()
        elif step == "deshacer":
            canvas.undo_stack.setIndex(index)
        elif step == "rehacer":
            canvas.undo_stack.setIndex(canvas.undo_stack.count())
        else:
            canvas.rotate_selection_degrees(step)
        drawings.append(canvas._render_scene_svg())
    return drawings


@pytest.mark.parametrize("name", MOLECULES)
def test_moving_refreshes_each_label_once_with_the_same_drawing(monkeypatch, name) -> None:
    grouped = _transform(_canvas(MOLECULES[name]))
    monkeypatch.setattr(
        ChemusonCanvas, "_request_atom_label",
        lambda self, atom_id: self._refresh_atom_label(atom_id),
    )
    assert _transform(_canvas(MOLECULES[name])) == grouped


def test_ring_marks_are_complete_after_an_insertion() -> None:
    canvas = _canvas(MOLECULES["guanosina"])
    pairs = canvas._compute_ring_bond_pairs()
    assert len(pairs) == 15
    for bond in canvas.model.bonds.values():
        expected = frozenset({bond.a1_id, bond.a2_id}) in pairs
        assert canvas.bond_items[bond.id]._bond_in_ring is expected
    assert not canvas._ring_refresh_pending


def test_undoing_a_deletion_restores_the_exact_atom_fields() -> None:
    canvas = _canvas(MOLECULES["péptido"])
    atom = canvas.model.atoms[min(canvas.model.atoms)]
    atom.implicit_h, atom.has_valence_error = 7, True  # No es lo que daría validar.
    canvas.delete_selection()
    assert not canvas.model.atoms
    canvas.undo_stack.undo()
    restored = canvas.model.atoms[atom.id]
    assert (restored.implicit_h, restored.has_valence_error) == (7, True)


def test_pasting_announces_the_selection_once() -> None:
    canvas = _canvas(MOLECULES["péptido"])
    announced = []
    canvas.selection_changed.connect(lambda atoms, *_rest: announced.append(atoms))
    atoms = len(canvas.model.atoms)
    canvas.duplicate_selection()
    assert len(canvas.model.atoms) == 2 * atoms
    assert announced == [atoms]
    assert len(canvas.state.selected_atoms) == atoms
    # Después de la operación, cada cambio vuelve a comunicarse.
    canvas.scene.clearSelection()
    assert announced[-1] == 0


def test_svg_labels_and_size_match_the_screen() -> None:
    canvas = _canvas(MOLECULES["guanosina"])
    svg = canvas._render_scene_svg().decode("utf-8")
    dpi = canvas.logicalDpiX()
    points = {item.label.font().pointSizeF() for item in canvas.atom_items.values()}
    sizes = {float(size) for size in re.findall(r'font-size="([\d.]+)"', svg)}
    for size in points:
        assert any(abs(size * dpi / 72.0 - written) < 0.01 for written in sizes), sizes
    millimeters, pixels = re.search(r'width="([\d.]+)mm".*?viewBox="0 0 (\d+)', svg, re.S).groups()
    assert float(millimeters) == pytest.approx(float(pixels) * 25.4 / dpi, rel=1e-3)


@pytest.mark.parametrize("mode", ["python", "rust"])
@pytest.mark.parametrize("image_format", [
    QImage.Format.Format_RGB32, QImage.Format.Format_ARGB32,
    QImage.Format.Format_ARGB32_Premultiplied, QImage.Format.Format_RGB888,
])
def test_png_keeps_every_pixel_and_the_resolution(mode, image_format) -> None:
    generator = random.Random(7)
    image = QImage(37, 23, image_format)  # Ancho impar: filas con relleno.
    for y in range(image.height()):
        for x in range(image.width()):
            image.setPixelColor(x, y, QColor(*(generator.randrange(256) for _ in range(4))))
    image.setDotsPerMeterX(11811)
    image.setDotsPerMeterY(11811)
    try:
        with backend.using(mode):
            data = ChemusonCanvas._encode_qimage_png(image)
    except backend.BackendError:
        pytest.skip("la extensión Rust no está instalada")
    decoded = QImage.fromData(data, "PNG")
    comparable = QImage.Format.Format_RGBA8888
    assert decoded.convertToFormat(comparable) == image.convertToFormat(comparable)
    assert (decoded.dotsPerMeterX(), decoded.dotsPerMeterY()) == (11811, 11811)
    assert decoded.hasAlphaChannel() == image.hasAlphaChannel()
