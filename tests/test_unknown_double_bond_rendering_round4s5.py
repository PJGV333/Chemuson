"""Ronda 4, sección 4h: un doble enlace desconocido se dibuja como doble."""

from __future__ import annotations

import math

import pytest
from PyQt6.QtWidgets import QApplication

from chemuson.core.model import BondStereo, BondStyle
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands import MoveAtomsCommand

ANGLES = [0, 15, 30, 45, 60, 90, 120, 150, 180, 217]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _double(angle=0.0, *, length=40.0, order=2, style=BondStyle.WAVY, element="C"):
    """`(lienzo, enlace, item)` de un C–X=X–C girado `angle` grados."""
    canvas = ChemusonCanvas()
    turn = complex(math.cos(math.radians(angle)), math.sin(math.radians(angle)))
    ids = []
    for symbol, point in (("C", -20 + 34j), (element, 0), (element, length), ("C", length + 20 - 34j)):
        point = point * turn
        ids.append(canvas.model.add_atom(symbol, point.real, point.imag, is_explicit=symbol != "C").id)
    canvas.model.add_bond(ids[0], ids[1])
    stereo = BondStereo.EITHER if style == BondStyle.WAVY else BondStereo.NONE
    bond = canvas.model.add_bond(ids[1], ids[2], order=order, style=style, stereo=stereo)
    canvas.model.add_bond(ids[2], ids[3])
    canvas.rebuild_persistence_view()
    return canvas, bond, canvas.bond_items[bond.id]


def _strokes(item):
    """Segmentos rectos del trazo, o None si contiene curvas o más tramos."""
    path = item.path()
    points = [path.elementAt(i) for i in range(path.elementCount())]
    if len(points) != 4 or not (points[0].isMoveTo() and points[2].isMoveTo()):
        return None
    if not (points[1].isLineTo() and points[3].isLineTo()):
        return None
    return [(complex(points[i].x, points[i].y), complex(points[i + 1].x, points[i + 1].y)) for i in (0, 2)]


@pytest.mark.parametrize("angle", ANGLES)
def test_r4s5_unknown_double_bond_is_two_strokes_that_cross(angle) -> None:
    canvas, _bond, item = _double(angle)
    first, second = _strokes(item)
    # Se cruzan en su punto medio, que es el del enlace.
    assert abs(sum(first) / 2 - sum(second) / 2) < 1e-3
    offset = canvas.drawing_style.double_offset_px
    assert abs(first[0] - second[0]) == pytest.approx(offset, abs=1e-3)
    assert abs(first[1] - second[1]) == pytest.approx(offset, abs=1e-3)
    axis = complex(math.cos(math.radians(angle)), math.sin(math.radians(angle)))
    turns = [((end - start) / axis).imag for start, end in (first, second)]
    assert turns[0] * turns[1] < 0
    assert item.pen().widthF() == canvas.drawing_style.stroke_px


@pytest.mark.parametrize("length", [20.0, 25.0, 40.0, 70.0])
def test_r4s5_strokes_span_the_whole_bond(length) -> None:
    _canvas, _bond, item = _double(length=length)
    for start, end in _strokes(item):
        assert abs((end - start).real) == pytest.approx(length, abs=1.0)


def test_r4s5_other_bonds_keep_their_look() -> None:
    single = _double(order=1)[2]
    assert _strokes(single) is None and single.path().elementCount() > 4  # la onda
    plain = _strokes(_double(style=BondStyle.PLAIN)[2])
    directions = [(end - start).imag for start, end in plain]
    assert directions == pytest.approx([0.0, 0.0], abs=1e-6)  # paralelos


def test_r4s5_drawing_does_not_convert_the_bond() -> None:
    _canvas, bond, _item = _double()
    assert (bond.order, bond.style, bond.stereo) == (2, BondStyle.WAVY, BondStereo.EITHER)
    _canvas, plain, _item = _double(style=BondStyle.PLAIN)
    assert (plain.style, plain.stereo) == (BondStyle.PLAIN, BondStereo.NONE)


def test_r4s5_strokes_stop_before_explicit_labels() -> None:
    free = _strokes(_double()[2])[0]
    labelled = _strokes(_double(element="N")[2])[0]
    assert abs(labelled[1] - labelled[0]) < abs(free[1] - free[0]) - 8.0


def test_r4s5_strokes_follow_a_moved_vertex_and_undo() -> None:
    canvas, bond, item = _double()
    before = _strokes(item)
    atom = canvas.model.atoms[bond.a2_id]
    canvas.undo_stack.push(MoveAtomsCommand(
        canvas.model, canvas, {atom.id: (atom.x, atom.y)}, {atom.id: (atom.x, atom.y + 30.0)}
    ))
    first, second = _strokes(canvas.bond_items[bond.id])
    assert abs((first[1] + second[1]) / 2 - complex(atom.x, atom.y)) < 1.0
    canvas.undo_stack.undo()
    assert _strokes(canvas.bond_items[bond.id]) == before
