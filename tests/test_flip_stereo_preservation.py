"""Regresiones del Punto 4 (OpenSpec fix-stereo-consistency-followup).

«Giro 180°» horizontal/vertical como giro real fuera del plano: refleja
coordenadas e intercambia WEDGE↔HASHED y UP↔DOWN (WAVY/EITHER sin cambio),
conserva R/S y E/Z, dos giros iguales restauran el original, coordenadas y
enlaces son una sola acción de undo, y la selección parcial que cruza un
enlace con cuña se impide con aviso.
"""

from __future__ import annotations

import pytest

from chemuson.chemio import stereo_sync
from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.core.model import BondStereo, BondStyle
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.transform_commands import FlipSelectionCommand

DICLOROBUTANO_SS = "C[C@H](Cl)[C@H](C)Cl"
TRANS_2_BUTENO = "C/C=C/C"


def _canvas_with(smiles: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    graph = smiles_to_molgraph(smiles)
    canvas.model.clear()
    for atom in sorted(graph.atoms.values(), key=lambda a: a.id):
        canvas.model.add_atom(
            element=atom.element,
            x=atom.x,
            y=atom.y,
            atom_id=atom.id,
            charge=atom.charge,
            isotope=atom.isotope,
            stereo_cip=atom.stereo_cip,
        )
    for bond in sorted(graph.bonds.values(), key=lambda b: b.id):
        canvas.model.add_bond(
            a1_id=bond.a1_id,
            a2_id=bond.a2_id,
            order=bond.order,
            bond_id=bond.id,
            style=bond.style,
            stereo=bond.stereo,
            stereo_ez=bond.stereo_ez,
        )
    canvas.model._next_atom_id = graph._next_atom_id
    canvas.model._next_bond_id = graph._next_bond_id
    canvas._rebuild_items_from_model()
    return canvas


def _select_all_atoms(canvas: ChemusonCanvas) -> None:
    canvas.state.selected_atoms = set(canvas.model.atoms)
    canvas.state.selected_bonds = set()


def _positions(canvas: ChemusonCanvas) -> dict:
    return {a.id: (a.x, a.y) for a in canvas.model.atoms.values()}


def _directional_styles(canvas: ChemusonCanvas) -> dict:
    return {
        b.id: (b.style, b.stereo)
        for b in canvas.model.bonds.values()
        if getattr(b.style, "value", b.style) in ("wedge", "hashed")
        or getattr(b.stereo, "value", b.stereo) in ("up", "down")
    }


@pytest.mark.parametrize("axis", ["horizontal", "vertical"])
def test_flip_preserves_rs_and_swaps_directional_styles(axis: str) -> None:
    canvas = _canvas_with(DICLOROBUTANO_SS)
    _select_all_atoms(canvas)
    cips_before = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    styles_before = _directional_styles(canvas)
    assert styles_before

    flip = (
        canvas.flip_selection_horizontal
        if axis == "horizontal"
        else canvas.flip_selection_vertical
    )
    flip()

    # R/S conservados: el giro es una rotación fuera del plano, no un reflejo.
    cips_after = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    assert cips_after == cips_before
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    # Cuñas y rayado intercambiados; UP/DOWN también.
    styles_after = _directional_styles(canvas)
    assert set(styles_after) == set(styles_before)
    for bond_id, (style, stereo) in styles_before.items():
        new_style, new_stereo = styles_after[bond_id]
        style_value = getattr(style, "value", style)
        stereo_value = getattr(stereo, "value", stereo)
        expected_style = (
            BondStyle.HASHED if style_value == "wedge"
            else BondStyle.WEDGE if style_value == "hashed"
            else style
        )
        expected_stereo = (
            BondStereo.DOWN if stereo_value == "up"
            else BondStereo.UP if stereo_value == "down"
            else stereo
        )
        assert new_style == expected_style
        assert new_stereo == expected_stereo


@pytest.mark.parametrize("axis", ["horizontal", "vertical"])
def test_two_flips_restore_original(axis: str) -> None:
    canvas = _canvas_with(DICLOROBUTANO_SS)
    _select_all_atoms(canvas)
    positions_before = _positions(canvas)
    styles_before = _directional_styles(canvas)
    flip = (
        canvas.flip_selection_horizontal
        if axis == "horizontal"
        else canvas.flip_selection_vertical
    )
    flip()
    flip()
    assert _positions(canvas) == positions_before
    assert _directional_styles(canvas) == styles_before


def test_flip_is_one_undo_action_and_restores_positions_and_styles() -> None:
    canvas = _canvas_with(DICLOROBUTANO_SS)
    _select_all_atoms(canvas)
    positions_before = _positions(canvas)
    styles_before = _directional_styles(canvas)
    canvas.flip_selection_horizontal()
    assert canvas.undo_stack.index() == 1
    assert isinstance(canvas.undo_stack.command(0), FlipSelectionCommand)
    canvas.undo_stack.undo()
    assert _positions(canvas) == positions_before
    assert _directional_styles(canvas) == styles_before


def test_wavy_and_either_do_not_change() -> None:
    canvas = ChemusonCanvas()
    a1 = canvas.model.add_atom("C", 0.0, 0.0)
    a2 = canvas.model.add_atom("C", 40.0, 0.0)
    a3 = canvas.model.add_atom("C", 80.0, 0.0)
    canvas.model.add_bond(a1.id, a2.id, order=2, style=BondStyle.WAVY, stereo=BondStereo.EITHER)
    canvas.model.add_bond(a2.id, a3.id, order=1)
    canvas._rebuild_items_from_model()
    _select_all_atoms(canvas)
    before = (
        canvas.model.get_bond(canvas.model.find_bond_between(a1.id, a2.id).id).style,
        canvas.model.get_bond(canvas.model.find_bond_between(a1.id, a2.id).id).stereo,
    )
    canvas.flip_selection_horizontal()
    bond = canvas.model.find_bond_between(a1.id, a2.id)
    assert bond is not None
    assert bond.style == before[0]
    assert bond.stereo == before[1]


def test_bold_unchanged_documents_haworth_limitation() -> None:
    """BOLD no intercambia: limitación documentada para Haworth/silla.

    Un giro 180° fuera del plano deja los bordes BOLD (aristas frontales de
    proyecciones de Haworth) en su estilo original; la convención visual de
    «borde frontal» no se invierte. Se documenta en design.md del OpenSpec.
    """
    canvas = ChemusonCanvas()
    ring = [
        canvas.model.add_atom("C", 40.0 * (i % 3), 40.0 * (i // 3))
        for i in range(6)
    ]
    for i in range(6):
        canvas.model.add_bond(
            ring[i].id, ring[(i + 1) % 6].id, order=1,
            style=BondStyle.BOLD if i % 2 == 0 else BondStyle.PLAIN,
        )
    canvas._rebuild_items_from_model()
    _select_all_atoms(canvas)
    bold_before = {
        b.id: b.style
        for b in canvas.model.bonds.values()
        if getattr(b.style, "value", b.style) == "bold"
    }
    assert bold_before
    canvas.flip_selection_vertical()
    bold_after = {
        b.id: b.style
        for b in canvas.model.bonds.values()
        if getattr(b.style, "value", b.style) == "bold"
    }
    assert bold_after == bold_before


def test_flip_preserves_ez() -> None:
    canvas = _canvas_with(TRANS_2_BUTENO)
    _select_all_atoms(canvas)
    double_bond = next(
        b for b in canvas.model.bonds.values() if b.order == 2 and b.stereo_ez
    )
    original_ez = double_bond.stereo_ez
    canvas.flip_selection_horizontal()
    assert canvas.model.get_bond(double_bond.id).stereo_ez == original_ez
    assert stereo_sync.contradictions_on_load(canvas.model) == []


def test_partial_selection_crossing_wedge_is_blocked() -> None:
    canvas = _canvas_with(DICLOROBUTANO_SS)
    wedged = next(
        b for b in canvas.model.bonds.values()
        if getattr(b.style, "value", b.style) in ("wedge", "hashed")
        or getattr(b.stereo, "value", b.stereo) in ("up", "down")
    )
    # Selección parcial: solo un extremo del enlace con cuña.
    canvas.state.selected_atoms = {wedged.a1_id}
    canvas.state.selected_bonds = set()
    positions_before = _positions(canvas)
    messages: list[str] = []
    canvas._show_status_message = lambda message, timeout_ms=7000: messages.append(message)
    canvas.flip_selection_horizontal()
    assert messages, "debe avisar al impedir el giro"
    assert _positions(canvas) == positions_before
    assert canvas.undo_stack.index() == 0


def test_partial_selection_without_directional_crossing_applies() -> None:
    canvas = _canvas_with(DICLOROBUTANO_SS)
    wedged = next(
        b for b in canvas.model.bonds.values()
        if getattr(b.style, "value", b.style) in ("wedge", "hashed")
    )
    # Selección que contiene el enlace con cuña completo y solo cruza enlaces
    # planos: el giro se aplica y los descriptores siguen al dibujo.
    canvas.state.selected_atoms = {wedged.a1_id, wedged.a2_id}
    canvas.state.selected_bonds = set()
    canvas.flip_selection_horizontal()
    assert canvas.undo_stack.index() == 1
    assert stereo_sync.contradictions_on_load(canvas.model) == []


def test_invert_branch_keeps_descriptors_consistent() -> None:
    """«Invertir rama (180°)» rota en el plano (no refleja): sin enantiómero.

    La rotación rígida de rama conserva la orientación; los descriptores se
    mantienen consistentes con el dibujo vía el gancho central.
    """
    canvas = _canvas_with(DICLOROBUTANO_SS)
    middle_bond = next(
        b for b in canvas.model.bonds.values()
        if b.order == 1
        and getattr(b.style, "value", b.style) == "plain"
        and all(
            canvas.model.get_atom(n).element == "C"
            for n in (b.a1_id, b.a2_id)
        )
    )
    canvas.state.selected_bonds = {middle_bond.id}
    canvas.state.selected_atoms = set()
    ok, _message = canvas.invert_branch_side(middle_bond.id, middle_bond.a1_id)
    assert ok
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    canvas.undo_stack.undo()
    assert stereo_sync.contradictions_on_load(canvas.model) == []
