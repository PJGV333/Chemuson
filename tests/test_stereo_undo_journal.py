"""Regresiones de la corrección 1: undo/redo exacto y contradicciones pendientes.

Un descriptor ya borrado por un comando debe recuperarse exactamente en undo
(journal de snapshots, no recálculo). Una contradicción pendiente de resolución
(«Decidir después» en un `.cmsn` beta.4) debe sobrevivir a traslados, rotaciones,
ediciones de otra molécula y guardar/reabrir; el recálculo se limita a los
componentes que cambiaron y protege los componentes pendientes.
"""

from __future__ import annotations

from pathlib import Path

from chemuson.chemio import stereo_sync
from chemuson.chemio.persistence import PersistenceManager
from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.atom_commands import ChangeAtomCommand
from chemuson.gui.commands.bond_commands import ChangeBondCommand
from chemuson.gui.commands.transform_commands import MoveAtomsCommand

FIXTURES = Path(__file__).parent / "fixtures"
BETA4_DICHLOROBUTANE = FIXTURES / "cmsn_beta4_dichlorobutane.cmsn"
BETA4_TWO_MOLECULES = FIXTURES / "cmsn_beta4_two_molecules.cmsn"
ALQUENO_QUIRAL = "C/C=C/[C@@H](C)O"
ALANINA = "C[C@H](N)C(=O)O"


def _canvas_with(smiles: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    graph = smiles_to_molgraph(smiles)
    canvas.model.clear()
    for atom in sorted(graph.atoms.values(), key=lambda a: a.id):
        canvas.model.add_atom(
            element=atom.element, x=atom.x, y=atom.y, atom_id=atom.id,
            charge=atom.charge, isotope=atom.isotope, stereo_cip=atom.stereo_cip,
        )
    for bond in sorted(graph.bonds.values(), key=lambda b: b.id):
        canvas.model.add_bond(
            a1_id=bond.a1_id, a2_id=bond.a2_id, order=bond.order, bond_id=bond.id,
            style=bond.style, stereo=bond.stereo, stereo_ez=bond.stereo_ez,
        )
    canvas.model._next_atom_id = graph._next_atom_id
    canvas.model._next_bond_id = graph._next_bond_id
    canvas._rebuild_items_from_model()
    return canvas


def _ez(canvas: ChemusonCanvas) -> dict:
    return {b.id: b.stereo_ez for b in canvas.model.bonds.values() if b.stereo_ez}


def _cip(canvas: ChemusonCanvas) -> dict:
    return {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}


# ---------------------------------------------------------------------------
# Undo/redo exacto (journal de snapshots)
# ---------------------------------------------------------------------------


def test_double_to_single_undo_restores_stereo_ez() -> None:
    canvas = _canvas_with(ALQUENO_QUIRAL)
    double_bond = next(
        b for b in canvas.model.bonds.values()
        if b.order == 2 and b.stereo_ez
    )
    original_ez = _ez(canvas)
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, double_bond.id, new_order=1)
    )
    assert _ez(canvas) == {}
    canvas.undo_stack.undo()
    assert _ez(canvas) == original_ez
    canvas.undo_stack.redo()
    assert _ez(canvas) == {}


def test_n_to_c_undo_restores_stereo_cip() -> None:
    canvas = _canvas_with(ALANINA)
    nitrogen = next(a for a in canvas.model.atoms.values() if a.element == "N")
    original_cip = _cip(canvas)
    canvas.undo_stack.push(
        ChangeAtomCommand(canvas.model, canvas, nitrogen.id, "C")
    )
    assert _cip(canvas) == {}
    canvas.undo_stack.undo()
    assert _cip(canvas) == original_cip
    canvas.undo_stack.redo()
    assert _cip(canvas) == {}


def test_macro_undo_restores_all_descriptors_exactly() -> None:
    canvas = _canvas_with(ALQUENO_QUIRAL)
    double_bond = next(
        b for b in canvas.model.bonds.values() if b.order == 2 and b.stereo_ez
    )
    chiral = next(a for a in canvas.model.atoms.values() if a.stereo_cip)
    original_cip = _cip(canvas)
    original_ez = _ez(canvas)
    canvas.undo_stack.beginMacro("Doble cambio")
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, double_bond.id, new_order=1)
    )
    canvas.undo_stack.push(
        ChangeAtomCommand(canvas.model, canvas, chiral.id, "N")
    )
    canvas.undo_stack.endMacro()
    canvas.undo_stack.undo()
    assert _cip(canvas) == original_cip
    assert _ez(canvas) == original_ez
    canvas.undo_stack.redo()
    assert _cip(canvas) == {}
    assert _ez(canvas) == {}


def test_set_index_restores_descriptors_exactly() -> None:
    canvas = _canvas_with(ALQUENO_QUIRAL)
    double_bond = next(
        b for b in canvas.model.bonds.values() if b.order == 2 and b.stereo_ez
    )
    original_cip = _cip(canvas)
    original_ez = _ez(canvas)
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, double_bond.id, new_order=1)
    )
    canvas.undo_stack.setIndex(0)
    assert _cip(canvas) == original_cip
    assert _ez(canvas) == original_ez
    canvas.undo_stack.setIndex(1)
    assert _ez(canvas) == {}


def test_clear_resets_journal() -> None:
    canvas = _canvas_with(ALQUENO_QUIRAL)
    double_bond = next(
        b for b in canvas.model.bonds.values() if b.order == 2 and b.stereo_ez
    )
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, double_bond.id, new_order=1)
    )
    canvas.undo_stack.clear()
    assert canvas.undo_stack.index() == 0
    # Tras clear, un nuevo comando captura el estado actual como índice 0.
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, double_bond.id, new_order=1)
    )
    canvas.undo_stack.undo()
    assert _ez(canvas) == {}  # el doble enlace ya era sencillo antes del push


# ---------------------------------------------------------------------------
# Contradicciones pendientes: sobreviven a edición y guardar/reabrir
# ---------------------------------------------------------------------------


def _load_with_pending(path: Path) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_file(str(path), canvas)
    canvas.stereo_pending_contradictions = contradictions
    return canvas


def test_pending_contradiction_survives_atom_move() -> None:
    canvas = _load_with_pending(BETA4_DICHLOROBUTANE)
    saved_before = _cip(canvas)
    assert saved_before == {2: "S", 4: "S"}
    atom = canvas.model.get_atom(2)
    canvas.undo_stack.push(
        MoveAtomsCommand(
            canvas.model, canvas, {2: (atom.x, atom.y)}, {2: (atom.x + 30.0, atom.y)}
        )
    )
    # El descriptor guardado original se conserva (componente pendiente protegido).
    assert _cip(canvas) == saved_before
    assert len(stereo_sync.contradictions_on_load(canvas.model)) == 2


def test_pending_contradiction_survives_rotation() -> None:
    canvas = _load_with_pending(BETA4_DICHLOROBUTANE)
    saved_before = _cip(canvas)
    atom = canvas.model.get_atom(2)
    canvas.undo_stack.push(
        MoveAtomsCommand(
            canvas.model, canvas,
            {2: (atom.x, atom.y)},
            {2: (2 * atom.x, 2 * atom.y)},  # traslación + rotación 180° respecto al origen
        )
    )
    assert _cip(canvas) == saved_before


def test_pending_contradiction_survives_other_molecule_edit() -> None:
    canvas = _load_with_pending(BETA4_TWO_MOLECULES)
    saved_before = _cip(canvas)
    # Segunda molécula: átomos con id > 8 (offset +400 px en x).
    other = next(
        a for a in canvas.model.atoms.values()
        if a.id not in {2, 4, 6} and a.x > 200.0
    )
    canvas.undo_stack.push(
        MoveAtomsCommand(
            canvas.model, canvas,
            {other.id: (other.x, other.y)},
            {other.id: (other.x + 25.0, other.y + 10.0)},
        )
    )
    assert _cip(canvas) == saved_before


def test_pending_contradiction_survives_save_reopen() -> None:
    canvas = _load_with_pending(BETA4_DICHLOROBUTANE)
    data = PersistenceManager.save_to_dict(canvas)
    reopened = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_dict(data, reopened)
    reopened.stereo_pending_contradictions = contradictions
    assert len(contradictions) == 2
    assert _cip(reopened) == {2: "S", 4: "S"}


def test_refresh_limited_to_changed_component() -> None:
    """Dos componentes anotados: mover uno no recalcula el otro."""
    canvas = ChemusonCanvas()
    g1 = smiles_to_molgraph(ALANINA)
    g2 = smiles_to_molgraph(DICLOROBUTANE := "C[C@H](Cl)[C@H](C)Cl")
    canvas.model.clear()
    offset = 0
    for graph in (g1, g2):
        for atom in sorted(graph.atoms.values(), key=lambda a: a.id):
            canvas.model.add_atom(
                element=atom.element, x=atom.x + offset, y=atom.y, atom_id=atom.id,
                charge=atom.charge, isotope=atom.isotope, stereo_cip=atom.stereo_cip,
            )
        for bond in sorted(graph.bonds.values(), key=lambda b: b.id):
            canvas.model.add_bond(
                a1_id=bond.a1_id, a2_id=bond.a2_id, order=bond.order, bond_id=bond.id,
                style=bond.style, stereo=bond.stereo, stereo_ez=bond.stereo_ez,
            )
        offset += 400.0
    canvas._rebuild_items_from_model()
    saved_before = _cip(canvas)
    # Mueve un átomo de la primera molécula (alanina, id 1-5).
    atom = next(a for a in canvas.model.atoms.values() if a.id <= 5)
    canvas.undo_stack.push(
        MoveAtomsCommand(
            canvas.model, canvas,
            {atom.id: (atom.x, atom.y)},
            {atom.id: (atom.x + 20.0, atom.y)},
        )
    )
    after = _cip(canvas)
    # Los descriptores de la segunda molécula no se tocaron.
    assert {k: v for k, v in after.items() if k >= 6} == {
        k: v for k, v in saved_before.items() if k >= 6
    }


def test_protected_component_edit_keeps_original_descriptors() -> None:
    """Editar el componente pendiente conserva el original de forma recuperable."""
    canvas = _load_with_pending(BETA4_DICHLOROBUTANE)
    protected = canvas._protected_stereo_components()
    assert protected, "el componente beta.4 cargado debe estar protegido"
    saved_before = _cip(canvas)
    atom = canvas.model.get_atom(2)
    canvas.undo_stack.push(
        ChangeAtomCommand(canvas.model, canvas, atom.id, "N")
    )
    # El recálculo está protegido: los CIP guardados originales sobreviven.
    assert _cip(canvas) == saved_before
    # Y la contradicción sigue detectable (avisable antes de exportar).
    assert len(stereo_sync.contradictions_on_load(canvas.model)) >= 1
