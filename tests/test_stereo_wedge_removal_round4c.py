"""Ronda 4, sección 1c: quitar la cuña quita la configuración; undo exacto."""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from chemuson.chemio import stereo_sync
from chemuson.chemio.persistence import PersistenceManager
from chemuson.chemname import NameOptions, iupac_name
from chemuson.core.model import BondStereo, BondStyle
from chemuson.gui import stereo_resolution
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.atom_commands import ChangeAtomCommand
from chemuson.gui.commands.bond_commands import AddBondCommand, ChangeBondCommand
from chemuson.gui.commands.transform_commands import DeleteSelectionCommand, MoveAtomsCommand
from test_stereo_cip_round4 import _canvas_from_smiles, _outputs

ALANINE = "C[C@H](N)C(=O)O"
DICHLOROBUTANE = "C[C@H](Cl)[C@H](C)Cl"
BETA4 = Path(__file__).parent / "fixtures" / "cmsn_beta4_dichlorobutane.cmsn"
PLAIN = (BondStyle.PLAIN, BondStereo.NONE)
WEDGE = (BondStyle.WEDGE, BondStereo.UP)
HASHED = (BondStyle.HASHED, BondStereo.DOWN)
WAVY = (BondStyle.WAVY, BondStereo.EITHER)
MODES = ["direct", "isolated"]


def _own_wedges(canvas, atom_id=None):
    return [
        bond
        for bond in canvas.model.bonds.values()
        if bond.style in {BondStyle.WEDGE, BondStyle.HASHED}
        and atom_id in (None, bond.a1_id)
    ]


def _cip(canvas) -> dict[int, str]:
    return {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}


def _drawing(canvas):
    """Todo el modelo: átomos, enlaces y descriptores."""
    return (
        {key: repr(atom) for key, atom in canvas.model.atoms.items()},
        {key: repr(bond) for key, bond in canvas.model.bonds.items()},
    )


def _document_state(canvas):
    return canvas._capture_stereo_document_state()


def _set_bond(canvas, bond, look) -> None:
    canvas.undo_stack.push(
        ChangeBondCommand(canvas.model, canvas, bond.id, new_style=look[0], new_stereo=look[1])
    )


def _delete(canvas, atoms=(), bonds=()) -> None:
    canvas.undo_stack.push(DeleteSelectionCommand(canvas.model, canvas, atoms, bonds))


def _add_bond(canvas, a1: int, a2: int, look) -> None:
    canvas.undo_stack.push(
        AddBondCommand(canvas.model, canvas, a1, a2, style=look[0], stereo=look[1])
    )


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None, smiles
    return Chem.MolToSmiles(molecule)


def _assert_exports(canvas, smiles: str, mode: str) -> None:
    outputs = _outputs(canvas.model, mode)
    expected = _canonical(smiles)
    assert _canonical(outputs["smiles"]) == expected
    from_mol = Chem.MolFromMolBlock(outputs["mol"])
    assert from_mol is not None
    assert Chem.MolToSmiles(from_mol) == expected
    assert outputs["inchi"] == Chem.MolToInchi(Chem.MolFromSmiles(expected))
    name = iupac_name(canvas.model, NameOptions())
    assert name and name != "N/D"
    # ChemName no nombra R/S en azufre, tampoco con la cuña intacta.
    has_label = "@" in expected and "[S@" not in expected
    assert ("R)" in name or "S)" in name) is has_label, name


def _reopen(canvas) -> ChemusonCanvas:
    reopened = ChemusonCanvas()
    assert PersistenceManager.load_from_dict(PersistenceManager.save_to_dict(canvas), reopened) == []
    return reopened


def _assert_undo_redo(canvas, steps: int, before, after) -> None:
    for _repeat in range(2):
        for _ in range(steps):
            canvas.undo_stack.undo()
        assert (_drawing(canvas), _document_state(canvas)) == before
        for _ in range(steps):
            canvas.undo_stack.redo()
        assert (_drawing(canvas), _document_state(canvas)) == after


# --- C. Quitar la cuña -------------------------------------------------------


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("look", [PLAIN, WAVY], ids=["simple", "ondulada"])
@pytest.mark.parametrize(
    ("smiles", "flat"),
    [(ALANINE, "CC(N)C(=O)O"), (DICHLOROBUTANE, "CC(Cl)C(C)Cl"), ("C[S@](=O)c1ccccc1", "CS(=O)c1ccccc1")],
    ids=["alanina", "diclorobutano", "sulfoxido"],
)
def test_r4c_removing_every_own_wedge_clears_cip(mode, look, smiles, flat) -> None:
    canvas = _canvas_from_smiles(smiles)
    assert _cip(canvas)
    before = (_drawing(canvas), _document_state(canvas))
    wedges = _own_wedges(canvas)
    for bond in wedges:
        _set_bond(canvas, bond, look)
    after = (_drawing(canvas), _document_state(canvas))

    assert _cip(canvas) == {}
    _assert_exports(canvas, flat, mode)
    _assert_exports(_reopen(canvas), flat, mode)
    _assert_undo_redo(canvas, len(wedges), before, after)
    canvas.undo_stack.setIndex(canvas.undo_stack.index() - len(wedges))
    _assert_exports(canvas, smiles, mode)


@pytest.mark.parametrize("mode", MODES)
def test_r4c_only_the_edited_center_loses_cip(mode) -> None:
    canvas = _canvas_from_smiles(DICHLOROBUTANE)
    first, second = _own_wedges(canvas)
    saved = _cip(canvas)
    _set_bond(canvas, first, PLAIN)
    assert _cip(canvas) == {second.a1_id: saved[second.a1_id]}
    smiles = _outputs(canvas.model, mode)["smiles"]
    assert len(Chem.FindMolChiralCenters(Chem.MolFromSmiles(smiles))) == 1


@pytest.mark.parametrize("macro", [False, True], ids=["comando", "macro"])
def test_r4c_centers_without_own_wedge_keep_cip(macro) -> None:
    """Ni el extremo ancho ni un centro que ya estaba sin cuña pierden su CIP."""
    canvas = _canvas_from_smiles(DICHLOROBUTANE)
    (first, second) = _own_wedges(canvas)
    c1, c2 = first.a1_id, second.a1_id
    # Preparación fuera del historial: la única cuña va de C1 a C2.
    saved = _cip(canvas)
    for bond in (first, second):
        canvas.model.update_bond(bond.id, style=PLAIN[0], stereo=PLAIN[1])
    middle = canvas.model.find_bond_between(c1, c2)
    middle.a1_id, middle.a2_id = c1, c2
    canvas.model.update_bond(middle.id, style=WEDGE[0], stereo=WEDGE[1])

    if macro:
        canvas.undo_stack.beginMacro("Quitar cuña")
    _set_bond(canvas, middle, PLAIN)
    if macro:
        canvas.undo_stack.endMacro()
    assert _cip(canvas) == {c2: saved[c2]}
    canvas.undo_stack.undo()
    assert _cip(canvas) == saved


@pytest.mark.parametrize("mode", MODES)
def test_r4c_remaining_own_wedge_is_recalculated(mode) -> None:
    results = set()
    for look in (WEDGE, HASHED):
        canvas = _canvas_from_smiles("C[C@](F)(Cl)Br")
        (wedge,) = _own_wedges(canvas)
        center = wedge.a1_id
        other = next(
            b for b in canvas.model.bonds.values() if b.a1_id == center and b.id != wedge.id
        )
        canvas.model.update_bond(other.id, style=look[0], stereo=look[1])
        before = (_drawing(canvas), _document_state(canvas))
        _set_bond(canvas, wedge, PLAIN)
        drawn, _ez, error = stereo_sync.derive_drawing_descriptors(canvas.model)
        assert error == "" and set(drawn) == {center}
        assert _cip(canvas) == drawn
        output = Chem.MolFromSmiles(_outputs(canvas.model, mode)["smiles"])
        labels = [label for _idx, label in Chem.FindMolChiralCenters(output)]
        assert labels == [drawn[center]]
        results.update(labels)
        _assert_undo_redo(canvas, 1, before, (_drawing(canvas), _document_state(canvas)))
    assert results == {"R", "S"}


@pytest.mark.parametrize("target", ["enlace", "sustituyente"])
def test_r4c_deleting_wedge_or_substituent(target) -> None:
    # Con cuatro sustituyentes explícitos: al borrar uno, el centro sigue siéndolo.
    canvas = _canvas_from_smiles("C[C@](F)(Cl)Br")
    (wedge,) = _own_wedges(canvas)
    before = (_drawing(canvas), _document_state(canvas))
    if target == "enlace":
        _delete(canvas, bonds=[wedge.id])
    else:
        _delete(canvas, atoms=[wedge.a2_id])
    after = (_drawing(canvas), _document_state(canvas))
    assert _cip(canvas) == {}
    assert "@" not in _outputs(canvas.model, "isolated")["smiles"]
    _assert_undo_redo(canvas, 1, before, after)


@pytest.mark.parametrize("macro", [False, True], ids=["comandos", "macro"])
def test_r4c_reversing_wedge_moves_the_defined_center(macro) -> None:
    canvas = _canvas_from_smiles(DICHLOROBUTANE)
    first, second = _own_wedges(canvas)
    c1, c2 = first.a1_id, second.a1_id
    saved = _cip(canvas)
    _delete(canvas, bonds=[canvas.model.find_bond_between(c1, c2).id])
    _set_bond(canvas, first, PLAIN)
    _set_bond(canvas, second, PLAIN)
    _add_bond(canvas, c1, c2, WEDGE)
    canvas.model.get_atom(c1).stereo_cip = saved[c1]
    canvas.model.get_atom(c2).stereo_cip = saved[c2]
    before = (_drawing(canvas), _document_state(canvas))

    if macro:
        canvas.undo_stack.beginMacro("Invertir cuña")
    _delete(canvas, bonds=[canvas.model.find_bond_between(c1, c2).id])
    _add_bond(canvas, c2, c1, WEDGE)
    if macro:
        canvas.undo_stack.endMacro()
    after = (_drawing(canvas), _document_state(canvas))

    drawn, _ez, error = stereo_sync.derive_drawing_descriptors(canvas.model)
    assert error == "" and set(drawn) == {c2}
    assert _cip(canvas) == drawn
    _assert_undo_redo(canvas, 1 if macro else 2, before, after)


# --- C. Documentos antiguos con decisiones pendientes ------------------------


def _beta4_canvas(kind: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_file(str(BETA4), canvas)
    assert contradictions
    if kind == "contradiccion":
        stereo_resolution.register_load_contradictions(canvas, contradictions)
    else:
        canvas.stereo_pending_contradictions = []
        assert stereo_resolution.register_legacy_stereo_reviews(canvas)
    return canvas


@pytest.mark.parametrize("macro", [False, True], ids=["comandos", "macro"])
@pytest.mark.parametrize("kind", ["contradiccion", "revision"])
def test_r4c_pending_document_is_not_resolved_silently(kind, macro) -> None:
    canvas = _beta4_canvas(kind)
    saved = _cip(canvas)
    before = (_drawing(canvas), _document_state(canvas))
    wedges = _own_wedges(canvas)
    if macro:
        canvas.undo_stack.beginMacro("Quitar cuñas")
    for bond in wedges:
        _set_bond(canvas, bond, PLAIN)
    if macro:
        canvas.undo_stack.endMacro()
    after = (_drawing(canvas), _document_state(canvas))

    assert _cip(canvas) == saved
    assert canvas.stereo_convention is None
    unresolved = stereo_resolution.unresolved_stereo_contradictions(canvas)
    assert {entry["id"] for entry in unresolved} == set(saved)

    # Sigue pendiente al mover, guardar y reabrir.
    atom = canvas.model.get_atom(1)
    canvas.undo_stack.push(
        MoveAtomsCommand(canvas.model, canvas, {1: (atom.x, atom.y)}, {1: (atom.x + 5, atom.y)})
    )
    assert _cip(canvas) == saved
    reopened = ChemusonCanvas()
    PersistenceManager.load_from_dict(PersistenceManager.save_to_dict(canvas), reopened)
    assert _cip(reopened) == saved
    assert {
        entry["id"] for entry in stereo_resolution.unresolved_stereo_contradictions(reopened)
    } == set(saved)
    assert reopened.stereo_convention is None

    canvas.undo_stack.undo()
    _assert_undo_redo(canvas, 1 if macro else len(wedges), before, after)


def test_r4c_explicit_recalculation_resolves_removed_wedges() -> None:
    canvas = _beta4_canvas("contradiccion")
    saved = _cip(canvas)
    for bond in _own_wedges(canvas):
        _set_bond(canvas, bond, PLAIN)
    entries = stereo_resolution.unresolved_stereo_contradictions(canvas)
    assert stereo_resolution.apply_stereo_resolution(canvas, entries, "recalculate")
    assert _cip(canvas) == {}
    assert stereo_resolution.unresolved_stereo_contradictions(canvas) == []
    assert canvas.stereo_convention == stereo_sync.CURRENT_STEREO_CONVENTION
    canvas.undo_stack.undo()
    assert _cip(canvas) == saved
    assert len(stereo_resolution.unresolved_stereo_contradictions(canvas)) == len(saved)


def test_r4c_keeping_the_drawing_in_a_review_clears_removed_wedges() -> None:
    canvas = _beta4_canvas("revision")
    first, second = _own_wedges(canvas)
    _set_bond(canvas, first, PLAIN)
    reviews = list(canvas.stereo_pending_reviews)
    assert stereo_resolution.apply_stereo_convention_reviews(canvas, reviews, "keep")
    drawn, _ez, error = stereo_sync.derive_drawing_descriptors(canvas.model)
    assert error == "" and set(drawn) == {second.a1_id}
    assert _cip(canvas) == drawn
    assert stereo_resolution.unresolved_stereo_contradictions(canvas) == []


# --- D. Undo con descriptores cambiados fuera de un comando ------------------


def _rename_oxygen(canvas) -> None:
    oxygen = next(a for a in canvas.model.atoms.values() if a.element == "O")
    canvas.undo_stack.push(ChangeAtomCommand(canvas.model, canvas, oxygen.id, "S"))


@pytest.mark.parametrize("macro", [False, True], ids=["comando", "macro"])
def test_r4c_undo_restores_descriptors_set_outside_commands(macro) -> None:
    canvas = _canvas_from_smiles("CC(F)CC=CCO")
    center = next(a for a in canvas.model.atoms.values() if a.element == "F")
    double = next(b for b in canvas.model.bonds.values() if b.order == 2)
    center.stereo_cip, double.stereo_ez = "R", "E"
    before = _drawing(canvas)

    if macro:
        canvas.undo_stack.beginMacro("Borrar y cambiar")
    _delete(canvas, atoms=[center.id])
    _rename_oxygen(canvas)
    if macro:
        canvas.undo_stack.endMacro()
    after = _drawing(canvas)
    steps = 1 if macro else 2
    for _repeat in range(2):
        for _ in range(steps):
            canvas.undo_stack.undo()
        assert _drawing(canvas) == before
        for _ in range(steps):
            canvas.undo_stack.redo()
        assert _drawing(canvas) == after


@pytest.mark.parametrize("jump", ["undo", "setIndex"])
def test_r4c_redo_restores_descriptors_set_after_the_command(jump) -> None:
    canvas = _canvas_from_smiles("CC(F)CO")
    _rename_oxygen(canvas)
    center = next(a for a in canvas.model.atoms.values() if a.element == "F")
    center.stereo_cip = "R"
    after = _drawing(canvas)
    index = canvas.undo_stack.index()
    if jump == "undo":
        canvas.undo_stack.undo()
        canvas.undo_stack.redo()
    else:
        canvas.undo_stack.setIndex(index - 1)
        canvas.undo_stack.setIndex(index)
    assert _drawing(canvas) == after


def test_r4c_new_branch_after_undo_keeps_exact_history() -> None:
    canvas = _canvas_from_smiles("CC(F)CO")
    _rename_oxygen(canvas)
    canvas.undo_stack.undo()
    center = next(a for a in canvas.model.atoms.values() if a.element == "F")
    center.stereo_cip = "S"
    before = _drawing(canvas)
    _delete(canvas, atoms=[center.id])
    after = _drawing(canvas)
    canvas.undo_stack.undo()
    assert _drawing(canvas) == before
    canvas.undo_stack.redo()
    assert _drawing(canvas) == after
