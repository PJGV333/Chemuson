"""Regresiones del Punto 3 (OpenSpec fix-stereo-consistency-followup).

Tras una edición que afecta la estereoquímica, el dibujo (coordenadas + cuñas)
manda sobre `stereo_cip`/`stereo_ez`: MOL, SMILES y nombre deben describir el
mismo estereoisómero. Incluye la trampa `Pre-condition Violation
getNumImplicitHs()` en ambas rutas (worker aislado y RDKit directo).
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from chemuson.chemio import rdkit_io, stereo_sync
from chemuson.chemio.rdkit_io import (
    molgraph_to_molfile,
    molgraph_to_smiles,
    smiles_to_molgraph,
)
from chemuson.chemio.rdkit_safe import (
    molgraph_to_molblock_isolated,
    molgraph_to_smiles_isolated,
)
from chemuson.core.model import BondStereo, BondStyle, MolGraph

RDKIT_AVAILABLE = rdkit_io._rdkit_available()

ALANINA = "C[C@H](N)C(=O)O"
DICLOROBUTANO_SS = "C[C@H](Cl)[C@H](C)Cl"
TARTARICO_RR = "OC(=O)[C@@H](O)[C@H](O)C(=O)O"
TARTARICO_MESO = "OC(=O)[C@@H](O)[C@@H](O)C(=O)O"
GLUCOSA = "C([C@@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)O1)O"
COLESTEROL = (
    "CC(C)CCC[C@H](C)[C@@H]1CC[C@@H]2[C@@H]3CC=C4"
    "C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"
)
ALQUENO_QUIRAL = "C/C=C/[C@@H](C)O"

MOLLECURAS_CON_ESTERO = [
    ALANINA,
    DICLOROBUTANO_SS,
    TARTARICO_RR,
    TARTARICO_MESO,
    GLUCOSA,
    COLESTEROL,
    ALQUENO_QUIRAL,
]


def _flip_all_wedges(graph: MolGraph) -> None:
    """Invierte cuñas y rayado como lo haría una edición real (style+stereo)."""
    for bond in graph.bonds.values():
        if bond.style == BondStyle.WEDGE:
            bond.style = BondStyle.HASHED
        elif bond.style == BondStyle.HASHED:
            bond.style = BondStyle.WEDGE
        if bond.stereo == BondStereo.UP:
            bond.stereo = BondStereo.DOWN
        elif bond.stereo == BondStereo.DOWN:
            bond.stereo = BondStereo.UP


def _oracle_cip_from_qt_coords(graph: MolGraph) -> list[str]:
    """Oráculo independiente: MOL V2000 construido desde coordenadas Qt.

    Invierte la Y a mano (convención química +Y arriba), escribe las cuñas con
    los códigos V2000 (1 = cuña saliente desde a1, 6 = rayado) y lee el CIP con
    RDKit directamente, sin usar ninguna función de exportación de ChemUSON.
    """
    atom_ids = sorted(graph.atoms)
    index_of = {atom_id: i + 1 for i, atom_id in enumerate(atom_ids)}
    lines = [
        "",
        "      ChemUSON oracle",
        "",
        f"{len(atom_ids):>3}{len(graph.bonds):>3}  0  0  0  0  0  0  0  0999 V2000",
    ]
    for atom_id in atom_ids:
        atom = graph.atoms[atom_id]
        lines.append(
            f"{atom.x:>10.4f}{-atom.y:>10.4f}{0.0:>10.4f} {atom.element:<3} "
            "0  0  0  0  0  0  0  0  0  0  0  0"
        )
    for bond in graph.bonds.values():
        style = getattr(bond.style, "value", bond.style)
        stereo = getattr(bond.stereo, "value", bond.stereo)
        if style == "wedge" or stereo == "up":
            code = 1
        elif style == "hashed" or stereo == "down":
            code = 6
        else:
            code = 0
        lines.append(
            f"{index_of[bond.a1_id]:>3}{index_of[bond.a2_id]:>3}"
            f"{int(bond.order):>3}{code:>3}  0  0  0  0"
        )
    lines.append("M  END")
    mol = Chem.MolFromMolBlock("\n".join(lines) + "\n")
    assert mol is not None, "el molblock del oráculo debe parsear"
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return sorted(
        atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    )


def _exported_mol_cip(molblock: str) -> list[str]:
    mol = Chem.MolFromMolBlock(molblock)
    assert mol is not None
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return sorted(
        atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    )


def _smiles_cip(smiles: str) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return sorted(
        atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    )


# ---------------------------------------------------------------------------
# Recalculo central desde el dibujo
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("smiles", MOLLECURAS_CON_ESTERO)
def test_wedge_flip_keeps_mol_smiles_and_oracle_consistent(smiles: str) -> None:
    """Invertir todas las cuñas debe alinear MOL, SMILES y oráculo."""
    graph = smiles_to_molgraph(smiles)
    assert stereo_sync.has_stereo_annotations(graph)
    _flip_all_wedges(graph)
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert not report["errors"]

    molblock = molgraph_to_molfile(graph)
    exported_smiles = molgraph_to_smiles(graph)
    oracle = _oracle_cip_from_qt_coords(graph)
    assert _exported_mol_cip(molblock) == _smiles_cip(exported_smiles) == oracle
    assert stereo_sync.contradictions_on_load(graph) == []


def test_wedge_flip_23_dichlorobutane_gives_rr_name() -> None:
    """El nombre debe seguir al dibujo: (S,S) invertido -> (2R,3R)."""
    from chemuson.chemname import iupac_name

    graph = smiles_to_molgraph(DICLOROBUTANO_SS)
    _flip_all_wedges(graph)
    stereo_sync.refresh_stereo_descriptors(graph)
    name = iupac_name(graph)
    assert name.startswith("(2R,3R)-2,3-dichlorobutane") or name.startswith(
        "(2R,3R)-2,3-diclorobutano"
    )
    assert _smiles_cip(molgraph_to_smiles(graph)) == ["R", "R"]


def test_meso_tartaric_flip_both_wedges_stays_meso() -> None:
    """El ácido tartárico meso invertido en ambas cuñas sigue siendo meso."""
    original = Chem.MolToSmiles(Chem.MolFromSmiles(TARTARICO_MESO), canonical=True)
    graph = smiles_to_molgraph(TARTARICO_MESO)
    _flip_all_wedges(graph)
    stereo_sync.refresh_stereo_descriptors(graph)
    flipped = Chem.MolToSmiles(
        Chem.MolFromSmiles(molgraph_to_smiles(graph)), canonical=True
    )
    assert flipped == original


# ---------------------------------------------------------------------------
# Reglas por tipo de edición
# ---------------------------------------------------------------------------


def test_element_change_clears_stale_cip_and_exports() -> None:
    """Alanina con N->C: el centro deja de ser estereogénico y exporta."""
    graph = smiles_to_molgraph(ALANINA)
    for atom in graph.atoms.values():
        if atom.element == "N":
            graph.update_atom_element(atom.id, "C")
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert 2 in report["cip_cleared"] or report["cip_cleared"]
    assert molgraph_to_smiles(graph) == "CC(C)C(=O)O"
    assert stereo_sync.contradictions_on_load(graph) == []


def test_isotope_change_keeps_consistency() -> None:
    graph = smiles_to_molgraph(DICLOROBUTANO_SS)
    atom = next(a for a in graph.atoms.values() if a.stereo_cip)
    graph.get_atom(atom.id).isotope = 13
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert not report["errors"]
    assert stereo_sync.contradictions_on_load(graph) == []
    assert _exported_mol_cip(molgraph_to_molfile(graph)) == _smiles_cip(
        molgraph_to_smiles(graph)
    )


def test_charge_change_keeps_consistency() -> None:
    graph = smiles_to_molgraph(ALANINA)
    nitrogen = next(a for a in graph.atoms.values() if a.element == "N")
    graph.update_atom_charge(nitrogen.id, 1)
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert not report["errors"]
    assert stereo_sync.contradictions_on_load(graph) == []


def test_bond_order_change_clears_stale_ez() -> None:
    """Cambiar el orden de un doble enlace E/Z debe limpiar el descriptor."""
    graph = smiles_to_molgraph("C/C=C/C")
    double_bond = next(
        b for b in graph.bonds.values() if b.order == 2 and b.stereo_ez
    )
    assert double_bond.stereo_ez in {"E", "Z"}
    graph.update_bond(double_bond.id, order=1)
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert double_bond.id in report["ez_cleared"]
    assert molgraph_to_smiles(graph)


def test_geometry_change_updates_ez() -> None:
    """Mover sustituyentes de cis a trans debe actualizar stereo_ez."""
    graph = MolGraph()
    c1 = graph.add_atom("C", -30.0, -40.0)
    c2 = graph.add_atom("C", 0.0, 0.0)
    c3 = graph.add_atom("C", 40.0, 0.0)
    c4 = graph.add_atom("C", 70.0, -40.0)
    graph.add_bond(c1.id, c2.id, order=1)
    double_bond = graph.add_bond(c2.id, c3.id, order=2)
    graph.add_bond(c3.id, c4.id, order=1)
    # Ambos metilos del mismo lado: la anotación inicial Z es correcta.
    double_bond.stereo_ez = "Z"
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert not report["errors"]
    assert graph.get_bond(double_bond.id).stereo_ez == "Z"

    # Mueve C4 al lado opuesto del eje: la geometría pasa de cis a trans.
    graph.update_atom_position(c4.id, 70.0, 40.0)
    stereo_sync.refresh_stereo_descriptors(graph)
    assert graph.get_bond(double_bond.id).stereo_ez == "E"


def test_distant_priority_change_flips_cip() -> None:
    """Un cambio lejano que reordena prioridades CIP debe recalcular el centro."""
    graph = smiles_to_molgraph("F[C@H](CCl)CCCl")
    center = next(a for a in graph.atoms.values() if a.stereo_cip)
    original = center.stereo_cip
    # Cl de la rama vecina CH2Cl -> C: las ramas CH2Cl y CH2CH3 invierten orden.
    neighbor = None
    for bond in graph.bonds.values():
        if center.id not in (bond.a1_id, bond.a2_id):
            continue
        other = graph.get_atom(bond.a2_id if bond.a1_id == center.id else bond.a1_id)
        if other.element != "C":
            continue
        for bb in graph.bonds.values():
            if other.id not in (bb.a1_id, bb.a2_id):
                continue
            tip = graph.get_atom(bb.a2_id if bb.a1_id == other.id else bb.a1_id)
            if tip.element == "Cl":
                neighbor = tip
    assert neighbor is not None
    graph.update_atom_element(neighbor.id, "C")
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert report["cip_updated"] == [
        {"atom_id": center.id, "old": original, "new": "R" if original == "S" else "S"}
    ]
    assert stereo_sync.contradictions_on_load(graph) == []


def test_translation_preserves_descriptors() -> None:
    graph = smiles_to_molgraph(DICLOROBUTANO_SS)
    before = {a.id: a.stereo_cip for a in graph.atoms.values() if a.stereo_cip}
    for atom in graph.atoms.values():
        graph.update_atom_position(atom.id, atom.x + 120.0, atom.y - 75.0)
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert report["cip_updated"] == [] and report["cip_cleared"] == []
    assert {a.id: a.stereo_cip for a in graph.atoms.values() if a.stereo_cip} == before


def test_hand_drawn_without_cip_is_untouched() -> None:
    graph = MolGraph()
    a1 = graph.add_atom("C", 0.0, 0.0)
    a2 = graph.add_atom("C", 40.0, 0.0)
    a3 = graph.add_atom("Cl", 60.0, 30.0)
    a4 = graph.add_atom("C", -40.0, 30.0)
    graph.add_bond(a1.id, a2.id, order=1)
    graph.add_bond(a1.id, a3.id, order=1, style=BondStyle.WEDGE, stereo=BondStereo.UP)
    graph.add_bond(a1.id, a4.id, order=1)
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert report == {
        "cip_updated": [],
        "cip_cleared": [],
        "cip_kept_undirected": [],
        "ez_updated": [],
        "ez_cleared": [],
        "errors": [],
    }
    assert stereo_sync.contradictions_on_load(graph) == []


def test_fast_path_never_derives_without_annotations(monkeypatch) -> None:
    """Sin anotaciones no se lanza RDKit (ni worker): fast path garantizado."""

    def _boom(*args, **kwargs):
        raise AssertionError("derive_drawing_descriptors no debe llamarse sin anotaciones")

    monkeypatch.setattr(stereo_sync, "derive_drawing_descriptors", _boom)
    graph = MolGraph()
    graph.add_atom("C", 0.0, 0.0)
    stereo_sync.refresh_stereo_descriptors(graph)
    assert stereo_sync.contradictions_on_load(graph) == []


def test_cip_without_visible_wedge_is_kept() -> None:
    """Centro con stereo_cip y sin cuña: se conserva (no pérdida silenciosa)."""
    graph = smiles_to_molgraph(ALANINA)
    for bond in graph.bonds.values():
        bond.style = BondStyle.PLAIN
        bond.stereo = BondStereo.NONE
    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert report["cip_cleared"] == []
    kept = report["cip_kept_undirected"]
    assert kept
    assert all(graph.get_atom(a).stereo_cip for a in kept)


# ---------------------------------------------------------------------------
# Trampa: stereo_cip borrado + stereo_ez conservado
# ---------------------------------------------------------------------------


def _trap_graph() -> MolGraph:
    graph = smiles_to_molgraph(ALQUENO_QUIRAL)
    for atom in graph.atoms.values():
        atom.stereo_cip = None
    assert any(b.stereo_ez for b in graph.bonds.values())
    return graph


def test_trap_ez_without_cip_exports_via_worker() -> None:
    """Ruta worker aislado: ni MOL ni SMILES pueden fallar con pre-condición."""
    graph = _trap_graph()
    molblock, error = molgraph_to_molblock_isolated(graph, timeout_s=15.0)
    assert error is None and molblock
    smiles, error = molgraph_to_smiles_isolated(graph, timeout_s=15.0)
    assert error is None and smiles
    Chem.MolFromSmiles(smiles)


@pytest.mark.skipif(
    not rdkit_io._direct_rdkit_enabled(),
    reason="requiere CHEMUSON_ENABLE_DIRECT_RDKIT=1",
)
def test_trap_ez_without_cip_exports_via_direct_rdkit() -> None:
    """Ruta directa: la caché de valencias se refresca antes de rdCIPLabeler."""
    graph = _trap_graph()
    molblock = molgraph_to_molfile(graph)
    assert _exported_mol_cip(molblock)
    smiles = molgraph_to_smiles(graph)
    assert smiles
    Chem.MolFromSmiles(smiles)


# ---------------------------------------------------------------------------
# Gancho central de undo/redo (GUI offscreen)
# ---------------------------------------------------------------------------


def _load_into_canvas(canvas, graph: MolGraph) -> None:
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


def test_undo_stack_hook_updates_and_restores_cip() -> None:
    from chemuson.gui.canvas import ChemusonCanvas
    from chemuson.gui.commands.bond_commands import ChangeBondCommand

    canvas = ChemusonCanvas()
    graph = smiles_to_molgraph(DICLOROBUTANO_SS)
    _load_into_canvas(canvas, graph)
    wedged = [
        b for b in canvas.model.bonds.values()
        if b.style in (BondStyle.WEDGE, BondStyle.HASHED)
        or b.stereo in (BondStereo.UP, BondStereo.DOWN)
    ]
    assert wedged
    before = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}

    for bond in wedged:
        canvas.undo_stack.push(
            ChangeBondCommand(
                canvas.model,
                canvas,
                bond.id,
                new_style=(
                    BondStyle.HASHED if bond.style == BondStyle.WEDGE else BondStyle.WEDGE
                ),
                new_stereo=(
                    BondStereo.DOWN if bond.stereo == BondStereo.UP else BondStereo.UP
                ),
            )
        )
    after = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    assert after != before
    assert _smiles_cip(molgraph_to_smiles(canvas.model)) == _oracle_cip_from_qt_coords(
        canvas.model
    )

    for _ in range(len(wedged)):
        canvas.undo_stack.undo()
    restored = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    assert restored == before

    for _ in range(len(wedged)):
        canvas.undo_stack.redo()
    redone = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    assert redone == after


def test_move_atoms_command_syncs_descriptors() -> None:
    from chemuson.gui.canvas import ChemusonCanvas
    from chemuson.gui.commands.transform_commands import MoveAtomsCommand

    canvas = ChemusonCanvas()
    graph = smiles_to_molgraph(DICLOROBUTANO_SS)
    _load_into_canvas(canvas, graph)
    before = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}

    # Reflexión horizontal: el dibujo pasa a ser su imagen especular (como un
    # giro 180° fuera del plano sin intercambiar cuñas) y los CIP deben seguirlo.
    xs = [a.x for a in canvas.model.atoms.values()]
    cx = (min(xs) + max(xs)) / 2.0
    after = {
        atom.id: (2.0 * cx - atom.x, atom.y)
        for atom in canvas.model.atoms.values()
    }
    canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, {
        atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()
    }, after))
    moved = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}
    assert moved != before
    assert _oracle_cip_from_qt_coords(canvas.model) == _smiles_cip(
        molgraph_to_smiles(canvas.model)
    )
    canvas.undo_stack.undo()
    assert {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip} == before
