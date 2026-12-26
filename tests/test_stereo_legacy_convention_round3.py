"""Ronda 3: convención Y y resolución de componentes heredadas.

Las pruebas usan los documentos reales generados desde 94d13645. El oráculo
independiente construye un MOL con RDKit directamente desde las coordenadas Qt
(invirtiendo Y), sin llamar a las funciones de exportación corregidas.
"""

from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

from PyQt6.QtWidgets import QApplication, QLabel, QWidget
from rdkit import Chem

from chemuson.chemio.persistence import PersistenceManager
from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.controllers import file_controller as file_controller_module
from chemuson.gui.controllers.file_controller import FileController
from chemuson.gui.controllers.recovery_controller import RecoveryController
from chemuson.gui.stereo_resolution import (
    _build_legacy_convention_dialog,
    register_legacy_stereo_reviews,
)


FIXTURES = Path(__file__).parent / "fixtures"
BASE_SMILES = FIXTURES / "cmsn_r3_base_smiles.cmsn"
BASE_MOL = FIXTURES / "cmsn_r3_base_mol.cmsn"
BASE_HAND = FIXTURES / "cmsn_r3_base_handdrawn.cmsn"
CURRENT_CONVENTION = "chemuson_qt_y_down_v1"


def _app():
    return QApplication.instance() or QApplication([])


def _cip(graph):
    return {
        atom.id: atom.stereo_cip
        for atom in graph.atoms.values()
        if getattr(atom, "stereo_cip", None)
    }


def _independent_cip(graph):
    """R/S desde coordenadas Qt, sin usar ChemIO ni stereo_sync.

    Se construye un RWMol con Y química = -Y Qt, se escribe un MOL y se
    vuelve a leer con RDKit. Así la prueba no hereda la corrección de Y que
    se está evaluando.
    """
    rw = Chem.RWMol()
    id_map = {}
    for atom in sorted(graph.atoms.values(), key=lambda item: item.id):
        rd_atom = Chem.Atom(atom.element)
        rd_atom.SetFormalCharge(int(getattr(atom, "charge", 0) or 0))
        id_map[atom.id] = rw.AddAtom(rd_atom)
    for bond in sorted(graph.bonds.values(), key=lambda item: item.id):
        rw.AddBond(id_map[bond.a1_id], id_map[bond.a2_id], Chem.BondType.DOUBLE if bond.order == 2 else Chem.BondType.SINGLE)
        rd_bond = rw.GetBondBetweenAtoms(id_map[bond.a1_id], id_map[bond.a2_id])
        style = getattr(getattr(bond, "style", None), "value", getattr(bond, "style", ""))
        stereo = getattr(getattr(bond, "stereo", None), "value", getattr(bond, "stereo", ""))
        if style == "wedge" or stereo == "up":
            rd_bond.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif style == "hashed" or stereo == "down":
            rd_bond.SetBondDir(Chem.BondDir.BEGINDASH)
    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(False)
    for atom in graph.atoms.values():
        conf.SetAtomPosition(id_map[atom.id], (atom.x, -atom.y, 0.0))
    mol.AddConformer(conf, assignId=True)
    # El MOL escrito/ leído es el oráculo; no se usa molgraph_to_molfile.
    parsed = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)
    assert parsed is not None
    Chem.AssignStereochemistry(parsed, cleanIt=True, force=True)
    from rdkit.Chem import rdCIPLabeler

    rdCIPLabeler.AssignCIPLabels(parsed)
    # Los índices RDKit siguen el orden sorted(átomos), igual que id_map.
    ordered_ids = sorted(graph.atoms)
    return {
        atom_id: parsed.GetAtomWithIdx(index).GetProp("_CIPCode")
        for index, atom_id in enumerate(ordered_ids)
        if parsed.GetAtomWithIdx(index).HasProp("_CIPCode")
    }


def _load(path: Path, canvas: ChemusonCanvas) -> bool:
    return FileController().load_file_into_canvas(str(path), canvas)


def _review_recorder(monkeypatch, choices):
    calls = []

    def fake(parent, canvas, reviews):
        calls.append(deepcopy(reviews))
        return list(choices[: len(reviews)])

    monkeypatch.setattr(
        file_controller_module,
        "present_stereo_convention_reviews",
        fake,
        raising=False,
    )
    return calls


def _mixed_document() -> dict:
    """Dos componentes heredadas, con IDs disjas y sin marcador."""
    first = json.loads(BASE_SMILES.read_text(encoding="utf-8"))
    second = json.loads(BASE_HAND.read_text(encoding="utf-8"))
    offset = 100
    atoms = deepcopy(first["model"]["atoms"])
    bonds = deepcopy(first["model"]["bonds"])
    for atom in second["model"]["atoms"]:
        atom = deepcopy(atom)
        atom["id"] += offset
        atom["x"] += 500.0
        atoms.append(atom)
    for bond in second["model"]["bonds"]:
        bond = deepcopy(bond)
        bond["id"] += offset
        bond["a1_id"] += offset
        bond["a2_id"] += offset
        bonds.append(bond)
    return {
        "application": "Chemuson",
        "version": "0.1.0",
        "model": {
            "atoms": atoms,
            "bonds": bonds,
            "_next_atom_id": max(a["id"] for a in atoms) + 1,
            "_next_bond_id": max(b["id"] for b in bonds) + 1,
        },
        "canvas": deepcopy(first.get("canvas", {})),
    }


def test_current_document_gets_explicit_convention_without_version_change() -> None:
    _app()
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(smiles_to_molgraph("C[C@H](Cl)[C@H](C)Cl"))
    data = PersistenceManager.save_to_dict(canvas)
    assert PersistenceManager.VERSION == "0.1.0"
    assert data.get("stereo_convention") == CURRENT_CONVENTION
    canvas.close()


def test_legacy_smiles_requires_reflect_choice_and_preserves_wedges(monkeypatch) -> None:
    _app()
    canvas = ChemusonCanvas()
    before = json.loads(BASE_SMILES.read_text(encoding="utf-8"))
    # Coordenadas y estilos se comparan con el JSON real, no con una copia
    # modificada por la carga.
    original_atoms = {a["id"]: (a["x"], a["y"]) for a in before["model"]["atoms"]}
    original_bonds = {
        b["id"]: (b["style"], b["stereo"])
        for b in before["model"]["bonds"]
    }
    calls = _review_recorder(monkeypatch, ["reflect"])
    resolved = _load(BASE_SMILES, canvas)
    assert resolved is True
    assert len(calls) == 1
    assert len(calls[0]) == 1
    assert calls[0][0]["kind"] == "legacy_convention"
    assert canvas.stereo_convention == CURRENT_CONVENTION
    assert not canvas.stereo_pending_reviews
    for atom in canvas.model.atoms.values():
        old_x, old_y = original_atoms[atom.id]
        assert atom.x == old_x
        assert atom.y != old_y
    for bond in canvas.model.bonds.values():
        assert (bond.style.value, bond.stereo.value) == original_bonds[bond.id]
    assert _cip(canvas.model) == _independent_cip(canvas.model)
    assert sorted(_cip(canvas.model).values()) == ["S", "S"]
    canvas.close()


def test_legacy_handdrawn_can_keep_drawing_and_derives_cip(monkeypatch) -> None:
    _app()
    canvas = ChemusonCanvas()
    before = json.loads(BASE_HAND.read_text(encoding="utf-8"))
    original_atoms = {a["id"]: (a["x"], a["y"]) for a in before["model"]["atoms"]}
    _review_recorder(monkeypatch, ["keep"])
    assert _load(BASE_HAND, canvas) is True
    assert all(
        (atom.x, atom.y) == original_atoms[atom.id]
        for atom in canvas.model.atoms.values()
    )
    assert _cip(canvas.model) == _independent_cip(canvas.model)
    assert sorted(_cip(canvas.model).values()) == ["R", "R"]
    assert canvas.stereo_convention == CURRENT_CONVENTION
    canvas.close()


def test_pending_survives_save_reopen_and_suppresses_convention_marker(monkeypatch, tmp_path: Path) -> None:
    _app()
    canvas = ChemusonCanvas()
    _review_recorder(monkeypatch, ["defer"])
    assert _load(BASE_SMILES, canvas) is False
    assert canvas.stereo_pending_reviews
    data = PersistenceManager.save_to_dict(canvas)
    assert "stereo_convention" not in data
    assert data.get("stereo_pending")
    target = tmp_path / "pending.cmsn"
    PersistenceManager.save_to_file(str(target), canvas)

    reopened = ChemusonCanvas()
    calls = _review_recorder(monkeypatch, ["defer"])
    assert _load(target, reopened) is False
    assert calls and calls[0]
    assert reopened.stereo_pending_reviews
    assert "stereo_convention" not in PersistenceManager.save_to_dict(reopened)
    canvas.close()
    reopened.close()


def test_mixed_document_is_resolved_per_component(monkeypatch, tmp_path: Path) -> None:
    _app()
    path = tmp_path / "mixed-legacy.cmsn"
    path.write_text(json.dumps(_mixed_document()), encoding="utf-8")
    canvas = ChemusonCanvas()
    before = _mixed_document()
    original_atoms = {a["id"]: (a["x"], a["y"]) for a in before["model"]["atoms"]}
    calls = _review_recorder(monkeypatch, ["keep", "reflect"])
    assert _load(path, canvas) is True
    assert len(calls) == 1
    assert len(calls[0]) == 2
    assert canvas.stereo_pending_reviews == []
    assert canvas.stereo_convention == CURRENT_CONVENTION
    # La primera componente se conserva; la segunda se refleja.
    assert all(
        (atom.x, atom.y) == original_atoms[atom.id]
        for atom in canvas.model.atoms.values()
        if atom.id < 100
    )
    assert all(
        atom.y != original_atoms[atom.id][1]
        for atom in canvas.model.atoms.values()
        if atom.id >= 100
    )
    assert _cip(canvas.model) == _independent_cip(canvas.model)
    canvas.close()


def test_open_does_not_overwrite_legacy_file_when_deferred(monkeypatch, tmp_path: Path) -> None:
    _app()
    path = tmp_path / "legacy.cmsn"
    original_bytes = BASE_SMILES.read_bytes()
    path.write_bytes(original_bytes)
    canvas = ChemusonCanvas()
    _review_recorder(monkeypatch, ["defer"])
    assert _load(path, canvas) is False
    assert path.read_bytes() == original_bytes
    canvas.close()


def test_recovery_uses_legacy_review_and_keeps_pending(monkeypatch) -> None:
    _app()
    canvas = ChemusonCanvas()
    window = SimpleNamespace(
        _create_document_tab=lambda make_current=True: canvas,
        _apply_toolbar_defaults_to_canvas=lambda _canvas: None,
        tabs=SimpleNamespace(setCurrentWidget=lambda _canvas: None, count=lambda: 1),
        _set_canvas_file_path=lambda _canvas, _path: None,
        _set_active_canvas=lambda _canvas: None,
        _update_total_charge_indicator=lambda: None,
    )
    from chemuson.gui.controllers import recovery_controller as recovery_module

    calls = []
    monkeypatch.setattr(
        recovery_module,
        "present_stereo_convention_reviews",
        lambda _parent, _canvas, reviews: calls.append(reviews) or ["defer"] * len(reviews),
    )
    original = BASE_SMILES.read_bytes()
    assert RecoveryController().open_autosave_document(window, str(BASE_SMILES))
    assert calls and canvas.stereo_pending_reviews
    assert "stereo_convention" not in PersistenceManager.save_to_dict(canvas)
    assert BASE_SMILES.read_bytes() == original
    canvas.close()


def test_branch_document_without_marker_is_still_ambiguous(monkeypatch, tmp_path: Path) -> None:
    _app()
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(smiles_to_molgraph("C[C@H](Cl)[C@H](C)Cl"))
    data = PersistenceManager.save_to_dict(canvas)
    assert data.get("stereo_convention") == CURRENT_CONVENTION
    data.pop("stereo_convention")
    path = tmp_path / "branch-before-marker.cmsn"
    path.write_text(json.dumps(data), encoding="utf-8")
    reopened = ChemusonCanvas()
    calls = _review_recorder(monkeypatch, ["keep"])
    assert _load(path, reopened) is True
    assert calls and calls[0][0]["kind"] == "legacy_convention"
    assert reopened.stereo_convention == CURRENT_CONVENTION
    canvas.close()
    reopened.close()


def test_legacy_dialog_shows_two_previews_and_rs_for_both_options() -> None:
    _app()
    canvas = ChemusonCanvas()
    PersistenceManager.load_from_file(str(BASE_SMILES), canvas)
    reviews = register_legacy_stereo_reviews(canvas)
    assert len(reviews) == 1
    parent = QWidget()
    dialog, _choice = _build_legacy_convention_dialog(parent, canvas, reviews[0])
    # Ronda 4: las vistas son `MoleculePreview` y los centros llevan letra; se
    # sigue exigiendo una estructura y un R/S calculado por cada opción.
    assert set(dialog.previews) == {"keep", "reflect"}
    shown = {
        key: dialog.findChild(QLabel, f"configuration_{key}").text()
        for key in ("keep", "reflect")
    }
    for key, side in (("keep", "current"), ("reflect", "reflected")):
        values = list(reviews[0][side]["cip"].values())
        assert values and all(f"(C) {value}" in shown[key] for value in values)
    assert shown["keep"] != shown["reflect"]
    dialog.close()
    parent.close()
    canvas.close()


def test_pending_contradictions_are_serialized_and_restored() -> None:
    _app()
    canvas = ChemusonCanvas()
    pending = PersistenceManager.load_from_file(
        str(FIXTURES / "cmsn_beta4_dichlorobutane.cmsn"), canvas
    )
    assert pending
    canvas.stereo_pending_contradictions = pending
    data = PersistenceManager.save_to_dict(canvas)
    assert "stereo_convention" not in data
    assert data["stereo_pending_contradictions"] == pending
    reopened = ChemusonCanvas()
    PersistenceManager.load_from_dict(data, reopened)
    assert reopened.stereo_pending_contradictions == pending
    canvas.close()
    reopened.close()


def test_resolution_is_undoable_and_redo_restores_reflected_state(monkeypatch) -> None:
    _app()
    canvas = ChemusonCanvas()
    before = json.loads(BASE_SMILES.read_text(encoding="utf-8"))
    original_atoms = {a["id"]: (a["x"], a["y"]) for a in before["model"]["atoms"]}
    _review_recorder(monkeypatch, ["reflect"])
    assert _load(BASE_SMILES, canvas) is True
    reflected = {atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()}
    reflected_cip = _cip(canvas.model)
    canvas.undo_stack.undo()
    assert {atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()} == original_atoms
    assert _cip(canvas.model) == {}
    assert canvas.stereo_pending_reviews
    canvas.undo_stack.redo()
    assert {atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()} == reflected
    assert _cip(canvas.model) == reflected_cip
    assert canvas.stereo_pending_reviews == []
    canvas.close()
