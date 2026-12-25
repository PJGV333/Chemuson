"""Ronda 3: los descriptores sobreviven a las rutas reales de inserción.

Las pruebas usan `TemplateController.on_import_smiles`,
`FileController.load_file_into_canvas`, `_insert_molgraph(_at)` y el
portapapeles del lienzo; no copian un grafo ya insertado al modelo.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest
from PyQt6.QtCore import QPointF
from PyQt6.QtWidgets import QInputDialog
from rdkit import Chem
from rdkit.Chem import AllChem

from chemuson.chemio.rdkit_io import (
    molfile_to_molgraph,
    molgraph_to_molfile,
    molgraph_to_smiles,
    smiles_to_molgraph,
)
from chemuson.chemname import iupac_name
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.controllers.file_controller import FileController
from chemuson.gui.controllers.template_controller import TemplateController


FUMARIC = r"O=C(O)/C=C/C(=O)O"
MALEIC = r"O=C(O)/C=C\C(=O)O"
CHIRAL_ALKENE = "C/C=C/[C@@H](C)O"
TIGLIC = r"C/C=C(\C)C(=O)O"


def _cip(graph) -> dict[int, str]:
    return {
        int(atom.id): str(atom.stereo_cip)
        for atom in graph.atoms.values()
        if getattr(atom, "stereo_cip", None)
    }


def _ez(graph) -> dict[int, str]:
    return {
        int(bond.id): str(bond.stereo_ez)
        for bond in graph.bonds.values()
        if getattr(bond, "stereo_ez", None)
    }


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def _assert_same_chemical_identity(graph, expected_smiles: str) -> None:
    expected = _canonical(expected_smiles)
    exported_smiles = molgraph_to_smiles(graph)
    assert _canonical(exported_smiles) == expected
    molblock = molgraph_to_molfile(graph)
    molecule = Chem.MolFromMolBlock(molblock)
    assert molecule is not None
    assert Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True) == expected


def _import_smiles_through_controller(smiles: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    controller = TemplateController()
    context = SimpleNamespace(
        parent=None,
        canvas=canvas,
        template_library=None,
        show_status=lambda _message: None,
        refresh_template_views=lambda: None,
        insert_template=lambda _label, _graph: None,
    )
    original = QInputDialog.getText
    QInputDialog.getText = staticmethod(lambda *_args, **_kwargs: (smiles, True))
    try:
        controller.on_import_smiles(context)
    finally:
        QInputDialog.getText = original
    return canvas


def _import_mol_through_controller(smiles: str, tmp_path: Path) -> ChemusonCanvas:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    AllChem.Compute2DCoords(molecule)
    Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)
    path = tmp_path / "import.mol"
    path.write_text(Chem.MolToMolBlock(molecule), encoding="utf-8")
    canvas = ChemusonCanvas()
    FileController().load_file_into_canvas(str(path), canvas)
    return canvas


@pytest.mark.parametrize("smiles", [FUMARIC, MALEIC, CHIRAL_ALKENE])
def test_smiles_ui_insert_preserves_descriptors_and_identity(smiles: str) -> None:
    canvas = _import_smiles_through_controller(smiles)
    source = smiles_to_molgraph(smiles)
    assert _cip(canvas.model) == _cip(source)
    assert _ez(canvas.model) == _ez(source)
    _assert_same_chemical_identity(canvas.model, smiles)


@pytest.mark.parametrize("smiles", [FUMARIC, MALEIC, CHIRAL_ALKENE])
def test_mol_file_ui_insert_preserves_descriptors_and_identity(
    smiles: str, tmp_path: Path
) -> None:
    canvas = _import_mol_through_controller(smiles, tmp_path)
    source = molfile_to_molgraph(
        Chem.MolToMolBlock(Chem.MolFromSmiles(smiles))
    )
    assert _cip(canvas.model) == _cip(source)
    assert _ez(canvas.model) == _ez(source)
    _assert_same_chemical_identity(canvas.model, smiles)


@pytest.mark.parametrize("at", [False, True])
def test_insert_macro_undo_redo_restores_all_descriptors(at: bool) -> None:
    source = smiles_to_molgraph(CHIRAL_ALKENE)
    canvas = ChemusonCanvas()
    if at:
        canvas._insert_molgraph_at(source, QPointF(400.0, 400.0))
    else:
        canvas._insert_molgraph(source)
    expected_cip, expected_ez = _cip(canvas.model), _ez(canvas.model)
    assert expected_cip and expected_ez

    canvas.undo_stack.undo()
    assert not canvas.model.atoms
    canvas.undo_stack.redo()
    assert _cip(canvas.model) == expected_cip
    assert _ez(canvas.model) == expected_ez


def test_selection_payload_and_paste_keep_atom_and_bond_descriptors() -> None:
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(smiles_to_molgraph(CHIRAL_ALKENE))
    canvas.scene.clearSelection()
    for item in canvas.atom_items.values():
        item.setSelected(True)
    for item in canvas.bond_items.values():
        item.setSelected(True)
    canvas._sync_selection_from_scene()
    payload = canvas._build_selection_payload()
    assert payload is not None
    assert any(atom.get("stereo_cip") for atom in payload["atoms"])
    assert any(bond.get("stereo_ez") for bond in payload["bonds"])

    expected_cip, expected_ez = _cip(canvas.model), _ez(canvas.model)
    canvas._paste_selection_payload(payload)
    # La copia pegada es un componente nuevo; sus descriptores no pueden perderse.
    pasted = [atom for atom in canvas.model.atoms.values() if atom.id > max(expected_cip)]
    assert pasted
    assert any(atom.stereo_cip for atom in pasted)
    assert any(bond.stereo_ez for bond in canvas.model.bonds.values() if bond.id > max(expected_ez))


def test_template_roundtrip_insert_keeps_descriptors() -> None:
    from chemuson.gui.template_library import TemplateLibrary

    source = smiles_to_molgraph(CHIRAL_ALKENE)
    library = TemplateLibrary(Path("/tmp/chemuson-r3-template-test.json"))
    template = library.add_template_from_graph("Quiral", "Usuario", source)
    graph = library.graph_from_template(template["id"])
    canvas = ChemusonCanvas()
    canvas._insert_molgraph_at(graph, QPointF(400.0, 400.0))
    assert _cip(canvas.model) == _cip(source)
    assert _ez(canvas.model) == _ez(source)


@pytest.mark.parametrize(
    ("smiles", "name_token"),
    [(FUMARIC, "(2E)"), (MALEIC, "(2Z)"), (CHIRAL_ALKENE, "(2R,3E)")],
)
def test_name_keeps_configuration_after_ui_insert(smiles: str, name_token: str) -> None:
    canvas = _import_smiles_through_controller(smiles)
    assert name_token in iupac_name(canvas.model)


def test_tiglic_acid_remains_exportable_after_descriptor_transfer() -> None:
    canvas = _import_smiles_through_controller(TIGLIC)
    assert _ez(canvas.model), "el E/Z importado debe llegar al lienzo"
    _assert_same_chemical_identity(canvas.model, TIGLIC)
