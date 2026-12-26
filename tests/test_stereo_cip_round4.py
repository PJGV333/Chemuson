"""Ronda 4, sección 1: CIP con el mismo algoritmo en worker y ruta directa."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest
from PyQt6.QtWidgets import QApplication, QInputDialog
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

from chemuson.chemio import rdkit_io
from chemuson.chemio.persistence import PersistenceManager
from chemuson.core.model import BondStereo, BondStyle
from chemuson.chemio._rdkit_worker import inchi_from_configuration
from chemuson.chemio.rdkit_safe import (
    molgraph_to_inchi_isolated,
    molgraph_to_molblock_isolated,
    molgraph_to_smiles_isolated,
    optimize_3d_isolated,
    smiles_to_molgraph_isolated,
)
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.bond_commands import ChangeBondCommand
from chemuson.gui.controllers import file_controller as file_controller_module
from chemuson.gui.controllers.file_controller import FileController
from chemuson.gui.controllers.template_controller import TemplateController
from chemuson.geometry3d.model import OptimizationSettings
from chemuson.geometry3d.service import conformer_3d_for_graph
from tools.stereo_oracle_round3 import independent_smiles


CASES = [
    "C[S@](=O)c1ccccc1",
    "COc1ccc2[nH]c([S@@](=O)Cc3ncc(C)c(OC)c3C)nc2c1",
    "NC(=O)C[S@](=O)C(c1ccccc1)c1ccccc1",
    "C[P@](CC)c1ccccc1",
    "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
]


def _invert_tags(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    for atom in molecule.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


ENANTIOMERS = [_invert_tags(smiles) for smiles in CASES]
ALL_CASES = CASES + ENANTIOMERS


def _reference(smiles: str):
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    rdCIPLabeler.AssignCIPLabels(molecule)
    return molecule


def _canonical(molecule) -> str:
    assert molecule is not None
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def _import_graph(smiles: str, mode: str):
    if mode == "isolated":
        graph, error = smiles_to_molgraph_isolated(smiles, timeout_s=20.0)
        assert error is None, error
        assert graph is not None
        return graph
    if not rdkit_io._direct_rdkit_enabled():
        pytest.skip("requiere CHEMUSON_ENABLE_DIRECT_RDKIT=1")
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return rdkit_io.rdkit_to_molgraph(molecule)


def _outputs(graph, mode: str) -> dict[str, str]:
    if mode == "isolated":
        smiles, smiles_error = molgraph_to_smiles_isolated(graph, timeout_s=20.0)
        molblock, mol_error = molgraph_to_molblock_isolated(graph, timeout_s=20.0)
        inchi, inchi_error = molgraph_to_inchi_isolated(graph, timeout_s=20.0)
        assert smiles_error is None, smiles_error
        assert mol_error is None, mol_error
        assert inchi_error is None, inchi_error
        return {"smiles": smiles, "mol": molblock, "inchi": inchi}

    if not rdkit_io._direct_rdkit_enabled():
        pytest.skip("requiere CHEMUSON_ENABLE_DIRECT_RDKIT=1")
    molecule, _id_map = rdkit_io.molgraph_to_rdkit_with_map(graph)
    return {
        "smiles": Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True),
        "mol": rdkit_io.molgraph_to_molfile(graph),
        "inchi": inchi_from_configuration(molecule),
    }


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("smiles", ALL_CASES)
def test_r4_cip_s_p_smiles_mol_inchi_roundtrip(mode: str, smiles: str) -> None:
    graph = _import_graph(smiles, mode)
    expected = _reference(smiles)
    outputs = _outputs(graph, mode)

    assert _canonical(Chem.MolFromSmiles(outputs["smiles"])) == _canonical(expected)
    mol_from_output = Chem.MolFromMolBlock(outputs["mol"])
    assert mol_from_output is not None
    assert _canonical(mol_from_output) == _canonical(expected)
    assert outputs["inchi"] == Chem.MolToInchi(expected)


def _canvas_with_graph(graph) -> ChemusonCanvas:
    app = QApplication.instance() or QApplication([])
    assert app is not None
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(graph)
    return canvas


def _canvas_from_smiles(smiles: str) -> ChemusonCanvas:
    app = QApplication.instance() or QApplication([])
    assert app is not None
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
    assert canvas.model.atoms
    return canvas


def _assert_graph_identity(graph, expected_smiles: str, mode: str) -> None:
    expected = _reference(expected_smiles)
    outputs = _outputs(graph, mode)
    assert _canonical(Chem.MolFromSmiles(outputs["smiles"])) == _canonical(expected)
    mol_from_output = Chem.MolFromMolBlock(outputs["mol"])
    assert mol_from_output is not None
    assert _canonical(mol_from_output) == _canonical(expected)
    assert outputs["inchi"] == Chem.MolToInchi(expected)


def _load_current_document(path: Path, canvas: ChemusonCanvas, monkeypatch) -> None:
    def unexpected_dialog(*_args, **_kwargs):
        pytest.fail("un documento actual no debe pedir resolución estereoquímica")

    monkeypatch.setattr(
        file_controller_module,
        "present_stereo_convention_reviews",
        unexpected_dialog,
    )
    monkeypatch.setattr(
        file_controller_module,
        "present_stereo_contradictions",
        unexpected_dialog,
    )
    assert FileController().load_file_into_canvas(str(path), canvas) is False


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("smiles", ALL_CASES)
def test_r4_canvas_save_reopen_copy_paste_and_wedge_edit(
    mode: str, smiles: str, tmp_path: Path, monkeypatch
) -> None:
    canvas = _canvas_from_smiles(smiles)
    try:
        _assert_graph_identity(canvas.model, smiles, mode)

        first = tmp_path / "first.cmsn"
        second = tmp_path / "second.cmsn"
        PersistenceManager.save_to_file(str(first), canvas)
        reopened = ChemusonCanvas()
        try:
            _load_current_document(first, reopened, monkeypatch)
            _assert_graph_identity(reopened.model, smiles, mode)
            PersistenceManager.save_to_file(str(second), reopened)
            reopened_again = ChemusonCanvas()
            try:
                _load_current_document(second, reopened_again, monkeypatch)
                _assert_graph_identity(reopened_again.model, smiles, mode)
            finally:
                reopened_again.close()
        finally:
            reopened.close()

        canvas.scene.clearSelection()
        for item in canvas.atom_items.values():
            item.setSelected(True)
        for item in canvas.bond_items.values():
            item.setSelected(True)
        canvas._sync_selection_from_scene()
        payload = canvas._build_selection_payload()
        assert payload is not None
        old_ids = set(canvas.model.atoms)
        canvas._paste_selection_payload(payload)
        pasted_ids = set(canvas.model.atoms) - old_ids
        assert pasted_ids
        pasted_bonds = [
            bond
            for bond in canvas.model.bonds.values()
            if bond.a1_id in pasted_ids and bond.a2_id in pasted_ids
        ]
        pasted_graph = canvas._build_selection_graph(pasted_ids, pasted_bonds)
        _assert_graph_identity(pasted_graph, smiles, mode)

        directional = [
            bond
            for bond in canvas.model.bonds.values()
            if bond.style in {BondStyle.WEDGE, BondStyle.HASHED}
            or bond.stereo in {BondStereo.UP, BondStereo.DOWN}
        ]
        assert directional
        bond = directional[0]
        new_style = (
            BondStyle.HASHED if bond.style == BondStyle.WEDGE else BondStyle.WEDGE
        )
        new_stereo = (
            BondStereo.DOWN if bond.stereo == BondStereo.UP else BondStereo.UP
        )
        canvas.undo_stack.push(
            ChangeBondCommand(
                canvas.model,
                canvas,
                bond.id,
                new_style=new_style,
                new_stereo=new_stereo,
            )
        )
        _assert_graph_identity(canvas.model, independent_smiles(canvas.model), mode)
    finally:
        canvas.close()


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("smiles", ALL_CASES)
def test_r4_saved_cip_without_wedges_uses_same_cip_algorithm(mode: str, smiles: str) -> None:
    graph = deepcopy(_import_graph(smiles, mode))
    for bond in graph.bonds.values():
        if bond.style in {BondStyle.WEDGE, BondStyle.HASHED} or bond.stereo in {
            BondStereo.UP,
            BondStereo.DOWN,
        }:
            bond.style = BondStyle.PLAIN
            bond.stereo = BondStereo.NONE
    outputs = _outputs(graph, mode)
    expected = _reference(smiles)
    assert _canonical(Chem.MolFromSmiles(outputs["smiles"])) == _canonical(expected)
    assert outputs["inchi"] == Chem.MolToInchi(expected)
    mol_from_output = Chem.MolFromMolBlock(outputs["mol"])
    assert mol_from_output is not None
    assert _canonical(mol_from_output) == _canonical(expected)


@pytest.mark.parametrize("smiles", ALL_CASES)
def test_r4_conformer_preserves_s_p_and_morphine_cip(smiles: str) -> None:
    graph = _import_graph(smiles, "isolated")
    expected = _reference(smiles)
    graph_atoms = sorted(graph.atoms.values(), key=lambda atom: atom.id)
    expected_targets = {
        str(graph_atom.id): str(expected.GetAtomWithIdx(index).GetProp("_CIPCode"))
        for index, graph_atom in enumerate(graph_atoms)
        if expected.GetAtomWithIdx(index).HasProp("_CIPCode")
    }
    result = conformer_3d_for_graph(
        graph,
        force=True,
        settings=OptimizationSettings(max_iters=30, steps_per_update=10, timeout_s=30.0),
    )
    assert result.ok, result.message
    assert result.metadata.get("stereochemistry", {}).get("atoms") == expected_targets


def test_r4_inverted_phosphorus_3d_is_rejected() -> None:
    graph = _import_graph("C[P@](CC)c1ccccc1", "isolated")
    result = conformer_3d_for_graph(
        graph,
        force=True,
        settings=OptimizationSettings(max_iters=20, steps_per_update=5, timeout_s=30.0),
    )
    assert result.ok, result.message
    center = next(atom for atom in graph.atoms.values() if atom.element == "P")
    neighbors = sorted(
        bond.a2_id if bond.a1_id == center.id else bond.a1_id
        for bond in graph.bonds.values()
        if center.id in (bond.a1_id, bond.a2_id)
    )
    coordinates = dict(result.atom_positions)
    coordinates[neighbors[0]], coordinates[neighbors[1]] = (
        coordinates[neighbors[1]],
        coordinates[neighbors[0]],
    )
    optimized, _metadata, error = optimize_3d_isolated(
        graph,
        coordinates=coordinates,
        max_iters=5,
        steps_per_update=5,
        timeout_s=30.0,
    )
    assert optimized is None
    assert error is not None
    assert error.startswith(f"stereochemistry_inversion:atom:{center.id}:")
