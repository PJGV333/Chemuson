"""Matriz origen × versión × salida con oráculo RDKit independiente."""

from __future__ import annotations

from pathlib import Path

import pytest
from PyQt6.QtWidgets import QApplication, QInputDialog
from rdkit import Chem
from rdkit.Chem import AllChem

from chemuson.chemio.rdkit_io import molgraph_to_molfile, molgraph_to_smiles
from chemuson.chemname import iupac_name
from chemuson.core.model import BondStereo, BondStyle
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands import AddAtomCommand, AddBondCommand
from chemuson.gui.controllers import file_controller as file_controller_module
from chemuson.gui.controllers.file_controller import FileController
from chemuson.gui.controllers.template_controller import TemplateController
from tools.stereo_oracle_round3 import (
    canonical_smiles,
    independent_cip,
    independent_smiles,
    molblock_identity,
)


FIXTURES = Path(__file__).parent / "fixtures"
SOURCE = "C[C@H](Cl)[C@H](C)Cl"  # S,S
INVERTED = "C[C@@H](Cl)[C@@H](C)Cl"  # R,R


def _app():
    return QApplication.instance() or QApplication([])


def _current_smiles_canvas(smiles: str) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    controller = TemplateController()
    from types import SimpleNamespace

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


def _current_mol_canvas(smiles: str, tmp_path: Path) -> ChemusonCanvas:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    AllChem.Compute2DCoords(molecule)
    Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)
    path = tmp_path / "import.mol"
    path.write_text(Chem.MolToMolBlock(molecule), encoding="utf-8")
    canvas = ChemusonCanvas()
    FileController().load_file_into_canvas(str(path), canvas)
    return canvas


def _current_manual_canvas() -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    specs = [
        ("C", 100.0, 120.0, False),
        ("C", 134.64, 100.0, False),
        ("C", 169.28, 120.0, False),
        ("C", 203.92, 100.0, False),
        ("Cl", 134.64, 60.0, True),
        ("Cl", 169.28, 160.0, True),
    ]
    canvas.undo_stack.beginMacro("Dibujo manual actual R3")
    ids = []
    for element, x, y, explicit in specs:
        command = AddAtomCommand(
            canvas.model, canvas, element, x, y,
            is_explicit=explicit, auto_hydrogens=False,
        )
        canvas.undo_stack.push(command)
        ids.append(command.atom_id)
    for a, b in ((0, 1), (1, 2), (2, 3)):
        canvas.undo_stack.push(AddBondCommand(canvas.model, canvas, ids[a], ids[b], 1))
    canvas.undo_stack.push(AddBondCommand(
        canvas.model, canvas, ids[1], ids[4], 1,
        style=BondStyle.WEDGE, stereo=BondStereo.UP,
    ))
    canvas.undo_stack.push(AddBondCommand(
        canvas.model, canvas, ids[2], ids[5], 1,
        style=BondStyle.WEDGE, stereo=BondStereo.UP,
    ))
    canvas.undo_stack.endMacro()
    return canvas


def _canvas(origin: str, version: str, tmp_path: Path, monkeypatch):
    _app()
    if version == "actual":
        if origin == "smiles":
            return _current_smiles_canvas(SOURCE)
        if origin == "mol":
            return _current_mol_canvas(SOURCE, tmp_path)
        return _current_manual_canvas()

    filename = {"smiles": "cmsn_r3_base_smiles.cmsn", "mol": "cmsn_r3_base_mol.cmsn", "manual": "cmsn_r3_base_handdrawn.cmsn"}[origin]
    choice = "keep" if origin == "manual" else "reflect"
    monkeypatch.setattr(
        file_controller_module,
        "present_stereo_convention_reviews",
        lambda _parent, _canvas, reviews: [choice] * len(reviews),
    )
    canvas = ChemusonCanvas()
    assert FileController().load_file_into_canvas(str(FIXTURES / filename), canvas)
    return canvas


@pytest.mark.parametrize("origin", ["manual", "smiles", "mol"])
@pytest.mark.parametrize("version", ["beta4", "actual"])
def test_origin_version_output_matrix(origin: str, version: str, tmp_path: Path, monkeypatch) -> None:
    canvas = _canvas(origin, version, tmp_path, monkeypatch)
    # El dibujo manual conserva su R,R; las importaciones beta.4 se reflejan
    # para recuperar el S,S de su SMILES/MOL de origen.
    expected_cip = "R,R" if origin == "manual" else "S,S"
    expected_smiles = INVERTED if expected_cip == "R,R" else SOURCE
    expected_name = "(2R,3R)" if expected_cip == "R,R" else "(2S,3S)"

    # Salida dibujo: oráculo desde coordenadas Qt, no derive_drawing_descriptors.
    assert sorted(independent_cip(canvas.model).values()) == expected_cip.split(",")
    assert canonical_smiles(independent_smiles(canvas.model)) == canonical_smiles(expected_smiles)

    # Salida MOL y SMILES: ambos se comparan con el mismo oráculo químico.
    assert canonical_smiles(molblock_identity(molgraph_to_molfile(canvas.model))) == canonical_smiles(expected_smiles)
    assert canonical_smiles(molgraph_to_smiles(canvas.model)) == canonical_smiles(expected_smiles)

    # Salida nombre IUPAC.
    assert expected_name in iupac_name(canvas.model)
    canvas.close()
