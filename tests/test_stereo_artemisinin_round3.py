"""Distinción entre derivación imposible y contradicción real (ronda 3)."""

from __future__ import annotations

from PyQt6.QtCore import QPointF
from PyQt6.QtWidgets import QApplication, QWidget

from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.chemio.stereo_sync import connected_components, contradictions_on_load
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.stereo_resolution import (
    _build_contradiction_box,
    apply_stereo_resolution,
)


ARTEMISININ = "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@@]23OO4"
ALANINE = "C[C@H](N)C(=O)O"


def _app():
    return QApplication.instance() or QApplication([])


def test_artemisinin_smiles_does_not_invent_a_contradiction() -> None:
    # Con el SMILES proporcionado no se reproduce drawn=None: ambos modos
    # derivan los mismos CIP. Este caso debe seguir siendo silencioso.
    graph = smiles_to_molgraph(ARTEMISININ)
    assert contradictions_on_load(graph) == []


def test_none_drawn_does_not_blame_beta4_or_offer_reflect() -> None:
    _app()
    parent = QWidget()
    box, _choice = _build_contradiction_box(parent, [{
        "kind": "cip", "id": 2, "saved": "R", "drawn": None,
    }])
    labels = {
        button.text()
        for button in box.findChildren(QWidget)
        if hasattr(button, "text")
    }
    assert "Conservar descriptor y reflejar dibujo" not in labels
    assert "fue guardado con una versión anterior" not in box.text()
    assert "no se puede concluir" in box.text()
    parent.close()


def test_reflect_only_applies_to_components_with_derivable_drawn_value() -> None:
    _app()
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(smiles_to_molgraph(ALANINE))
    first_ids = set(canvas.model.atoms)
    canvas._insert_molgraph_at(smiles_to_molgraph(ALANINE), QPointF(700.0, 300.0))
    components = connected_components(canvas.model)
    first = next(component for component in components if component & first_ids)
    second = next(component for component in components if not component & first_ids)
    first_atom = next(canvas.model.atoms[item] for item in first if canvas.model.atoms[item].stereo_cip)
    second_atom = next(canvas.model.atoms[item] for item in second if canvas.model.atoms[item].stereo_cip)
    before = {atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()}
    entries = [
        {
            "kind": "cip", "id": first_atom.id, "saved": first_atom.stereo_cip,
            "drawn": "S" if first_atom.stereo_cip == "R" else "R",
        },
        {
            "kind": "cip", "id": second_atom.id, "saved": second_atom.stereo_cip,
            "drawn": None,
        },
    ]
    assert apply_stereo_resolution(canvas, entries, "reflect") is True
    after = {atom.id: (atom.x, atom.y) for atom in canvas.model.atoms.values()}
    assert any(after[item] != before[item] for item in first)
    assert all(after[item] == before[item] for item in second)
    canvas.close()
