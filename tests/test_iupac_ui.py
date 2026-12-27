"""Pruebas UI para el campo de nombre IUPAC y preferencias relacionadas."""

import os

import pytest
from PyQt6.QtWidgets import QApplication, QLabel, QMessageBox


from chemuson.core.model import ChemState, MolGraph
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands import AddBondCommand
from chemuson.gui.dialogs import PreferencesDialog
from chemuson.gui.main_window import ChemusonWindow
from chemuson.gui.style import CHEMDOODLE_LIKE


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolated_config_home(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))


def _ethane_graph() -> MolGraph:
    graph = MolGraph()
    c1 = graph.add_atom("C", 0.0, 0.0)
    c2 = graph.add_atom("C", 1.0, 0.0)
    graph.add_bond(c1.id, c2.id, order=1)
    return graph


def test_canvas_analysis_uses_nombre_iupac_label() -> None:
    canvas = ChemusonCanvas()
    text = canvas._analysis_build_text(_ethane_graph(), "name")
    assert "Nombre IUPAC:" in text


def test_name_indicator_tracks_structure_changes_through_undo_redo() -> None:
    window = ChemusonWindow()
    canvas = window.canvas
    try:
        canvas.model = _ethane_graph()
        canvas.rebuild_persistence_view()
        window._update_iupac_name_indicator()
        assert window._iupac_name_label.text() == "Nombre IUPAC: ethane"

        terminal_carbon_id = max(canvas.model.atoms)
        canvas.undo_stack.push(
            AddBondCommand(
                canvas.model,
                canvas,
                terminal_carbon_id,
                None,
                new_atom_element="O",
                new_atom_pos=(2.0, 0.0),
            )
        )
        assert window._iupac_name_label.text() == "Nombre IUPAC: ethan-1-ol"

        canvas.undo_stack.undo()
        assert window._iupac_name_label.text() == "Nombre IUPAC: ethane"

        canvas.undo_stack.redo()
        assert window._iupac_name_label.text() == "Nombre IUPAC: ethan-1-ol"
    finally:
        canvas.undo_stack.setClean()
        window.close()


def test_preferences_dialog_emits_naming_options() -> None:
    dialog = PreferencesDialog(
        ChemState(),
        CHEMDOODLE_LIKE,
        update_settings={},
        naming_settings={"advanced_enabled": True, "rdkit_isolated": True},
    )
    emitted = {}

    def _capture(payload: dict) -> None:
        emitted.update(payload)

    dialog.preferences_changed.connect(_capture)
    dialog.advanced_name_checkbox.setChecked(False)
    dialog.rdkit_isolated_checkbox.setChecked(False)
    dialog._on_accept()

    assert emitted.get("name_advanced_enabled") is False
    assert emitted.get("name_rdkit_isolated") is False


def test_preferences_dialog_explains_update_delivery_modes() -> None:
    dialog = PreferencesDialog(
        ChemState(),
        CHEMDOODLE_LIKE,
        update_settings={},
        naming_settings={"advanced_enabled": True, "rdkit_isolated": True},
    )

    all_text = "\n".join(label.text() for label in dialog.findChildren(QLabel))
    assert "Buscar actualizaciones cuando esta edición lo permita" == dialog.update_enabled_checkbox.text()
    assert "Notificar antes de aplicar" == dialog.update_mode_combo.itemText(0)
    assert "Preparar en silencio cuando sea posible" == dialog.update_mode_combo.itemText(1)
    assert "auto-update real" in all_text.lower()
    assert "flatpak update io.github.pjgv333.chemuson" in all_text.lower()


def test_main_window_shows_chemname_and_approved_about_copy(monkeypatch) -> None:
    window = ChemusonWindow()
    window.canvas.model = _ethane_graph()
    window._update_iupac_name_indicator()

    assert window._iupac_name_label.text() == "Nombre IUPAC: ethane"
    annotation = window.canvas._analysis_build_text(_ethane_graph(), "name")
    assert "Nombre IUPAC: ethane" in annotation

    captured = {}

    def capture_about(_parent, title, text):
        captured["title"] = title
        captured["text"] = text

    monkeypatch.setattr(QMessageBox, "about", capture_about)
    window._on_about()
    assert captured["title"] == "Acerca de ChemUSON"
    assert (
        "ChemUSON es un editor molecular libre y de código abierto para crear, editar, "
        "visualizar y analizar estructuras químicas, diagramas y anotaciones científicas."
    ) in captured["text"]
    assert window.windowTitle() == "ChemUSON 0.3.0-beta.4 — Editor Molecular Libre"


def test_name_is_reused_only_while_the_structure_is_the_same(monkeypatch) -> None:
    from chemuson.gui.canvas import canvas_structure

    calls = []
    original = canvas_structure.iupac_name
    monkeypatch.setattr(
        canvas_structure, "iupac_name", lambda *args: calls.append(1) or original(*args)
    )
    canvas = ChemusonCanvas()
    canvas.model = _ethane_graph()
    canvas.rebuild_persistence_view()
    assert canvas.current_iupac_name() == "ethane"
    for atom in canvas.model.atoms.values():
        atom.x += 500.0
        atom.y -= 40.0
    assert canvas.current_iupac_name() == "ethane"
    assert len(calls) == 1
    bond = next(iter(canvas.model.bonds.values()))
    canvas.model.update_bond(bond.id, order=2)
    assert canvas.current_iupac_name() == "eth-1-ene"
    canvas.model.update_atom_element(bond.a1_id, "O")
    assert canvas.current_iupac_name() != "eth-1-ene"
    assert len(calls) == 3
