"""Ronda 4, secciones 4d y 4e: lo que sale de ChemUSON y los fallos de RDKit."""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

pytest.importorskip("rdkit")

from PyQt6.QtCore import QPointF  # noqa: E402
from PyQt6.QtWidgets import QApplication, QFileDialog, QMessageBox  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.chemio.persistence import PersistenceManager  # noqa: E402
from chemuson.chemio.rdkit_safe import smiles_to_molgraph_isolated  # noqa: E402
from chemuson.core.model import BondStereo, BondStyle  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402
from chemuson.gui.editor2d.selection.selection_clipboard import (  # noqa: E402
    MIME_MDL_MOLFILE,
    MIME_SELECTION,
)
from chemuson.gui.commands.bond_commands import ChangeBondCommand  # noqa: E402
from chemuson.gui.commands.transform_commands import MoveAtomsCommand  # noqa: E402
from chemuson.gui import stereo_export  # noqa: E402
from chemuson.gui.controllers.export_controller import ExportController  # noqa: E402
from chemuson.gui.controllers.file_controller import FileController  # noqa: E402
from chemuson.gui.controllers.template_controller import TemplateController  # noqa: E402

LACTIC = "C[C@@H](C(=O)O)O"
FLIP = {"R": "S", "S": "R", "E": "Z", "Z": "E"}


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def warnings(monkeypatch):
    """Diálogos mostrados; ninguno llega a abrirse. Se responde «exportar»."""
    shown: list[str] = []

    def ask(_parent, concerns, _format_name):
        shown.append("\n\n".join([*concerns.paragraphs, concerns.details]))
        return "export"

    monkeypatch.setattr(stereo_export, "ask_about_export", ask)
    monkeypatch.setattr(QMessageBox, "warning", staticmethod(lambda *args: shown.append(args[2])))
    return shown


@pytest.fixture
def broken_rdkit(monkeypatch):
    """`fail()` hace fallar la derivación; `restore()` la recupera; cuenta intentos."""
    original = stereo_sync.derive_drawing_descriptors
    state = SimpleNamespace(down=False, calls=0)

    def derive(graph, details=None):
        state.calls += 1
        if state.down:
            return {}, {}, "drawing_stereo_extract_failed:timeout"
        return original(graph, details)

    monkeypatch.setattr(stereo_sync, "derive_drawing_descriptors", derive)
    state.fail = lambda: setattr(state, "down", True)
    state.restore = lambda: setattr(state, "down", False)
    return state


def _canvas(*smiles) -> ChemusonCanvas:
    """Una molécula por SMILES, separadas en horizontal."""
    canvas = ChemusonCanvas()
    canvas.messages = []
    canvas._show_status_message = lambda text, *_a: canvas.messages.append(text) if text else None
    for index, item in enumerate(smiles):
        graph, error = smiles_to_molgraph_isolated(item)
        assert error is None
        canvas._insert_molgraph_at(graph, QPointF(400.0 * index, 300.0))
    canvas.messages.clear()
    return canvas


def _molecules(canvas):
    return stereo_sync.connected_components(canvas.model)


def _select(canvas, atom_ids) -> None:
    canvas.scene.clearSelection()
    for atom_id in atom_ids:
        canvas.atom_items[atom_id].setSelected(True)
    for bond_id, item in canvas.bond_items.items():
        if canvas.model.bonds[bond_id].a1_id in atom_ids:
            item.setSelected(True)
    canvas._sync_selection_from_scene()


def _center(canvas, atom_ids=None):
    return next(
        atom for atom in canvas.model.atoms.values()
        if atom.stereo_cip and (atom_ids is None or atom.id in atom_ids)
    )


def _spoil(canvas, atom_ids, problem) -> None:
    if problem == "revisión pendiente":
        wedge_atoms = stereo_sync.atoms_with_own_wedge(canvas.model) & atom_ids
        canvas.stereo_pending_reviews = [
            stereo_sync._convention_review(canvas.model, atom_ids, wedge_atoms)
        ]
        canvas.stereo_convention = None
    elif problem == "CIP":
        center = _center(canvas, atom_ids)
        center.stereo_cip = FLIP[center.stereo_cip]
    elif problem == "E/Z":
        bond = next(b for b in canvas.model.bonds.values() if b.stereo_ez and b.a1_id in atom_ids)
        bond.stereo_ez = FLIP[bond.stereo_ez]


def _context(canvas, statuses=None):
    return SimpleNamespace(
        parent=None, canvas=canvas,
        show_status=(statuses if statuses is not None else []).append,
    )


# --- 4d: avisos --------------------------------------------------------------


def _transfer(route, canvas, tmp_path, monkeypatch) -> None:
    target = tmp_path / "salida"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *_a, **_k: (str(target), "")))
    if route in {"smiles", "molfile", "inchi", "cml"}:
        FileController().copy_as(_context(canvas), route)
        assert QApplication.clipboard().text()
    elif route == "exportar SMILES":
        controller = TemplateController()
        monkeypatch.setattr(controller, "_start_smiles_export_job", lambda *_args: None)
        controller.on_export_smiles(_context(canvas))
    elif route == "exportar CML":
        window = SimpleNamespace(
            canvas=canvas, statusBar=lambda: SimpleNamespace(showMessage=lambda _text: None)
        )
        ExportController().export(window, "cml")


ROUTES = ["smiles", "molfile", "inchi", "cml", "exportar SMILES", "exportar CML"]


@pytest.mark.parametrize("problem", ["coherente", "revisión pendiente", "CIP", "E/Z", "fallo técnico"])
@pytest.mark.parametrize("route", ROUTES)
def test_r4s4_every_chemical_route_warns_once(
    route, problem, warnings, broken_rdkit, tmp_path, monkeypatch
) -> None:
    canvas = _canvas("C[C@@H](O)/C=C/C" if problem == "E/Z" else LACTIC)
    _spoil(canvas, frozenset(canvas.model.atoms), problem)
    if problem == "fallo técnico":
        broken_rdkit.fail()
    _transfer(route, canvas, tmp_path, monkeypatch)
    assert len(warnings) == (problem != "coherente")


@pytest.mark.parametrize("route", ["smiles", "inchi", "exportar SMILES", "exportar CML", "Ctrl+C"])
@pytest.mark.parametrize("problem", ["revisión pendiente", "CIP"])
def test_r4s4_the_warning_is_about_what_is_transferred(
    problem, route, warnings, tmp_path, monkeypatch
) -> None:
    canvas = _canvas(LACTIC, LACTIC)
    clean, spoiled = _molecules(canvas)
    _spoil(canvas, spoiled, problem)
    for atom_ids, expected in ((clean, 0), (spoiled, 1)):
        _select(canvas, atom_ids)
        warnings.clear()
        canvas.messages.clear()
        if route == "Ctrl+C":
            canvas.copy_to_clipboard()
            assert (len(canvas.messages), warnings) == (expected, [])
        else:
            _transfer(route, canvas, tmp_path, monkeypatch)
            assert len(warnings) == expected


def test_r4s4_ctrl_c_never_opens_a_dialog_and_keeps_every_format(warnings) -> None:
    canvas = _canvas(LACTIC)
    molecule = frozenset(canvas.model.atoms)
    _select(canvas, molecule)
    canvas.copy_to_clipboard()
    assert canvas.messages == []
    _spoil(canvas, molecule, "revisión pendiente")
    canvas.copy_to_clipboard()
    mime = QApplication.clipboard().mimeData()
    assert mime.hasFormat(MIME_SELECTION) and mime.hasFormat(MIME_MDL_MOLFILE)
    assert len(canvas.messages) == 1 and "no está comprobada" in canvas.messages[0]
    # La copia interna sigue pendiente y no se ha resuelto por el camino.
    canvas.paste_from_clipboard()
    assert len(canvas.stereo_pending_reviews) == 2
    assert warnings == []


def test_r4s4_ctrl_c_says_when_other_programs_get_no_structure(monkeypatch, warnings) -> None:
    from chemuson.gui import canvas as canvas_api

    canvas = _canvas(LACTIC)
    _select(canvas, set(canvas.model.atoms))

    def failing(_graph):
        raise RuntimeError("worker_error")

    monkeypatch.setattr(canvas_api, "molgraph_to_molfile", failing)
    canvas.copy_to_clipboard()
    mime = QApplication.clipboard().mimeData()
    assert mime.hasFormat(MIME_SELECTION) and not mime.hasFormat(MIME_MDL_MOLFILE)
    assert len(canvas.messages) == 1 and "No se pudo generar" in canvas.messages[0]
    assert warnings == []


def test_r4s4_graphic_operations_do_not_check_stereo(broken_rdkit, warnings, tmp_path, monkeypatch) -> None:
    canvas = _canvas(LACTIC)
    _spoil(canvas, frozenset(canvas.model.atoms), "CIP")
    broken_rdkit.calls = 0
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *_a, **_k: (str(tmp_path / "x.png"), "")))
    window = SimpleNamespace(
        canvas=canvas, statusBar=lambda: SimpleNamespace(showMessage=lambda _text: None)
    )
    for kind in ("png", "svg"):
        ExportController().export(window, kind)
    assert (broken_rdkit.calls, warnings) == (0, [])


# --- 4e: RDKit falla después de editar ----------------------------------------


def _unverified(canvas) -> list[dict]:
    return [entry for entry in canvas.stereo_pending_contradictions if entry.get("after_edit")]


def _flip_wedge(canvas) -> None:
    wedge = next(b for b in canvas.model.bonds.values() if b.style in {BondStyle.WEDGE, BondStyle.HASHED})
    up = wedge.style == BondStyle.HASHED
    canvas.undo_stack.push(ChangeBondCommand(
        canvas.model, canvas, wedge.id,
        new_style=BondStyle.WEDGE if up else BondStyle.HASHED,
        new_stereo=BondStereo.UP if up else BondStereo.DOWN,
    ))


def _nudge(canvas, dx=3.0) -> None:
    atom = next(iter(canvas.model.atoms.values()))
    canvas.undo_stack.push(MoveAtomsCommand(
        canvas.model, canvas, {atom.id: (atom.x, atom.y)}, {atom.id: (atom.x + dx, atom.y)}
    ))


def test_r4s4_failed_recalculation_is_recorded_not_hidden(broken_rdkit, warnings) -> None:
    canvas = _canvas(LACTIC)
    center = _center(canvas)
    saved = center.stereo_cip
    broken_rdkit.fail()
    _flip_wedge(canvas)
    assert center.stereo_cip == saved, "no se borra información por un fallo técnico"
    assert _unverified(canvas)[0]["atoms"] == sorted(canvas.model.atoms)
    assert canvas.stereo_convention is None and len(canvas.messages) == 1
    assert canvas.has_pending_stereo([center.id])
    # El nombre no afirma lo que nadie ha comprobado.
    checked = stereo_sync.without_unverified_descriptors(
        canvas.model, canvas.stereo_pending_contradictions
    )
    assert checked.atoms[center.id].stereo_cip is None and center.stereo_cip == saved
    FileController().copy_as(_context(canvas), "cml")
    assert len(warnings) == 1 and "se editó" in warnings[0]


def test_r4s4_recovers_with_the_next_edit(broken_rdkit) -> None:
    canvas = _canvas(LACTIC, LACTIC)
    center = _center(canvas)
    saved = center.stereo_cip
    broken_rdkit.fail()
    _flip_wedge(canvas)
    broken_rdkit.restore()
    # Editar la otra molécula basta: la pendiente va en la misma derivación.
    other = next(m for m in _molecules(canvas) if center.id not in m)
    atom = canvas.model.atoms[min(other)]
    broken_rdkit.calls = 0
    canvas.undo_stack.push(MoveAtomsCommand(
        canvas.model, canvas, {atom.id: (atom.x, atom.y)}, {atom.id: (atom.x + 3.0, atom.y)}
    ))
    assert broken_rdkit.calls == 1
    assert center.stereo_cip == FLIP[saved] and canvas.stereo_pending_contradictions == []
    assert canvas.stereo_convention == stereo_sync.CURRENT_STEREO_CONVENTION


def test_r4s4_recovers_before_transferring(broken_rdkit, warnings) -> None:
    canvas = _canvas(LACTIC)
    saved = _center(canvas).stereo_cip
    broken_rdkit.fail()
    _flip_wedge(canvas)
    broken_rdkit.restore()
    FileController().copy_as(_context(canvas), "inchi")
    assert warnings == [] and _center(canvas).stereo_cip == FLIP[saved]
    assert canvas.stereo_pending_contradictions == []


def test_r4s4_undo_and_redo_keep_the_uncertainty_where_it_was(broken_rdkit) -> None:
    canvas = _canvas(LACTIC)
    center = _center(canvas)
    saved = center.stereo_cip
    broken_rdkit.fail()
    _flip_wedge(canvas)
    canvas.undo_stack.undo()
    assert _unverified(canvas) == [] and center.stereo_cip == saved
    assert canvas.stereo_convention == stereo_sync.CURRENT_STEREO_CONVENTION
    canvas.undo_stack.redo()
    assert len(_unverified(canvas)) == 1
    broken_rdkit.restore()
    assert canvas.recover_unverified_stereo() and center.stereo_cip == FLIP[saved]
    canvas.undo_stack.undo()
    canvas.undo_stack.redo()
    assert _unverified(canvas) == [] and center.stereo_cip == FLIP[saved]


def test_r4s4_failure_does_not_block_or_multiply_work(broken_rdkit) -> None:
    """Se puede seguir editando y uniendo; un solo intento por edición."""
    canvas = _canvas(LACTIC, "CC")
    first, second = _molecules(canvas)
    broken_rdkit.fail()
    _flip_wedge(canvas)
    for step in range(3):
        broken_rdkit.calls = 0
        _nudge(canvas, 2.0 + step)
        assert broken_rdkit.calls == 1
    index = canvas.undo_stack.index()
    canvas._add_bond_between(min(first), min(second))
    assert canvas.undo_stack.index() == index + 1, "la edición no se revierte"
    assert _unverified(canvas)[0]["atoms"] == sorted(canvas.model.atoms)
    assert len(canvas.stereo_pending_contradictions) == 1


@pytest.mark.parametrize("edit", ["mover", "borrar la cuña", "orden", "borrar átomo", "pegar"])
def test_r4s4_every_edit_recovers(edit, broken_rdkit) -> None:
    canvas = _canvas("C[C@@H](O)/C=C/C")
    broken_rdkit.fail()
    double = next(b for b in canvas.model.bonds.values() if b.order == 2)
    if edit == "mover":
        # El metilo pasa al otro lado: E → Z.
        methyl = max(canvas.model.atoms)
        axis = [canvas.model.atoms[double.a1_id], canvas.model.atoms[double.a2_id]]
        atom = canvas.model.atoms[methyl]
        dx, dy = axis[1].x - axis[0].x, axis[1].y - axis[0].y
        t = 2 * ((atom.x - axis[0].x) * dx + (atom.y - axis[0].y) * dy) / (dx * dx + dy * dy)
        after = (2 * axis[0].x + t * dx - atom.x, 2 * axis[0].y + t * dy - atom.y)
        canvas.undo_stack.push(MoveAtomsCommand(
            canvas.model, canvas, {methyl: (atom.x, atom.y)}, {methyl: after}
        ))
    elif edit == "borrar la cuña":
        wedge = next(b for b in canvas.model.bonds.values() if b.style != BondStyle.PLAIN)
        canvas.undo_stack.push(ChangeBondCommand(
            canvas.model, canvas, wedge.id, new_style=BondStyle.PLAIN, new_stereo=BondStereo.NONE
        ))
    elif edit == "orden":
        canvas._set_bond_order_hotkey(double.id, 1)
    elif edit == "borrar átomo":
        _select(canvas, {max(canvas.model.atoms)})
        canvas.delete_selection()
    else:
        _select(canvas, set(canvas.model.atoms))
        canvas._paste_selection_payload(canvas._build_selection_payload())
    assert _unverified(canvas), "el descriptor antiguo no puede pasar por comprobado"
    broken_rdkit.restore()
    assert canvas.recover_unverified_stereo()
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    labels = sorted(b.stereo_ez for b in canvas.model.bonds.values() if b.stereo_ez)
    assert labels == {"mover": ["Z"], "borrar la cuña": ["E"], "orden": [],
                      "borrar átomo": [], "pegar": ["E", "E"]}[edit]


def test_r4s4_the_uncertainty_is_saved_and_asked_when_reopened(broken_rdkit) -> None:
    canvas = _canvas(LACTIC)
    center = _center(canvas).id
    broken_rdkit.fail()
    _flip_wedge(canvas)
    data = json.loads(json.dumps(PersistenceManager.save_to_dict(canvas)))
    assert "stereo_convention" not in data
    still_down = ChemusonCanvas()
    PersistenceManager.load_from_dict(data, still_down)
    assert _unverified(still_down)
    broken_rdkit.restore()
    working = ChemusonCanvas()
    found = PersistenceManager.load_from_dict(data, working)
    assert [(entry["kind"], entry["id"]) for entry in found] == [("cip", center)]


def test_r4s4_user_decisions_are_not_recovered_silently(broken_rdkit) -> None:
    canvas = _canvas(LACTIC)
    _spoil(canvas, frozenset(canvas.model.atoms), "CIP")
    saved = _center(canvas).stereo_cip
    canvas.stereo_pending_contradictions = stereo_sync.contradictions_on_load(canvas.model)
    broken_rdkit.fail()
    _nudge(canvas)
    assert _unverified(canvas) == []
    broken_rdkit.restore()
    canvas.recover_unverified_stereo()
    assert _center(canvas).stereo_cip == saved and len(canvas.stereo_pending_contradictions) == 1
