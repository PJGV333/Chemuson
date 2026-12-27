"""Ronda 4, sección 4i: qué pierde cada formato y cómo se avisa."""

from __future__ import annotations

import time
from types import SimpleNamespace

import pytest

pytest.importorskip("rdkit")

from PyQt6.QtWidgets import QApplication, QFileDialog, QMessageBox  # noqa: E402

from chemuson.chemio import rdkit_safe, stereo_losses as losses_module, stereo_sync  # noqa: E402
from chemuson.chemio.cml_io import molgraph_to_cml  # noqa: E402
from chemuson.chemio.rdkit_io import molgraph_to_molfile  # noqa: E402
from chemuson.chemio.stereo_losses import StereoLosses, stereo_losses  # noqa: E402
from chemuson.gui import stereo_export, stereo_resolution  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402
from chemuson.gui.controllers.export_controller import ExportController  # noqa: E402
from chemuson.gui.controllers.file_controller import FileController  # noqa: E402
from chemuson.gui.controllers.template_controller import TemplateController  # noqa: E402
from test_stereo_identity_matrix_round4s4 import CASES, _canvas, _import, _trace  # noqa: E402

GENERATORS = {
    "mol": molgraph_to_molfile,
    "smiles": lambda graph: rdkit_safe.molgraph_to_smiles_isolated(graph)[0],
    "inchi": lambda graph: rdkit_safe.molgraph_to_inchi_isolated(graph)[0],
    "cml": molgraph_to_cml,
}
ROUTES = ["mol", "cml", "guardar cml", "copiar smiles", "copiar inchi", "copiar molfile", "copiar cml"]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def asked(monkeypatch):
    """Preguntas mostradas; `asked.answers` son las respuestas, en orden."""
    state = SimpleNamespace(texts=[], answers=[], reviewable=[])

    def ask(_parent, concerns, _format_name):
        state.texts.append("\n".join(concerns.paragraphs))
        state.reviewable.append(concerns.reviewable)
        return state.answers.pop(0) if state.answers else "cancel"

    monkeypatch.setattr(stereo_export, "ask_about_export", ask)
    for name in ("warning", "critical"):
        monkeypatch.setattr(QMessageBox, name, staticmethod(
            lambda *args: pytest.fail(f"diálogo inesperado: {args[2]}")))
    return state


def _export(route: str, canvas, path, monkeypatch) -> list[str]:
    messages: list[str] = []
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *_a, **_k: (str(path), "")))
    context = SimpleNamespace(
        parent=None, canvas=canvas, show_status=messages.append,
        add_recent_file=lambda _path: None,
        tab_manager=SimpleNamespace(
            file_path_for=lambda _c: str(path), autosave_manager_for=lambda _c: None,
            set_canvas_file_path=lambda *_a: None),
    )
    if route == "mol":
        FileController().export_mol(context)
    elif route == "cml":
        bar = SimpleNamespace(showMessage=messages.append)
        ExportController().export(SimpleNamespace(canvas=canvas, statusBar=lambda: bar), "cml")
    elif route == "guardar cml":
        FileController().save_file(context)
    else:
        FileController().copy_as(context, route.split()[1])
    return messages


def _axial() -> ChemusonCanvas:
    """El descriptor axial es propio de ChemUSON: ningún formato lo conserva."""
    graph = _import(CASES["ácido L-láctico"][0])
    graph.atoms[1].stereo_axial = "Ra"
    return _canvas(graph)


# --- Detección ------------------------------------------------------------------------


@pytest.mark.parametrize("name", CASES)
def test_r4s5_no_format_reports_a_loss_that_does_not_happen(name) -> None:
    graph = _import(CASES[name][0])
    for format_name, generate in GENERATORS.items():
        assert stereo_losses(graph, format_name, generate(graph)) == StereoLosses(), format_name


def test_r4s5_a_drawn_alkene_reports_no_loss() -> None:
    canvas = ChemusonCanvas()
    canvas._set_bond_order_hotkey(_trace(canvas, z=True).id, 2)
    for format_name, generate in GENERATORS.items():
        assert stereo_losses(canvas.model, format_name, generate(canvas.model)) == StereoLosses()


def test_r4s5_losses_come_from_reading_the_actual_text() -> None:
    graph = _import("C[C@H](O)C/C=C/C")
    flat = stereo_losses(graph, "smiles", "CC(O)CC=CC")
    assert (flat.centers, flat.double_bonds, flat.changed) == (1, 1, False)
    other = stereo_losses(graph, "smiles", "C[C@@H](O)C/C=C/C")
    assert (other.lost, other.changed) == (False, True)
    unreadable = stereo_losses(graph, "smiles", "esto no es un SMILES")
    assert (unreadable.lost, unreadable.unverified) == (False, True)


def test_r4s5_inchi_loses_the_geometry_of_a_mobile_double_bond() -> None:
    """InChI estándar no fija E/Z en una amidina con hidrógeno móvil."""
    graph = _import("CC(/N)=N/C")
    text = GENERATORS["inchi"](graph)
    assert "/b" not in text
    assert stereo_losses(graph, "inchi", text) == StereoLosses(double_bonds=1)
    assert stereo_losses(graph, "smiles", GENERATORS["smiles"](graph)) == StereoLosses()


def test_r4s5_silicon_double_bonds_cannot_be_checked() -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=False)
    canvas.model.atoms[bond.a1_id].element = "Si"
    canvas._set_bond_order_hotkey(bond.id, 2)
    result = stereo_losses(canvas.model, "mol", molgraph_to_molfile(canvas.model))
    assert (result.unchecked_double_bonds, result.uncertain) == (1, True)
    # Un grupo sulfonilo o un tiocarbonilo no tienen geometría que declarar.
    graph = _import("CS(=O)(=O)CC(=S)C")
    for item in graph.bonds.values():
        item.ez_from_drawing = item.order == 2
    assert stereo_losses(graph, "mol", molgraph_to_molfile(graph)) == StereoLosses()


def test_r4s5_nothing_declared_needs_no_rdkit(monkeypatch) -> None:
    monkeypatch.setattr(rdkit_safe, "compare_stereo", lambda *_a: pytest.fail("comprobación innecesaria"))
    for smiles in ("c1ccccc1", "CCO", "FC=CF"):
        assert stereo_losses(_import(smiles), "smiles", "x") == StereoLosses()


# --- Pregunta única y cancelación ---------------------------------------------------------


@pytest.mark.parametrize("route", ROUTES)
def test_r4s5_cancelling_leaves_everything_untouched(route, asked, tmp_path, monkeypatch) -> None:
    canvas = _axial()
    canvas.undo_stack.setClean()
    path = tmp_path / ("x.mol" if route == "mol" else "x.cml")
    path.write_text("anterior", encoding="utf-8")
    QApplication.clipboard().setText("anterior")
    state = [(a.stereo_cip, a.x, a.y) for a in canvas.model.atoms.values()]
    count = canvas.undo_stack.count()
    messages = _export(route, canvas, path, monkeypatch)
    assert len(asked.texts) == 1 and "cancelad" in messages[-1]
    assert path.read_text(encoding="utf-8") == "anterior"
    assert [item.name for item in tmp_path.iterdir()] == [path.name]
    assert QApplication.clipboard().text() == "anterior"
    assert canvas.undo_stack.isClean() and canvas.undo_stack.count() == count
    assert state == [(a.stereo_cip, a.x, a.y) for a in canvas.model.atoms.values()]


@pytest.mark.parametrize("route", ROUTES)
def test_r4s5_accepting_exports(route, asked, tmp_path, monkeypatch) -> None:
    asked.answers = ["export"]
    path = tmp_path / ("x.mol" if route == "mol" else "x.cml")
    QApplication.clipboard().setText("anterior")
    _export(route, _axial(), path, monkeypatch)
    assert len(asked.texts) == 1
    written = QApplication.clipboard().text() if "copiar" in route else path.read_text(encoding="utf-8")
    assert written and written != "anterior"


@pytest.mark.parametrize("route", ROUTES)
def test_r4s5_safe_exports_do_not_ask(route, asked, tmp_path, monkeypatch) -> None:
    path = tmp_path / ("x.mol" if route == "mol" else "x.cml")
    _export(route, _canvas(_import(CASES["R/S y E"][0])), path, monkeypatch)
    assert asked.texts == []


def test_r4s5_all_reasons_share_one_question(asked, tmp_path, monkeypatch) -> None:
    canvas = _axial()
    bond = _trace(canvas, z=False)
    canvas._set_bond_order_hotkey(bond.id, 2)
    bond.ez_from_drawing = False
    canvas.stereo_pending_ez = [bond.id]
    canvas.stereo_pending_contradictions = [stereo_sync.unverified_entry([2], "timeout")]
    canvas.recover_unverified_stereo = lambda: False
    monkeypatch.setattr(stereo_sync, "current_contradictions", lambda _graph, pending: list(pending))
    _export("mol", canvas, tmp_path / "x.mol", monkeypatch)
    assert len(asked.texts) == 1 and asked.reviewable == [True]
    text = asked.texts[0]
    for part in ("sin resolver", "no está confirmada", "axiales"):
        assert part in text
    for internal in ("timeout", "Error", "RuntimeError", "átomo 2"):
        assert internal not in text


def test_r4s5_reviewing_from_the_question_updates_the_export(asked, tmp_path, monkeypatch) -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=False)
    canvas._set_bond_order_hotkey(bond.id, 2)
    bond.ez_from_drawing = False
    canvas.stereo_pending_ez = [bond.id]
    asked.answers = ["review"]
    monkeypatch.setattr(
        stereo_export, "review_double_bonds",
        lambda _parent, target: stereo_resolution.apply_ez_choices(target, {bond.id: "keep"}),
    )
    path = tmp_path / "x.mol"
    _export("mol", canvas, path, monkeypatch)
    assert len(asked.texts) == 1  # resuelto: no se vuelve a preguntar
    from rdkit import Chem

    assert Chem.MolToInchi(Chem.MolFromMolFile(str(path))) == CASES["(E)-1,2-difluoroeteno"][1]


def test_r4s5_a_failed_check_is_not_reported_as_safe(asked, tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(rdkit_safe, "compare_stereo", lambda *_a: {"ok": False, "error": "timeout"})
    _export("mol", _canvas(_import(CASES["ácido L-láctico"][0])), tmp_path / "x.mol", monkeypatch)
    assert len(asked.texts) == 1 and "No se pudo verificar" in asked.texts[0]
    assert "timeout" not in asked.texts[0]


def test_r4s5_other_molecules_do_not_cause_a_question(asked, monkeypatch) -> None:
    canvas = _axial()
    own = set(canvas.model.atoms)
    canvas._insert_molgraph(_import("FC=CF"))
    canvas.state.selected_atoms = set(canvas.model.atoms) - own
    canvas.state.selected_bonds = {
        b.id for b in canvas.model.bonds.values() if b.a1_id not in own}
    graph = canvas._build_selection_graph(
        canvas.state.selected_atoms, [canvas.model.bonds[i] for i in canvas.state.selected_bonds])
    assert stereo_export.checked_export_text(None, canvas, graph, "mol", molgraph_to_molfile)
    assert asked.texts == []


def test_r4s5_unspecified_double_bonds_in_cml_get_a_quiet_note(asked, tmp_path, monkeypatch) -> None:
    messages = _export("cml", _canvas(_import("FC=CF")), tmp_path / "x.cml", monkeypatch)
    assert asked.texts == [] and "sin especificar" in messages[-1]


def _wait(done, seconds: float = 20.0) -> bool:
    limit = time.monotonic() + seconds
    while not done() and time.monotonic() < limit:
        QApplication.processEvents()
        time.sleep(0.005)
    return bool(done())


def _run_smiles(canvas, asked):
    """Exporta SMILES hasta el final; devuelve los mensajes de estado."""
    messages: list[str] = []
    controller = TemplateController()
    controller.on_export_smiles(
        SimpleNamespace(parent=None, canvas=canvas, show_status=messages.append))
    thread = next(iter(controller._smiles_export_jobs.values())).thread
    finished = []
    thread.finished.connect(lambda: finished.append(True))
    assert _wait(lambda: finished and not controller._smiles_export_jobs)
    return messages


def test_r4s5_smiles_export_asks_before_touching_the_clipboard(asked, monkeypatch) -> None:
    shown = []
    monkeypatch.setattr(QMessageBox, "information", staticmethod(lambda *a: shown.append(a[2])))
    QApplication.clipboard().setText("anterior")
    messages = _run_smiles(_axial(), asked)
    assert len(asked.texts) == 1 and messages[-1] == "Exportación cancelada"
    assert QApplication.clipboard().text() == "anterior" and shown == []
    asked.answers = ["export"]
    _run_smiles(_axial(), asked)
    assert "@" in QApplication.clipboard().text() and len(shown) == 1


def test_r4s5_ctrl_c_reports_losses_in_the_status_bar_only(asked) -> None:
    canvas = _axial()
    messages: list[str] = []
    canvas._show_status_message = lambda text, *_a: messages.append(text) if text else None
    canvas.copy_to_clipboard()
    assert asked.texts == [] and len(messages) == 1 and "otros programas" in messages[0]
    canvas = _canvas(_import(CASES["morfina"][0]))
    messages.clear()
    canvas._show_status_message = lambda text, *_a: messages.append(text) if text else None
    canvas.copy_to_clipboard()
    assert messages == []


def test_r4s5_a_failed_write_keeps_the_previous_file(tmp_path, monkeypatch) -> None:
    path = tmp_path / "x.mol"
    path.write_text("anterior", encoding="utf-8")
    monkeypatch.setattr(stereo_export.os, "replace", lambda *_a: (_ for _ in ()).throw(OSError("lleno")))
    with pytest.raises(OSError):
        stereo_export.write_text_atomically(str(path), "nuevo")
    assert path.read_text(encoding="utf-8") == "anterior" and len(list(tmp_path.iterdir())) == 1


def test_r4s5_wording_counts_and_names_the_format() -> None:
    text = stereo_export.loss_paragraphs(StereoLosses(centers=1, double_bonds=2), "smiles")
    assert text == [
        "El formato SMILES no conservará la configuración R/S de un centro quiral y la "
        "configuración E/Z de 2 dobles enlaces. El documento nativo (.cmsn) sí lo conserva."
    ]
    assert stereo_export.loss_paragraphs(StereoLosses(), "mol") == []


# --- Selecciones parciales -------------------------------------------------------------------


def _without(canvas, neighbor_element: str):
    """Grafo de la selección que deja fuera ese sustituyente del centro."""
    model = canvas.model
    center = next(a.id for a in model.atoms.values() if a.stereo_cip)
    out = next(
        b.a2_id if b.a1_id == center else b.a1_id for b in model.bonds.values()
        if center in (b.a1_id, b.a2_id)
        and {model.atoms[b.a1_id].element, model.atoms[b.a2_id].element} == {"C", neighbor_element}
    )
    kept = set(model.atoms) - {out}
    return center, canvas._build_selection_graph(
        kept, [b for b in model.bonds.values() if {b.a1_id, b.a2_id} <= kept])


def test_r4s5_cutting_the_wedge_does_not_invent_a_configuration() -> None:
    """El R/S guardado describe la molécula entera, no el recorte."""
    graph = _import("C[C@](F)(Cl)CC=O")
    canvas = _canvas(graph)
    model = canvas.model
    wedge = next(b for b in model.bonds.values() if b.style.value in {"wedge", "hashed"})
    out = model.atoms[wedge.a2_id].element
    center, part = _without(canvas, out)
    assert part.atoms[center].stereo_cip is None and model.atoms[center].stereo_cip
    assert "@" not in GENERATORS["smiles"](part)
    concerns = stereo_export.document_concerns(canvas, part)
    assert len(concerns.paragraphs) == 1 and "deja fuera un sustituyente" in concerns.paragraphs[0]


def test_r4s5_cutting_another_substituent_keeps_the_drawn_center() -> None:
    canvas = _canvas(_import("C[C@](F)(Cl)CC=O"))
    center, part = _without(canvas, "F")
    drawn, _ez, error = stereo_sync.derive_drawing_descriptors(part)
    assert error == "" and drawn
    assert "@" in GENERATORS["smiles"](part)
    assert not stereo_export.document_concerns(canvas, part)


def test_r4s5_cutting_a_double_bond_substituent_keeps_the_drawn_sides() -> None:
    """Al quitar el F, la prioridad cambia de lado: E pasa a llamarse Z."""
    from rdkit import Chem

    canvas = _canvas(_import("C/C(F)=C/C"))
    out = next(a.id for a in canvas.model.atoms.values() if a.element == "F")
    kept = set(canvas.model.atoms) - {out}
    part = canvas._build_selection_graph(
        kept, [b for b in canvas.model.bonds.values() if {b.a1_id, b.a2_id} <= kept])
    _cip, drawn, _error = stereo_sync.derive_drawing_descriptors(part)
    molecule = Chem.MolFromSmiles(GENERATORS["smiles"](part))
    labels = {str(b.GetStereo())[-1] for b in molecule.GetBonds() if b.GetBondTypeAsDouble() == 2}
    assert labels == set(drawn.values()) and len(labels) == 1


def test_r4s5_module_names_every_format() -> None:
    assert set(losses_module.FORMAT_NAMES) == set(GENERATORS)
