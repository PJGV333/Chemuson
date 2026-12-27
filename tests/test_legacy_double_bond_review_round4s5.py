"""Ronda 4, sección 4g: geometría E/Z ambigua de documentos anteriores.

Los archivos `cmsn_beta4_*_dibujado` y `_importado` los guardó el commit
`94d13645` con sus propias herramientas. El resto son documentos actuales a los
que se quita lo que entonces no existía.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from PyQt6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.chemio.persistence import PersistenceManager  # noqa: E402
from chemuson.chemio.rdkit_safe import molgraph_to_inchi_isolated  # noqa: E402
from chemuson.gui import stereo_resolution  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402
from chemuson.gui.commands import DeleteSelectionCommand, MoveAtomsCommand  # noqa: E402
from chemuson.gui.controllers.file_controller import FileController  # noqa: E402
from chemuson.gui.ez_review_dialog import EzReviewDialog  # noqa: E402
from test_stereo_identity_matrix_round4s4 import CASES, _canvas, _import, _pasted, _trace  # noqa: E402

FIXTURES = Path(__file__).parent / "fixtures"
FUMARIC, MALEIC = CASES["ácido fumárico"][1], CASES["ácido maleico"][1]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _no_unexpected_dialogs(monkeypatch):
    def fail(*args, **_kwargs):
        raise AssertionError(f"diálogo inesperado: {args[1:]}")

    for name in ("warning", "information", "critical", "question"):
        monkeypatch.setattr(QMessageBox, name, staticmethod(fail))


def _payload(canvas, *, legacy: bool = False) -> dict:
    data = json.loads(json.dumps(PersistenceManager.save_to_dict(canvas)))
    if legacy:
        for key in (stereo_sync.EZ_CONVENTION_KEY, stereo_sync.EZ_PENDING_KEY):
            data.pop(key, None)
        for bond in data["model"]["bonds"]:
            bond.pop("ez_from_drawing", None)
    return data


def _opened(data: dict, present=lambda *_a: pytest.fail("no se esperaba una pregunta R/S")):
    canvas = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_dict(json.loads(json.dumps(data)), canvas)
    stereo_resolution.resolve_opened_document(
        None, canvas, contradictions, present_reviews=present, present_contradictions=present
    )
    canvas.undo_stack.setClean()
    return canvas


def _fixture(name: str):
    return _opened(json.loads((FIXTURES / f"cmsn_beta4_{name}.cmsn").read_text(encoding="utf-8")))


def _inchi(canvas) -> str:
    inchi, error = molgraph_to_inchi_isolated(canvas.model, timeout_s=20.0)
    assert error is None, error
    return inchi


def _positions(canvas):
    return {i: (a.x, a.y) for i, a in canvas.model.atoms.items()}


def _hand_drawn(smiles: str):
    """Documento antiguo con un dibujo a mano que muestra la geometría de `smiles`."""
    graph = _import(smiles)
    for bond in graph.bonds.values():
        bond.stereo_ez = None
    return _opened(_payload(_canvas(graph), legacy=True))


# --- Detección: a quién se pregunta ------------------------------------------------


@pytest.mark.parametrize("name, inchi", [("fumarico_dibujado", FUMARIC), ("maleico_dibujado", MALEIC)])
def test_r4s5_old_hand_drawn_acids_can_be_kept_without_redrawing(name, inchi) -> None:
    canvas = _fixture(name)
    assert len(canvas.stereo_pending_ez) == 1  # el C=C, no los C=O
    assert canvas.undo_stack.isClean() and "/b" not in _inchi(canvas)
    before = _positions(canvas)
    pending = list(canvas.stereo_pending_ez)
    assert stereo_resolution.apply_ez_choices(canvas, {pending[0]: "keep"})
    assert _inchi(canvas) == inchi and _positions(canvas) == before
    canvas.undo_stack.undo()
    assert canvas.stereo_pending_ez == pending and "/b" not in _inchi(canvas)
    canvas.undo_stack.redo()
    assert canvas.stereo_pending_ez == [] and _inchi(canvas) == inchi
    for _cycle in range(5):
        canvas = _opened(_payload(canvas))
        assert canvas.stereo_pending_ez == [] and _inchi(canvas) == inchi


def test_r4s5_old_unspecified_import_is_not_questioned() -> None:
    canvas = _fixture("difluoroeteno_importado")
    assert canvas.stereo_pending_ez == []
    assert _inchi(canvas) == CASES["1,2-difluoroeteno"][1]


def test_r4s5_current_documents_are_not_questioned() -> None:
    for smiles in ("FC=CF", "F/C=C/F"):
        assert _opened(_payload(_canvas(_import(smiles)))).stereo_pending_ez == []
    drawn = ChemusonCanvas()
    drawn._set_bond_order_hotkey(_trace(drawn, z=True).id, 2)
    assert _opened(_payload(drawn)).stereo_pending_ez == []
    # Un doble enlace liso sin declarar en un documento actual es deliberado.
    plain = _canvas(_import("CC=CC"))
    double = next(b for b in plain.model.bonds.values() if b.order == 2)
    plain.model.update_bond(double.id, style=type(double.style).PLAIN, stereo=type(double.stereo).NONE)
    reopened = _opened(_payload(plain))
    assert reopened.stereo_pending_ez == [] and "/b" not in _inchi(reopened)


@pytest.mark.parametrize("smiles", [
    "c1ccccc1", "C1=CC=CC=C1", "C=C", "C=CF", "CC(C)=CC", "C1=CCCCC1", "CC(=O)C", "CC=C=C", "C=Cc1ccccc1",
])
def test_r4s5_double_bonds_without_ez_are_never_questioned(smiles) -> None:
    assert _hand_drawn(smiles).stereo_pending_ez == []


@pytest.mark.parametrize("smiles, count", [
    ("C/C=C/C/C=C\\C", 2), ("C/C=C/C=C/C=C/C", 3), ("[2H]/C=C/F", 1), ("[13CH3]/C=C/C", 1),
])
def test_r4s5_every_ambiguous_double_bond_is_offered(smiles, count) -> None:
    canvas = _hand_drawn(smiles)
    review = stereo_sync.ez_review(canvas.model, set(canvas.stereo_pending_ez))
    assert (len(review["bonds"]), len(review["observed"]), review["error"]) == (count, count, "")
    reference = _canvas(_import(smiles))
    stereo_resolution.apply_ez_choices(canvas, dict.fromkeys(review["bonds"], "keep"))
    assert _inchi(canvas) == _inchi(reference)


def test_r4s5_a_degenerate_drawing_offers_nothing_to_keep() -> None:
    canvas = _hand_drawn("C/C=C/C")
    data = _payload(canvas, legacy=True)
    for atom in data["model"]["atoms"]:
        atom["y"] = 0.0
    assert _opened(data).stereo_pending_ez == []
    # Si se pierde la geometría con la pregunta abierta, no se puede conservar.
    canvas.undo_stack.push(MoveAtomsCommand(
        canvas.model, canvas, _positions(canvas), {i: (x, 0.0) for i, (x, _y) in _positions(canvas).items()}
    ))
    pending = set(canvas.stereo_pending_ez)
    review = stereo_sync.ez_review(canvas.model, pending)
    assert len(pending) == 1 and review["bonds"] == sorted(pending) and review["observed"] == {}
    dialog = EzReviewDialog(None, canvas, review)
    assert dialog.combos[review["bonds"][0]].findData("keep") == -1


def test_r4s5_a_technical_failure_keeps_the_question(monkeypatch) -> None:
    data = _payload(_hand_drawn("C/C=C/C"), legacy=True)
    derive = stereo_sync.derive_drawing_descriptors
    monkeypatch.setattr(stereo_sync, "derive_drawing_descriptors", lambda *_a, **_k: ({}, {}, "timeout"))
    canvas = ChemusonCanvas()
    PersistenceManager.load_from_dict(data, canvas)
    stereo_resolution.register_ez_reviews(canvas)
    assert len(canvas.stereo_pending_ez) == 1
    saved = _payload(canvas)
    monkeypatch.setattr(stereo_sync, "derive_drawing_descriptors", derive)
    recovered = _opened(saved)
    review = stereo_sync.ez_review(recovered.model, set(recovered.stereo_pending_ez))
    assert review["error"] == "" and list(review["observed"].values()) == ["E"]


def test_r4s5_one_unreadable_molecule_does_not_hide_the_others() -> None:
    graph = _import("C/C=C/C")
    graph.bonds[2].stereo_ez = None
    center = graph.add_atom("C", 300.0, 0.0)
    for index in range(6):
        other = graph.add_atom("C", 300.0 + 40.0 * index, 60.0)
        graph.add_bond(center.id, other.id)
    canvas = _opened(_payload(_canvas(graph), legacy=True), present=lambda *_a: "defer")
    review = stereo_sync.ez_review(canvas.model, set(canvas.stereo_pending_ez))
    assert list(review["observed"].values()) == ["E"] and review["error"] == ""


# --- Decisiones -------------------------------------------------------------------


def test_r4s5_partial_decisions_survive_five_cycles_without_asking_again() -> None:
    canvas = _hand_drawn("C/C=C/C/C=C\\C")
    first, second = canvas.stereo_pending_ez
    stereo_resolution.apply_ez_choices(canvas, {first: "keep"})
    expected = _inchi(canvas)
    for _cycle in range(5):
        canvas = _opened(_payload(canvas))
        assert canvas.stereo_pending_ez == [second] and _inchi(canvas) == expected
    stereo_resolution.apply_ez_choices(canvas, {second: "unspecified"})
    for _cycle in range(5):
        canvas = _opened(_payload(canvas))
        assert canvas.stereo_pending_ez == [] and _inchi(canvas) == expected


def test_r4s5_leaving_unspecified_introduces_no_configuration() -> None:
    canvas = _hand_drawn("C/C=C/C")
    bond = canvas.model.bonds[canvas.stereo_pending_ez[0]]
    look = (bond.style, bond.stereo)
    stereo_resolution.apply_ez_choices(canvas, {bond.id: "unspecified"})
    assert (bond.style, bond.stereo, bond.stereo_ez, bond.ez_from_drawing) == (*look, None, False)
    assert "/b" not in _inchi(canvas)


def test_r4s5_deciding_later_changes_nothing() -> None:
    canvas = _hand_drawn("C/C=C/C")
    pending = list(canvas.stereo_pending_ez)
    assert not stereo_resolution.apply_ez_choices(canvas, {pending[0]: "defer"})
    assert canvas.undo_stack.isClean() and canvas.stereo_pending_ez == pending


def test_r4s5_new_molecules_are_not_added_to_the_question() -> None:
    canvas = _hand_drawn("C/C=C/C")
    pending = list(canvas.stereo_pending_ez)
    canvas._set_bond_order_hotkey(_trace(canvas, z=False).id, 2)
    canvas._insert_molgraph(_import("FC=CF"))
    assert canvas.stereo_pending_ez == pending
    assert _opened(_payload(canvas)).stereo_pending_ez == pending


def test_r4s5_deleting_the_bond_drops_the_question_and_undo_restores_it() -> None:
    canvas = _hand_drawn("C/C=C/C")
    pending = list(canvas.stereo_pending_ez)
    canvas.undo_stack.push(DeleteSelectionCommand(canvas.model, canvas, set(), set(pending)))
    assert canvas.stereo_pending_ez == []
    assert stereo_sync.EZ_PENDING_KEY not in _payload(canvas)
    canvas._set_bond_order_hotkey(_trace(canvas, z=False).id, 2)
    assert canvas.stereo_pending_ez == []  # ningún ID reutilizado
    while canvas.undo_stack.canUndo():
        canvas.undo_stack.undo()
    assert canvas.stereo_pending_ez == pending


def test_r4s5_redrawing_the_bond_answers_the_question() -> None:
    canvas = _hand_drawn("C/C=C/C")
    bond_id = canvas.stereo_pending_ez[0]
    canvas._set_bond_order_hotkey(bond_id, 1)
    canvas._set_bond_order_hotkey(bond_id, 2)
    assert canvas.stereo_pending_ez == [] and _inchi(canvas).endswith("/b4-3+")


def test_r4s5_a_pasted_copy_is_also_pending() -> None:
    canvas = _hand_drawn("C/C=C/C")
    original = list(canvas.stereo_pending_ez)
    pasted = _pasted(canvas)
    copies = [b.id for b in pasted.bonds.values() if b.order == 2]
    assert len(canvas.stereo_pending_ez) == 2 and set(copies) <= set(canvas.stereo_pending_ez)
    canvas.undo_stack.undo()
    assert canvas.stereo_pending_ez == original


def test_r4s5_a_legacy_chiral_molecule_keeps_both_questions_apart() -> None:
    graph = _import(CASES["R/S y E"][0])
    for bond in graph.bonds.values():
        bond.stereo_ez = None
    data = _payload(_canvas(graph), legacy=True)
    data.pop(stereo_sync.STEREO_CONVENTION_KEY)
    asked = []
    canvas = _opened(data, present=lambda _p, _c, items: asked.append(items) or ["defer"])
    assert len(asked) == 1 and len(canvas.stereo_pending_reviews) == 1
    centers = {a.id: a.stereo_cip for a in canvas.model.atoms.values()}
    assert len(canvas.stereo_pending_ez) == 1
    stereo_resolution.apply_ez_choices(canvas, {canvas.stereo_pending_ez[0]: "keep"})
    assert len(canvas.stereo_pending_reviews) == 1
    assert centers == {a.id: a.stereo_cip for a in canvas.model.atoms.values()}


def test_r4s5_a_contradiction_and_the_question_coexist() -> None:
    graph = _import("C/C=C/C/C=C/C")
    first, second = [b for b in graph.bonds.values() if b.order == 2]
    second.stereo_ez = None
    data = _payload(_canvas(graph), legacy=True)
    for bond in data["model"]["bonds"]:
        if bond["id"] == first.id:
            bond["stereo_ez"] = "Z"
    canvas = _opened(data, present=lambda *_a: "defer")
    assert [e["id"] for e in canvas.stereo_pending_contradictions] == [first.id]
    assert canvas.stereo_pending_ez == [second.id]
    reopened = _opened(_payload(canvas), present=lambda *_a: "defer")
    assert reopened.stereo_pending_ez == [second.id]
    assert [e["id"] for e in reopened.stereo_pending_contradictions] == [first.id]


def test_r4s5_opening_modifies_neither_file_nor_document(tmp_path) -> None:
    source = (FIXTURES / "cmsn_beta4_fumarico_dibujado.cmsn").read_bytes()
    path = tmp_path / "antiguo.cmsn"
    path.write_bytes(source)
    canvas = ChemusonCanvas()
    assert not FileController().load_file_into_canvas(str(path), canvas)
    assert path.read_bytes() == source and canvas.undo_stack.count() == 0
    assert "1 doble enlace" in stereo_resolution.ez_review_notice(canvas)


# --- Diálogo -------------------------------------------------------------------------


def _dialog(canvas):
    return EzReviewDialog(None, canvas, stereo_sync.ez_review(canvas.model, set(canvas.stereo_pending_ez)))


def test_r4s5_dialog_starts_undecided_and_only_apply_answers() -> None:
    canvas = _hand_drawn("C/C=C/C/C=C\\C")
    dialog = _dialog(canvas)
    assert not dialog.apply_button.isEnabled()
    dialog.set_all("keep")
    assert dialog.apply_button.isEnabled()
    dialog.reject()
    assert dialog.choices == {}
    dialog = _dialog(canvas)
    first, second = dialog.combos
    dialog.combos[first].setCurrentIndex(dialog.combos[first].findData("keep"))
    dialog.apply_button.click()
    assert dialog.choices == {first: "keep"} and second not in dialog.choices


def test_r4s5_dialog_uses_letters_and_draws_each_molecule_on_demand() -> None:
    canvas = _hand_drawn("C/C=C/C.F/C=C\\F")
    dialog = _dialog(canvas)
    tables = [dialog.stack.widget(i) for i in range(dialog.stack.count())]
    assert [(t.item(0, 0).text(), t.item(0, 1).text()) for t in tables] == [("a (C=C)", "E"), ("b (C=C)", "Z")]
    assert ["preview" in page for page in dialog._pages] == [True, False]
    dialog.next.click()
    assert dialog.position.text() == "Molécula 2 de 2"
    assert ["preview" in page for page in dialog._pages] == [True, True]
    assert {a.element for a in dialog.previews.currentWidget().graph.atoms.values()} == {"C", "F"}


def test_r4s5_a_recovered_session_keeps_the_question(tmp_path) -> None:
    from types import SimpleNamespace

    from chemuson.gui.controllers.recovery_controller import RecoveryController

    canvas = _hand_drawn("C/C=C/C/C=C\\C")
    first, second = canvas.stereo_pending_ez
    stereo_resolution.apply_ez_choices(canvas, {first: "keep"})
    path = tmp_path / "autosave.cmsn"
    PersistenceManager.save_to_file(str(path), canvas)
    recovered = ChemusonCanvas()
    notices = []
    recovered._show_status_message = lambda text, *_a: notices.append(text)
    window = SimpleNamespace(
        _create_document_tab=lambda make_current: recovered,
        _apply_toolbar_defaults_to_canvas=lambda _c: None,
        _set_canvas_file_path=lambda *_a: None, _set_active_canvas=lambda _c: None,
        _update_total_charge_indicator=lambda: None,
        tabs=SimpleNamespace(setCurrentWidget=lambda _c: None),
    )
    assert RecoveryController().open_autosave_document(window, str(path))
    assert recovered.stereo_pending_ez == [second] and _inchi(recovered) == _inchi(canvas)
    assert "1 doble enlace" in notices[0]
