"""Ronda 4, sección 3: diálogo visual «Revisar estereoquímica».

Los documentos heredados se simulan importando un SMILES y volteando después
las coordenadas, que es lo que guardaban las versiones con el defecto. El
oráculo (`independent_smiles`) lee el dibujo con RDKit desde las coordenadas,
sin código de ChemUSON.
"""

from __future__ import annotations

from collections import Counter
from copy import deepcopy
from types import SimpleNamespace

import pytest
from PyQt6.QtCore import QRect, Qt
from PyQt6.QtTest import QTest
from PyQt6.QtWidgets import QApplication, QCheckBox, QDialog, QLabel, QPushButton, QWidget

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdCIPLabeler  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.core.model import MolGraph  # noqa: E402
from chemuson.gui import stereo_resolution, stereo_review_dialog  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402
from chemuson.gui.controllers import file_controller as file_module  # noqa: E402
from chemuson.gui.controllers import recovery_controller as recovery_module  # noqa: E402
from chemuson.gui.main_window import ChemusonWindow  # noqa: E402
from chemuson.gui.stereo_review_dialog import StereoReviewDialog  # noqa: E402
from test_stereo_cip_round4 import _canvas_from_smiles  # noqa: E402
from test_stereo_origin_matrix_round3 import independent_smiles  # noqa: E402
from test_stereo_pending_per_molecule_round4s2 import (  # noqa: E402
    B,
    BRANCH_PENDING,
    CURRENT,
    LEGACY,
    _assert_undo_redo,
    _canonical,
    _drawn,
    _far_atom,
    _join,
    _mirror,
    _names,
    _save,
    _state,
)

MOLECULES = {
    "ácido láctico": "C[C@H](O)C(=O)O",
    "2-butanol": "CC[C@H](C)O",
    "2,3-diclorobutano (R,R)": "C[C@@H](Cl)[C@H](Cl)C",
    "tartárico": "OC(=O)[C@H](O)[C@@H](O)C(=O)O",
    "tartárico meso": "OC(=O)[C@H](O)[C@H](O)C(=O)O",
    "mentol": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O",
    "esomeprazol": "CC1=CN=C(C(=C1OC)C)C[S@](=O)C2=NC3=C(N2)C=C(C=C3)OC",
    "fosfina": "C[P@](CC)c1ccccc1",
    "R/S y E/Z": "C[C@H](O)/C=C/C",
    "espiro": "C[C@@H]1CC[C@@]2(C1)CCCO2",
    "alcanfor": "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2",
    "morfina": "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
    "artemisinina": "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C",
    "colesterol": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3"
                  "(CC[C@@H](C4)O)C)C",
}
MESO = {"tartárico meso"}
SIDES = {"keep": "current", "reflect": "reflected"}


@pytest.fixture(autouse=True)
def _qt():
    yield QApplication.instance() or QApplication([])


def _legacy(smiles: str) -> ChemusonCanvas:
    canvas = _canvas_from_smiles(smiles)
    mirrored = stereo_sync.reflected_component_positions(canvas.model, set(canvas.model.atoms))
    for atom_id, (_x, y) in mirrored.items():
        canvas.model.atoms[atom_id].y = y
    canvas.rebuild_persistence_view()
    return canvas


def _dialog(canvas, parent=None, **changes) -> StereoReviewDialog:
    (review,) = stereo_sync.legacy_convention_reviews(canvas.model)
    review.update(changes)
    dialog, _choice = stereo_resolution._build_legacy_convention_dialog(parent, canvas, review)
    return dialog


def _button(dialog, name: str) -> QPushButton:
    return dialog.findChild(QPushButton, name)


def _texts(dialog) -> str:
    return " ".join(label.text() for label in dialog.findChildren(QLabel))


def _oracle_labels(smiles: str) -> Counter:
    molecule = Chem.MolFromSmiles(smiles)
    rdCIPLabeler.AssignCIPLabels(molecule)
    return Counter(a.GetProp("_CIPCode") for a in molecule.GetAtoms() if a.HasProp("_CIPCode"))


# --- Lo que se enseña --------------------------------------------------------


@pytest.mark.parametrize("name", MOLECULES)
def test_r4s3_shows_the_exact_result_of_each_answer(name) -> None:
    smiles = MOLECULES[name]
    canvas = _legacy(smiles)
    before, index = _state(canvas), canvas.undo_stack.index()
    dialog = _dialog(canvas)
    expected = {"keep": _mirror(smiles), "reflect": _canonical(smiles)}
    for key, preview in dialog.previews.items():
        # El oráculo lee cuñas, no E/Z: los dobles enlaces se comprueban aparte.
        drawn = _canonical(independent_smiles(preview.graph))
        assert drawn == _canonical(expected[key].replace("/", "").replace("\\", ""))
        shown = Counter(
            label.values[SIDES[key]] for label in dialog.labels if label.kind == "cip"
        )
        assert shown == _oracle_labels(expected[key])
    ez = [tuple(label.values.values()) for label in dialog.labels if label.kind == "ez"]
    assert ez == ([("E", "E")] if name == "R/S y E/Z" else [])
    same = "mismo compuesto" in _texts(dialog)
    assert same is (name in MESO)
    dialog.show()
    dialog.grab()
    dialog.reject()
    assert _state(canvas) == before
    assert canvas.undo_stack.index() == index


@pytest.mark.parametrize("choice", ["keep", "reflect"])
def test_r4s3_document_ends_up_exactly_like_the_preview(choice) -> None:
    canvas = _legacy(MOLECULES["morfina"])
    reviews = stereo_sync.legacy_convention_reviews(canvas.model)
    canvas.stereo_pending_reviews = reviews
    dialog, value = stereo_resolution._build_legacy_convention_dialog(None, canvas, reviews[0])
    _button(dialog, choice).click()
    assert value["value"] == choice
    shown = dialog.previews[choice].graph
    assert stereo_resolution.apply_stereo_convention_reviews(canvas, reviews, [value["value"]])
    for atom_id, atom in canvas.model.atoms.items():
        assert (atom.x, atom.y) == pytest.approx((shown.atoms[atom_id].x, shown.atoms[atom_id].y))
        label = next((i for i in dialog.labels if i.atoms == [atom_id]), None)
        assert atom.stereo_cip == (label.values[SIDES[choice]] if label else None)


@pytest.mark.parametrize("name", ["2,3-diclorobutano (R,R)", "esomeprazol", "colesterol"])
def test_r4s3_both_previews_share_atoms_scale_and_wedges(name) -> None:
    dialog = _dialog(_legacy(MOLECULES[name]))
    dialog.show()
    QApplication.processEvents()
    keep, reflect = dialog.previews["keep"], dialog.previews["reflect"]
    assert set(keep.graph.atoms) == set(reflect.graph.atoms)
    assert keep.size() == reflect.size()
    assert keep.molecule_scale() == reflect.molecule_scale()
    for bond_id, bond in keep.graph.bonds.items():
        other = reflect.graph.bonds[bond_id]
        assert (bond.a1_id, bond.a2_id, bond.style, bond.stereo) == (
            other.a1_id, other.a2_id, other.style, other.stereo
        )
        lengths = []
        for preview in (keep, reflect):
            first, second = (preview.graph.atoms[i] for i in (bond.a1_id, bond.a2_id))
            delta = preview.map_point(first.x, first.y) - preview.map_point(second.x, second.y)
            lengths.append((delta.x() ** 2 + delta.y() ** 2) ** 0.5)
        assert lengths[0] == pytest.approx(lengths[1])
    for preview in (keep, reflect):
        inside = QRect(0, 0, preview.width(), preview.height())
        for atom in preview.graph.atoms.values():
            assert inside.contains(preview.map_point(atom.x, atom.y).toPoint())
        spots = dict(zip([label.tag for label in dialog.labels], preview.label_positions()))
        assert len(spots) == len(dialog.labels)
        for label in dialog.labels:
            if label.kind != "cip":
                continue
            distances = {}
            for atom_id, atom in preview.graph.atoms.items():
                delta = preview.map_point(atom.x, atom.y) - spots[label.tag]
                distances[atom_id] = delta.x() ** 2 + delta.y() ** 2
            assert min(distances, key=distances.get) == label.atoms[0], label.tag


def test_r4s3_unspecified_centers_are_named_and_never_filled_in() -> None:
    canvas = _legacy("C[C@H](O)C(F)/C=C/C")
    dialog = _dialog(canvas)
    values = {label.name: [] for label in dialog.labels}
    for label in dialog.labels:
        values[label.name].append((label.values["current"], label.values["reflected"]))
    assert sorted(values["C"]) == [("R", "S"), ("Sin especificar", "Sin especificar")]
    assert values["C=C"] == [("E", "E")]
    before = {a.id: a.stereo_cip for a in canvas.model.atoms.values()}
    reviews = stereo_sync.legacy_convention_reviews(canvas.model)
    stereo_resolution.apply_stereo_convention_reviews(canvas, reviews, ["reflect"])
    undefined = next(i.atoms[0] for i in dialog.labels if i.values["current"] == "Sin especificar")
    assert canvas.model.atoms[undefined].stereo_cip is before[undefined] is None


def test_r4s3_isotopes_are_shown_even_with_centers_hidden() -> None:
    """El editor no los rotula: sin esto, 2H y H se verían iguales."""
    dialog = _dialog(_legacy("[2H][C@](C)(O)C[N+](C)(C)C"))
    for preview in dialog.previews.values():
        assert "²H" in [item.tag for item in preview.callouts()]
        preview.set_labels_visible(False)
        assert [item.tag for item in preview.callouts()] == ["²H"]


def test_r4s3_labels_are_letters_not_internal_numbers() -> None:
    dialog = _dialog(_legacy(MOLECULES["colesterol"]))
    assert [label.tag for label in dialog.labels] == list("abcdefgh")
    table = dialog.findChild(QWidget, "stereo_table")
    assert table.rowCount() == 8
    for row, label in enumerate(dialog.labels):
        assert [table.item(row, c).text() for c in (1, 2)] == [
            label.values["current"], label.values["reflected"]
        ]
    assert [stereo_review_dialog._tag(i) for i in (25, 26, 27, 52)] == ["z", "aa", "ab", "ba"]


def test_r4s3_ring_double_bonds_do_not_get_ez() -> None:
    """Un anillo pequeño o aromático no tiene configuración E/Z."""
    for smiles in ("C[C@H](O)c1ccccc1", MOLECULES["colesterol"], MOLECULES["esomeprazol"]):
        canvas = _legacy(smiles)
        assert not [i for i in _dialog(canvas).labels if i.kind == "ez"], smiles
        reviews = stereo_sync.legacy_convention_reviews(canvas.model)
        stereo_resolution.apply_stereo_convention_reviews(canvas, reviews, ["keep"])
        assert not [b for b in canvas.model.bonds.values() if b.stereo_ez], smiles
        # Una versión intermedia sí los anotaba: no son una contradicción.
        for bond in canvas.model.bonds.values():
            if int(bond.order) == 2 and not bond.is_aromatic:
                bond.stereo_ez = "Z"
                break
        assert stereo_sync.current_contradictions(canvas.model) == [], smiles


@pytest.mark.parametrize("size, expected", [(6, False), (7, False), (8, True), (10, True)])
def test_r4s3_ring_size_limit_for_ez(size, expected) -> None:
    graph = MolGraph()
    ids = [graph.add_atom("C", float(i), 0.0).id for i in range(size)]
    bonds = [
        graph.add_bond(ids[i], ids[(i + 1) % size], order=2 if i == 0 else 1) for i in range(size)
    ]
    details: dict = {}
    _cip, _ez, error = stereo_sync.derive_drawing_descriptors(graph, details)
    assert error == ""
    assert (bonds[0].id in details["ez_applicable"]) is expected


# --- Elegir ------------------------------------------------------------------


def _shown(canvas) -> StereoReviewDialog:
    dialog = _dialog(canvas)
    dialog.show()
    QApplication.setActiveWindow(dialog)
    QApplication.processEvents()
    return dialog


@pytest.mark.parametrize("how", ["Escape", "X", "Enter", "Intro numérico", "Decidir después"])
def test_r4s3_anything_but_a_choice_defers(how) -> None:
    dialog = _shown(_legacy(MOLECULES["ácido láctico"]))
    keys = {
        "Escape": Qt.Key.Key_Escape, "Enter": Qt.Key.Key_Return,
        "Intro numérico": Qt.Key.Key_Enter,
    }
    if how in keys:
        QTest.keyClick(dialog.focusWidget() or dialog, keys[how])
    elif how == "X":
        dialog.close()
    else:
        _button(dialog, "defer").click()
    assert not dialog.isVisible()
    assert dialog.choice["value"] == "defer"


def test_r4s3_only_defer_is_default_and_has_the_initial_focus() -> None:
    dialog = _shown(_legacy(MOLECULES["ácido láctico"]))
    assert _button(dialog, "defer").isDefault()
    assert not _button(dialog, "keep").isDefault()
    assert not _button(dialog, "reflect").isDefault()
    assert dialog.focusWidget() is _button(dialog, "defer")


@pytest.mark.parametrize("key", ["keep", "reflect"])
def test_r4s3_keyboard_can_choose_on_purpose(key) -> None:
    dialog = _shown(_legacy(MOLECULES["ácido láctico"]))
    for _ in range(20):
        if dialog.focusWidget() is _button(dialog, key):
            break
        QTest.keyClick(dialog.focusWidget(), Qt.Key.Key_Tab)
    assert dialog.focusWidget() is _button(dialog, key)
    QTest.keyClick(dialog.focusWidget(), Qt.Key.Key_Return)
    assert dialog.choice["value"] == key


def _failed(message: str) -> dict:
    return {"cip": {}, "ez": {}, "error": message}


def test_r4s3_unavailable_option_is_disabled_with_a_reason() -> None:
    canvas = _legacy(MOLECULES["2,3-diclorobutano (R,R)"])
    dialog = _dialog(canvas, reflected=_failed(stereo_sync.INSEPARABLE_REVIEW_ERROR))
    assert _button(dialog, "keep").isEnabled()
    assert not _button(dialog, "reflect").isEnabled()
    assert "No disponible" in dialog.findChild(QLabel, "configuration_reflect").text()
    assert {label.values["reflected"] for label in dialog.labels} == {"No calculado"}
    # Sin poder comparar, nada se señala como «cambia».
    assert not any(label.changes for label in dialog.labels)
    _button(dialog, "reflect").click()
    assert dialog.choice["value"] == "defer"


@pytest.mark.parametrize("how", ["error", "excepción"])
def test_r4s3_rdkit_failure_only_allows_deferring(how, monkeypatch) -> None:
    canvas = _legacy(MOLECULES["ácido láctico"])

    def failing(_probe, _details):
        if how == "excepción":
            raise RuntimeError("worker_crashed")
        return {}, {}, "timeout"

    # Se rompe la capa que llama a RDKit, no la función pública.
    monkeypatch.setattr(stereo_sync, "_derive_in_process", failing)
    monkeypatch.setattr(stereo_sync, "_derive_isolated", failing)
    before = _state(canvas)
    dialog = _dialog(canvas)
    assert not _button(dialog, "keep").isEnabled()
    assert not _button(dialog, "reflect").isEnabled()
    assert _button(dialog, "defer").isEnabled()
    assert "No se pudo calcular" in _texts(dialog)
    assert "mismo compuesto" not in _texts(dialog)
    _button(dialog, "defer").click()
    assert _state(canvas) == before


# --- Flujo completo ----------------------------------------------------------


def _answer(monkeypatch, *names):
    """Pulsa botones reales en los diálogos que se abran, en orden."""
    pending, texts = list(names), []

    def run(dialog):
        texts.append(_texts(dialog))
        _button(dialog, pending.pop(0)).click()
        return 0

    monkeypatch.setattr(QDialog, "exec", run)
    return pending, texts


@pytest.mark.parametrize("choice", ["keep", "reflect"])
def test_r4s3_choice_can_be_undone_and_redone(choice, monkeypatch) -> None:
    canvas = ChemusonCanvas()
    pending, _texts_seen = _answer(monkeypatch, choice, "defer")
    file_module.FileController().load_file_into_canvas(str(LEGACY), canvas)
    assert not pending
    assert len(canvas.stereo_pending_reviews) == 1
    after = _state(canvas)
    canvas.undo_stack.undo()
    before = _state(canvas)
    assert len(canvas.stereo_pending_reviews) == 2
    canvas.undo_stack.redo()
    _assert_undo_redo(canvas, before, after)


def test_r4s3_deferring_leaves_no_history(monkeypatch) -> None:
    canvas = ChemusonCanvas()
    _answer(monkeypatch, "defer", "defer")
    file_module.FileController().load_file_into_canvas(str(LEGACY), canvas)
    assert canvas.undo_stack.count() == 0
    assert canvas.undo_stack.isClean()
    assert len(canvas.stereo_pending_reviews) == 2


@pytest.mark.parametrize("how", ["archivo", "recuperación"])
def test_r4s3_reopening_asks_only_for_what_is_left(how, monkeypatch, tmp_path) -> None:
    pending, texts = _answer(monkeypatch, "defer", "reflect")
    canvas = ChemusonCanvas()

    def load(path):
        if how == "archivo":
            file_module.FileController().load_file_into_canvas(str(path), canvas)
            return
        # Un QWidget de verdad: el diálogo real lo necesita como padre.
        window = QWidget()
        vars(window).update(
            _create_document_tab=lambda make_current=True: canvas,
            _apply_toolbar_defaults_to_canvas=lambda _canvas: None,
            tabs=SimpleNamespace(setCurrentWidget=lambda _canvas: None, count=lambda: 1),
            _set_canvas_file_path=lambda _canvas, _path: None,
            _set_active_canvas=lambda _canvas: None,
            _update_total_charge_indicator=lambda: None,
        )
        assert recovery_module.RecoveryController().open_autosave_document(window, str(path))

    load(BRANCH_PENDING)
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]
    saved = _save(canvas, tmp_path / "parcial.cmsn")
    canvas = ChemusonCanvas()
    load(saved)
    assert not pending and len(texts) == 2
    assert _drawn(canvas, "B") == _canonical(B)
    assert canvas.stereo_convention == CURRENT


def test_r4s3_blocked_edit_uses_the_same_dialog(monkeypatch) -> None:
    pending, texts = _answer(monkeypatch, "reflect", "defer", "reflect")
    canvas = ChemusonCanvas()
    file_module.FileController().load_file_into_canvas(str(LEGACY), canvas)
    bonds = len(canvas.model.bonds)
    _join(canvas, "enlace", "B", "A")
    QApplication.processEvents()
    assert not pending
    assert "todavía no se ha aplicado" in texts[-1]
    assert "repite la edición" in texts[-1]
    assert len(canvas.model.bonds) == bonds
    _join(canvas, "enlace", "B", "A")
    assert len(canvas.model.bonds) == bonds + 1


def test_r4s3_blocked_3d_edit_says_so_in_the_dock(monkeypatch) -> None:
    pending, _texts_seen = _answer(monkeypatch, "reflect", "defer", "defer")
    canvas = ChemusonCanvas()
    file_module.FileController().load_file_into_canvas(str(LEGACY), canvas)
    messages = []
    window = SimpleNamespace(
        canvas=canvas,
        _cancel_live_mm_presentation=lambda **_kwargs: None,
        _PENDING_STEREO_STATUS=ChemusonWindow._PENDING_STEREO_STATUS,
        viewport3d_dock=SimpleNamespace(
            set_status=messages.append, selected_bond_order=lambda: (1, False)
        ),
    )
    before = _state(canvas)
    request = (_far_atom(canvas, "B"), _far_atom(canvas, "A"))
    ChemusonWindow._on_viewport_build_bond_requested(window, request)
    assert messages == [ChemusonWindow._PENDING_STEREO_STATUS]
    assert _state(canvas) == before
    QApplication.processEvents()
    assert not pending


# --- Equipos modestos --------------------------------------------------------


@pytest.mark.parametrize("scale", [1.0, 1.25, 1.5])
@pytest.mark.parametrize("screen", [(1024, 768), (1366, 768), (1920, 1080)])
def test_r4s3_fits_small_screens_with_buttons_in_view(screen, scale) -> None:
    available = QRect(0, 0, int(screen[0] / scale), int(screen[1] / scale) - 40)

    class Parent(QWidget):
        def screen(self):
            return SimpleNamespace(availableGeometry=lambda: available)

    parent = Parent()
    dialog = _dialog(_legacy(MOLECULES["colesterol"]), parent)
    dialog.show()
    QApplication.processEvents()
    assert dialog.width() <= available.width()
    assert dialog.height() + 40 <= available.height()
    for name in ("keep", "reflect", "defer"):
        button = _button(dialog, name)
        corner = button.mapTo(dialog, button.rect().bottomRight())
        assert dialog.rect().contains(corner)
        assert button.width() >= button.minimumSizeHint().width()
    # Tampoco se corta nada por la derecha, ni en el ancho mínimo permitido.
    for width in (dialog.width(), dialog.minimumWidth()):
        dialog.resize(width, dialog.height())
        QApplication.processEvents()
        content = dialog.scroll.widget()
        assert content.width() <= dialog.scroll.viewport().width()
        assert content.minimumSizeHint().width() <= dialog.scroll.viewport().width()


def test_r4s3_repaint_and_resize_never_touch_chemistry(monkeypatch) -> None:
    dialog = _shown(_legacy(MOLECULES["morfina"]))
    preview = dialog.previews["keep"]

    def forbidden(*_args, **_kwargs):
        raise AssertionError("química durante el repintado")

    for name in ("derive_drawing_descriptors", "_derive_in_process", "_derive_isolated"):
        monkeypatch.setattr(stereo_sync, name, forbidden)
    graph = deepcopy(preview.graph.atoms)
    cached = preview._pixmap
    assert cached is not None
    preview.repaint()
    assert preview._pixmap is cached
    dialog.resize(500, 420)
    QApplication.processEvents()
    dialog.findChild(QCheckBox).setChecked(False)
    dialog.grab()
    assert preview._pixmap is not cached
    assert preview.graph.atoms == graph
