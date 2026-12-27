"""Ronda 4, sección 2b: incertidumbre histórica y contradicción química.

La lista de pendientes dice por qué moléculas falta decidir el *origen*. Una
contradicción entre dibujo y descriptor es otra cosa y se avisa siempre, esté o
no la molécula en la lista.

Los documentos contradictorios son sintéticos: parten de fixtures reales y
cambian un único descriptor o una cuña. El oráculo (`independent_smiles`)
construye el MOL con RDKit desde las coordenadas, sin código de ChemUSON.
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from chemuson.chemio import stereo_sync
from chemuson.chemio.persistence import PersistenceManager
from chemuson.core.model import BondStereo, BondStyle
from chemuson.gui import stereo_export, stereo_resolution
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.bond_commands import ChangeBondCommand
from chemuson.gui.controllers import file_controller as file_module
from chemuson.gui.controllers import recovery_controller as recovery_module
from chemuson.gui.controllers import template_controller as template_module
from test_stereo_cip_round4 import _canvas_from_smiles
from test_stereo_pending_per_molecule_round4s2 import (
    A,
    B,
    BETA4_TWO,
    BRANCH_PENDING,
    CURRENT,
    LEGACY,
    NEW,
    _canonical,
    _drawn,
    _import_smiles,
    _names,
    _save,
    _state,
)

HOW = ["archivo", "recuperación"]
FLIP = {"R": "S", "S": "R"}


class _User:
    """Anota cada pregunta; responde por molécula (átomos → respuesta)."""

    def __init__(self, monkeypatch) -> None:
        self.origin: list[str] = []
        self.conflicts: list[list[dict]] = []
        self.origin_answers: dict[str, str] = {}
        self.conflict_answer = lambda _entries: "defer"
        for module in (file_module, recovery_module, stereo_resolution):
            monkeypatch.setattr(module, "present_stereo_convention_reviews", self._origin)
            monkeypatch.setattr(module, "present_stereo_contradictions", self._conflict)

    def _origin(self, _parent, canvas, reviews):
        names = _names(canvas, reviews)
        self.origin += names
        return [self.origin_answers.get(name, "defer") for name in names]

    def _conflict(self, _parent, _canvas, entries):
        self.conflicts.append([dict(entry) for entry in entries])
        return self.conflict_answer(entries)

    def conflict_ids(self) -> list[list]:
        return [[(e["kind"], e["id"]) for e in entries] for entries in self.conflicts]

    def open(self, path, how="archivo", origin=None, conflict=None) -> ChemusonCanvas:
        self.origin, self.conflicts = [], []
        self.origin_answers = origin or {}
        self.conflict_answer = conflict or (lambda _entries: "defer")
        canvas = ChemusonCanvas()
        if how == "archivo":
            file_module.FileController().load_file_into_canvas(str(path), canvas)
            return canvas
        window = SimpleNamespace(
            _create_document_tab=lambda make_current=True: canvas,
            _apply_toolbar_defaults_to_canvas=lambda _canvas: None,
            tabs=SimpleNamespace(setCurrentWidget=lambda _canvas: None, count=lambda: 1),
            _set_canvas_file_path=lambda _canvas, _path: None,
            _set_active_canvas=lambda _canvas: None,
            _update_total_charge_indicator=lambda: None,
        )
        assert recovery_module.RecoveryController().open_autosave_document(window, str(path))
        return canvas


@pytest.fixture
def user(monkeypatch) -> _User:
    return _User(monkeypatch)


def _edited(source: Path, target: Path, edit) -> Path:
    data = json.loads(source.read_text(encoding="utf-8"))
    edit(data)
    target.write_text(json.dumps(data), encoding="utf-8")
    return target


def _flip_cip(*atom_ids):
    def edit(data) -> None:
        for atom in data["model"]["atoms"]:
            if atom["id"] in atom_ids:
                atom["stereo_cip"] = FLIP[atom["stereo_cip"]]

    return edit


def _derivation_fails(monkeypatch, how="error"):
    """Fallo técnico de RDKit: devuelve error o lanza una excepción."""

    def failing(_graph, details=None):
        if how == "excepción":
            raise RuntimeError("worker_crashed")
        return {}, {}, "drawing_stereo_extract_failed:timeout"

    context = monkeypatch.context()
    patch = context.__enter__()
    patch.setattr(stereo_sync, "derive_drawing_descriptors", failing)
    return lambda: context.__exit__(None, None, None)


# --- El hallazgo -------------------------------------------------------------


@pytest.mark.parametrize("how", HOW)
@pytest.mark.parametrize("change", ["descriptor", "cuña"])
def test_r4s2b_contradiction_outside_the_list_is_reported(change, how, user, tmp_path) -> None:
    """Casos 2, 11 y 15: A resuelta y contradictoria, B pendiente."""

    def swap_wedge(data) -> None:
        bond = next(b for b in data["model"]["bonds"] if b["a1_id"] == 2 and b["style"] == "wedge")
        bond.update(style="hashed", type="hashed", stereo="down")

    path = _edited(
        BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2) if change == "descriptor" else swap_wedge
    )
    saved = {a["id"]: a for a in json.loads(path.read_text())["model"]["atoms"]}
    canvas = user.open(path, how)
    assert user.origin == ["B"], "A no vuelve a recibir la pregunta de origen"
    assert user.conflict_ids() == [[("cip", 2)]]
    assert user.conflicts[0][0]["independent"]
    for atom_id, atom in canvas.model.atoms.items():
        assert (atom.x, atom.y) == (saved[atom_id]["x"], saved[atom_id]["y"])
        assert atom.stereo_cip == saved[atom_id]["stereo_cip"]


@pytest.mark.parametrize("how", HOW)
def test_r4s2b_coherent_partial_document_reports_no_contradiction(how, user) -> None:
    """Caso 1."""
    user.open(BRANCH_PENDING, how)
    assert user.origin == ["B"] and user.conflicts == []


@pytest.mark.parametrize("answer", ["reflect", "keep"])
def test_r4s2b_resolving_b_keeps_the_contradiction_of_a(answer, user, tmp_path) -> None:
    path = _edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2))
    canvas = user.open(path, origin={"B": answer})
    assert user.conflict_ids() == [[("cip", 2)]]
    assert canvas.stereo_pending_reviews == []
    assert [e["id"] for e in canvas.stereo_pending_contradictions] == [2]
    assert canvas.stereo_convention is None
    user.open(_save(canvas, tmp_path / "b.cmsn"))
    assert user.origin == [] and user.conflict_ids() == [[("cip", 2)]]


def test_r4s2b_resolving_a_keeps_b_pending_and_is_undoable(user, tmp_path) -> None:
    """Caso 13."""
    path = _edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2))
    pending = _state(user.open(path))
    canvas = user.open(path, conflict=lambda _entries: "recalculate")
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]
    assert canvas.stereo_pending_contradictions == []
    assert _drawn(canvas, "A") == _canonical(A)
    assert stereo_resolution.unresolved_stereo_contradictions(canvas) == []
    after = _state(canvas)
    for _repeat in range(2):
        canvas.undo_stack.undo()
        assert _state(canvas) == pending
        canvas.undo_stack.redo()
        assert _state(canvas) == after


def test_r4s2b_reflection_is_not_offered_when_it_breaks_other_centers(user, tmp_path) -> None:
    """Reflejar A arreglaría un centro y estropearía el otro."""
    path = _edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2))
    before = _state(user.open(path))
    assert user.conflicts[0][0]["can_reflect"] is False
    canvas = user.open(path, conflict=lambda _entries: "reflect")
    assert _state(canvas) == before
    # Si todos los centros están invertidos, reflejar sí es una respuesta.
    path = _edited(BRANCH_PENDING, tmp_path / "ab.cmsn", _flip_cip(2, 4))
    user.open(path)
    assert user.conflicts[0][0]["can_reflect"] is True


def test_r4s2b_each_molecule_gets_its_own_answer(user) -> None:
    """Caso 4: una respuesta no se aplica a otra molécula."""
    answers = {4: "recalculate", 12: "defer"}
    canvas = user.open(
        BETA4_TWO,
        conflict=lambda entries: answers[min(entry["id"] for entry in entries)],
    )
    assert user.conflict_ids() == [[("cip", 4), ("cip", 6)], [("cip", 12)]]
    assert [e["id"] for e in canvas.stereo_pending_contradictions] == [12]
    (review,) = canvas.stereo_pending_reviews
    assert 12 in review["component"]
    assert canvas.model.atoms[12].stereo_cip == "S"


# --- E/Z ---------------------------------------------------------------------


def test_r4s2b_ez_contradiction_outside_the_list(user, tmp_path, monkeypatch) -> None:
    """Caso 3: A resuelta con E/Z contradictorio, B pendiente."""
    canvas = user.open(LEGACY, origin={"A": "reflect"})
    _import_smiles(canvas, "F/C=C/Br", monkeypatch)
    coherent = _save(canvas, tmp_path / "ez.cmsn")
    double = next(b for b in canvas.model.bonds.values() if b.stereo_ez)

    def flip(data) -> None:
        for bond in data["model"]["bonds"]:
            if bond["id"] == double.id:
                bond["stereo_ez"] = {"E": "Z", "Z": "E"}[bond["stereo_ez"]]

    canvas = user.open(_edited(coherent, tmp_path / "ez2.cmsn", flip))
    assert user.origin == ["B"]
    assert user.conflict_ids() == [[("ez", double.id)]]
    assert user.conflicts[0][0]["can_reflect"] is False, "reflejar no cambia E/Z"
    canvas = user.open(tmp_path / "ez2.cmsn", conflict=lambda _entries: "recalculate")
    assert canvas.model.bonds[double.id].stereo_ez == double.stereo_ez
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]


# --- Tres moléculas y ciclos --------------------------------------------------


@pytest.mark.parametrize("resolved", [("A",), ("A", "B")])
def test_r4s2b_three_molecules(resolved, user, tmp_path, monkeypatch) -> None:
    """Casos 5 y 6: C importada hoy; se decide una parte."""
    canvas = user.open(LEGACY, origin={name: "reflect" for name in resolved})
    _import_smiles(canvas, NEW, monkeypatch)
    reopened = user.open(_save(canvas, tmp_path / "c.cmsn"))
    assert user.origin == [name for name in ("A", "B") if name not in resolved]
    assert user.conflicts == []
    assert _drawn(reopened, "NEW") == _canonical(NEW)
    for name, smiles in (("A", A), ("B", B)):
        if name in resolved:
            assert _drawn(reopened, name) == _canonical(smiles)


@pytest.mark.parametrize("how", HOW)
def test_r4s2b_six_cycles_without_deciding(how, user, tmp_path) -> None:
    """Caso 12."""
    path = _edited(BRANCH_PENDING, tmp_path / "0.cmsn", _flip_cip(2))
    first = None
    for turn in range(1, 7):
        canvas = user.open(path, how)
        assert user.origin == ["B"] and user.conflict_ids() == [[("cip", 2)]]
        path = _save(canvas, tmp_path / f"{turn}.cmsn")
        data = json.loads(path.read_text(encoding="utf-8"))
        assert first is None or data == first
        first = data


def test_r4s2b_document_with_only_contradictions(user, tmp_path) -> None:
    """Caso 7: sin revisiones de origen, sólo la contradicción."""
    canvas = user.open(_edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2)),
                       origin={"B": "reflect"})
    data = json.loads(_save(canvas, tmp_path / "b.cmsn").read_text(encoding="utf-8"))
    assert "stereo_pending" not in data and data["stereo_pending_contradictions"]
    assert "stereo_convention" not in data
    canvas = user.open(tmp_path / "b.cmsn", conflict=lambda _entries: "recalculate")
    assert canvas.stereo_convention == CURRENT


def test_r4s2b_documents_without_list(user, tmp_path) -> None:
    """Casos 8 y 9: antiguo sin marcador y actual con marcador."""
    user.open(LEGACY)
    assert sorted(user.origin) == ["A", "B"] and user.conflicts == []
    canvas = _canvas_from_smiles(A)
    center = next(a for a in canvas.model.atoms.values() if a.stereo_cip)
    path = _save(canvas, tmp_path / "actual.cmsn")
    user.open(path)
    assert user.origin == [] and user.conflicts == []
    user.open(_edited(path, tmp_path / "x.cmsn", _flip_cip(center.id)))
    assert user.origin == [] and user.conflict_ids() == [[("cip", center.id)]]


# --- Fallos de derivación ----------------------------------------------------


@pytest.mark.parametrize("failure", ["error", "excepción"])
def test_r4s2b_failure_is_never_reported_as_consistent(failure, monkeypatch) -> None:
    canvas = _canvas_from_smiles(A)
    assert stereo_resolution.unresolved_stereo_contradictions(canvas) == []
    recover = _derivation_fails(monkeypatch, failure)
    (entry,) = stereo_resolution.unresolved_stereo_contradictions(canvas)
    assert entry["kind"] == "derivation_error"
    recover()
    assert stereo_resolution.unresolved_stereo_contradictions(canvas) == []


@pytest.mark.parametrize("failure", ["error", "excepción"])
def test_r4s2b_temporary_failure_keeps_pending_entries(failure, user, monkeypatch) -> None:
    canvas = user.open(BETA4_TWO)
    canvas.stereo_pending_reviews = []
    pending = list(canvas.stereo_pending_contradictions)
    recover = _derivation_fails(monkeypatch, failure)
    stereo_resolution._refresh_pending(canvas)
    stereo_resolution._finalize_convention_if_ready(canvas)
    assert canvas.stereo_pending_contradictions == pending
    assert canvas.stereo_convention is None, "un fallo no sella el documento"
    recover()


@pytest.mark.parametrize("how", HOW)
def test_r4s2b_opening_during_a_failure_and_reopening_after(how, user, tmp_path, monkeypatch) -> None:
    """Caso 10: el fallo se comunica y, al recuperarse, sólo queda lo real."""
    path = _edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2))
    recover = _derivation_fails(monkeypatch)
    canvas = user.open(path, how, origin={"B": "reflect"})
    assert user.origin == ["B"]
    assert [entry["kind"] for entries in user.conflicts for entry in entries] == ["derivation_error"]
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"], "no se aplicó nada"
    saved = _save(canvas, tmp_path / "fallo.cmsn")
    assert "stereo_convention" not in json.loads(saved.read_text(encoding="utf-8"))
    recover()
    canvas = user.open(saved, how)
    assert user.origin == ["B"] and user.conflict_ids() == [[("cip", 2)]]


def test_r4s2b_editor_route_failure_while_editing_a(user, tmp_path, monkeypatch) -> None:
    """Ruta real del editor: RDKit falla justo al cambiar una cuña de A."""
    canvas = user.open(BRANCH_PENDING)
    wedge = next(b for b in canvas.model.bonds.values()
                 if b.a1_id == 2 and b.style == BondStyle.WEDGE)
    recover = _derivation_fails(monkeypatch)
    canvas.undo_stack.push(ChangeBondCommand(
        canvas.model, canvas, wedge.id, new_style=BondStyle.HASHED, new_stereo=BondStereo.DOWN
    ))
    recover()
    user.open(_save(canvas, tmp_path / "editada.cmsn"))
    assert user.origin == ["B"] and user.conflict_ids() == [[("cip", 2)]]


# --- Exportación y texto ------------------------------------------------------


@pytest.mark.parametrize("export", ["mol", "smiles"])
def test_r4s2b_export_warns_about_molecules_outside_the_list(
    export, user, tmp_path, monkeypatch
) -> None:
    """Caso 14."""
    canvas = user.open(_edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2)),
                       origin={"B": "reflect"})
    canvas.stereo_pending_contradictions = []
    warnings = []
    monkeypatch.setattr(
        stereo_export, "ask_about_export",
        lambda _parent, concerns, _format: warnings.append(concerns.details) or "export",
    )
    context = SimpleNamespace(parent=None, canvas=canvas, show_status=lambda _message: None)
    if export == "mol":
        monkeypatch.setattr(file_module.QFileDialog, "getSaveFileName",
                            staticmethod(lambda *_a, **_k: (str(tmp_path / "x.mol"), "")))
        file_module.FileController().export_mol(context)
    else:
        controller = template_module.TemplateController()
        monkeypatch.setattr(controller, "_start_smiles_export_job", lambda *_args: None)
        controller.on_export_smiles(context)
    assert len(warnings) == 1 and "2" in warnings[0]


def test_r4s2b_independent_box_does_not_claim_an_old_version(user, tmp_path) -> None:
    user.open(_edited(BRANCH_PENDING, tmp_path / "a.cmsn", _flip_cip(2)))
    box, _choice = stereo_resolution._build_contradiction_box(None, user.conflicts[0])
    assert "beta.4" not in box.text()
    assert [b.text() for b in box.buttons() if "reflejar" in b.text().lower()] == []
    data = PersistenceManager.save_to_dict(user.open(tmp_path / "a.cmsn"))
    assert not any("independent" in e for e in data["stereo_pending_contradictions"])
