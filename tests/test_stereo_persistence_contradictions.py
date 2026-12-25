"""Regresiones del Punto 1 (OpenSpec fix-stereo-consistency-followup).

Documentos `.cmsn` reales generados con el código de `94d13645` (beta.4 y
anteriores): moléculas quirales importadas con el dibujo reflejado (Y antigua)
y el CIP original. Al abrir con el código corregido, MOL y SMILES/nombre deben
describir el mismo estereoisómero; la detección es no destructiva y la
resolución deshacible.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from chemuson.chemio.persistence import PersistenceManager
from chemuson.chemio import stereo_sync
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.stereo_resolution import (
    apply_stereo_resolution,
    unresolved_stereo_contradictions,
)

FIXTURES = Path(__file__).parent / "fixtures"
BETA4_DICHLOROBUTANE = FIXTURES / "cmsn_beta4_dichlorobutane.cmsn"
BETA4_TWO_MOLECULES = FIXTURES / "cmsn_beta4_two_molecules.cmsn"
HANDDRAWN_NO_CIP = FIXTURES / "cmsn_handdrawn_no_cip.cmsn"


def _load_canvas(path: Path) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    PersistenceManager.load_from_file(str(path), canvas)
    return canvas


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_beta4_fixture_reports_contradictions_without_rewriting() -> None:
    before = _sha256(BETA4_DICHLOROBUTANE)
    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    assert len(contradictions) == 2
    assert all(entry["kind"] == "cip" for entry in contradictions)
    assert {entry["saved"] for entry in contradictions} == {"S"}
    assert {entry["drawn"] for entry in contradictions} == {"R"}
    # El archivo no se sobrescribe al abrir.
    assert _sha256(BETA4_DICHLOROBUTANE) == before


def test_handdrawn_fixture_without_cip_is_silent() -> None:
    canvas = _load_canvas(HANDDRAWN_NO_CIP)
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    assert unresolved_stereo_contradictions(canvas) == []


def test_multi_molecule_document_reports_every_molecule() -> None:
    canvas = _load_canvas(BETA4_TWO_MOLECULES)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    cip_entries = [entry for entry in contradictions if entry["kind"] == "cip"]
    assert len(cip_entries) == 3
    # La segunda molécula (alanina con CIP S guardado) también aparece.
    assert {entry["id"] for entry in cip_entries} >= {4, 6, 12}


def test_reflect_resolution_clears_contradiction_and_is_undoable() -> None:
    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    positions_before = {a.id: (a.x, a.y) for a in canvas.model.atoms.values()}
    cips_before = {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip}

    assert apply_stereo_resolution(canvas, contradictions, "reflect")
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    # Los descriptores guardados se conservan; cambia el dibujo.
    assert {a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip} == cips_before
    assert any(
        (a.x, a.y) != positions_before[a.id] for a in canvas.model.atoms.values()
    )

    canvas.undo_stack.undo()
    assert {a.id: (a.x, a.y) for a in canvas.model.atoms.values()} == positions_before
    restored = stereo_sync.contradictions_on_load(canvas.model)
    assert len(restored) == 2


def test_recalculate_resolution_clears_contradiction_and_is_undoable() -> None:
    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    positions_before = {a.id: (a.x, a.y) for a in canvas.model.atoms.values()}

    assert apply_stereo_resolution(canvas, contradictions, "recalculate")
    assert stereo_sync.contradictions_on_load(canvas.model) == []
    # El dibujo se conserva; los descriptores siguen al dibujo (R,R).
    assert {a.id: (a.x, a.y) for a in canvas.model.atoms.values()} == positions_before
    assert {
        a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip
    } == {"R"}

    canvas.undo_stack.undo()
    assert {
        a.id: a.stereo_cip for a in canvas.model.atoms.values() if a.stereo_cip
    } == {2: "S", 4: "S"}
    assert len(stereo_sync.contradictions_on_load(canvas.model)) == 2


@pytest.mark.parametrize("choice", ["reflect", "recalculate"])
def test_pending_contradiction_decision_is_undoable(choice: str) -> None:
    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    canvas.stereo_pending_contradictions = contradictions
    canvas.stereo_convention = None
    assert apply_stereo_resolution(canvas, contradictions, choice)
    assert canvas.stereo_pending_contradictions == []
    canvas.undo_stack.undo()
    assert canvas.stereo_pending_contradictions == contradictions
    assert canvas.stereo_convention is None
    canvas.undo_stack.redo()
    assert canvas.stereo_pending_contradictions == []
    canvas.close()


def test_defer_keeps_document_untouched_and_flagged() -> None:
    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    assert apply_stereo_resolution(canvas, contradictions, "defer") is False
    assert unresolved_stereo_contradictions(canvas) == contradictions


def test_load_from_file_returns_contradictions_for_recovery_path() -> None:
    """La recuperación de sesiones comparte `load_from_file` (misma detección)."""
    canvas = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_file(
        str(BETA4_DICHLOROBUTANE), canvas
    )
    assert len(contradictions) == 2


def test_contradiction_dialog_buttons() -> None:
    """Los botones del diálogo de contradicción devuelven la opción correcta."""
    from PyQt6.QtWidgets import QWidget

    from chemuson.gui.stereo_resolution import _build_contradiction_box

    canvas = _load_canvas(BETA4_DICHLOROBUTANE)
    contradictions = stereo_sync.contradictions_on_load(canvas.model)
    parent = QWidget()  # referencia viva: el cuadro es hijo y no puede morir con el padre
    box, choice = _build_contradiction_box(parent, contradictions)
    buttons = [
        b for b in box.findChildren(QWidget)
        if hasattr(b, "text") and b.text()
        in (
            "Conservar descriptor y reflejar dibujo",
            "Conservar dibujo y recalcular descriptores",
            "Decidir después",
        )
    ]
    assert len(buttons) == 3
    buttons[2].click()  # Decidir después
    assert choice["value"] == "defer"
    buttons[0].click()  # Conservar descriptor y reflejar
    assert choice["value"] == "reflect"
    buttons[1].click()  # Conservar dibujo y recalcular
    assert choice["value"] == "recalculate"

# ---------------------------------------------------------------------------
# Corrección 4: el documento queda modificado si hubo resolución.
# ---------------------------------------------------------------------------


def _stub_file_context(canvas, tabs=None):
    from types import SimpleNamespace

    tab_manager = SimpleNamespace(
        set_canvas_file_path=lambda c, p: None,
        discard_canvas=lambda c: None,
        autosave_manager_for=lambda c: None,
    )
    context = SimpleNamespace(
        parent=None,
        canvas=canvas,
        tabs=tabs if tabs is not None else SimpleNamespace(
            setCurrentWidget=lambda w: None, count=lambda: 1
        ),
        tab_manager=tab_manager,
        create_document_tab=lambda make_current=True: canvas,
        apply_toolbar_defaults=lambda c: None,
        set_active_canvas=lambda c: None,
        before_canvas_discard=lambda c: None,
        add_recent_file=lambda p: None,
        refresh_recent_menu=lambda: None,
        update_total_charge_indicator=lambda: None,
        show_status=lambda m: None,
    )
    return context


def test_open_file_path_leaves_document_dirty_after_resolution(monkeypatch) -> None:
    """Con resolución (reflejar/recalcular), open_file_path NO marca clean."""
    from chemuson.gui.controllers import file_controller as fc_module
    from chemuson.gui.controllers.file_controller import FileController

    monkeypatch.setattr(
        fc_module, "present_stereo_convention_reviews",
        lambda _parent, _canvas, reviews: ["defer"] * len(reviews),
    )
    monkeypatch.setattr(
        fc_module, "present_stereo_contradictions", lambda *args, **kwargs: "reflect"
    )
    canvas = ChemusonCanvas()
    context = _stub_file_context(canvas)
    FileController().open_file_path(context, str(BETA4_DICHLOROBUTANE))
    assert canvas.undo_stack.index() >= 1
    assert not canvas.undo_stack.isClean(), (
        "hubo resolución: el documento debe quedar modificado"
    )


def test_open_file_path_defer_keeps_document_clean(monkeypatch) -> None:
    """Sin resolución («Decidir después»), el documento queda clean."""
    from chemuson.gui.controllers import file_controller as fc_module
    from chemuson.gui.controllers.file_controller import FileController

    monkeypatch.setattr(
        fc_module, "present_stereo_convention_reviews",
        lambda _parent, _canvas, reviews: ["defer"] * len(reviews),
    )
    monkeypatch.setattr(
        fc_module, "present_stereo_contradictions", lambda *args, **kwargs: "defer"
    )
    canvas = ChemusonCanvas()
    context = _stub_file_context(canvas)
    FileController().open_file_path(context, str(BETA4_DICHLOROBUTANE))
    assert canvas.undo_stack.isClean()


def test_recovery_leaves_document_dirty_after_resolution(monkeypatch) -> None:
    """La recuperación de sesiones también deja el documento modificado."""
    from types import SimpleNamespace

    from chemuson.gui.controllers import recovery_controller as rc_module
    from chemuson.gui.controllers.recovery_controller import RecoveryController

    monkeypatch.setattr(
        rc_module, "present_stereo_convention_reviews",
        lambda _parent, _canvas, reviews: ["defer"] * len(reviews),
    )
    monkeypatch.setattr(
        rc_module, "present_stereo_contradictions", lambda *args, **kwargs: "recalculate"
    )
    canvas = ChemusonCanvas()
    window = SimpleNamespace(
        _create_document_tab=lambda make_current=True: canvas,
        _apply_toolbar_defaults_to_canvas=lambda c: None,
        tabs=SimpleNamespace(setCurrentWidget=lambda w: None, count=lambda: 1),
        _set_canvas_file_path=lambda c, p: None,
        _set_active_canvas=lambda c: None,
        _update_total_charge_indicator=lambda: None,
    )
    ok = RecoveryController().open_autosave_document(window, str(BETA4_DICHLOROBUTANE))
    assert ok
    assert not canvas.undo_stack.isClean()


def test_manifest_has_stable_prompt_test_ids() -> None:
    """Los node IDs del test de prompt inválido son estables (ids= explícitos)."""
    manifest = Path(__file__).parent.parent / "tests" / "ci" / "expected_pytest_nodeids.txt"
    content = manifest.read_text(encoding="utf-8")
    assert "test_invalid_prompt_is_rejected_before_provider_call[empty_prompt]" in content
    assert "test_invalid_prompt_is_rejected_before_provider_call[request_too_large]" in content
