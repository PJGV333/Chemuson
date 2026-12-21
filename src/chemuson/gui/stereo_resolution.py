"""Resolución de contradicciones estereoquímicas al abrir documentos `.cmsn`.

La detección y comparación viven en `chemio.stereo_sync`
(`contradictions_on_load` / `affected_components`); este módulo solo presenta
las opciones al usuario y aplica la elección como comandos deshacibles. El
archivo **nunca** se sobrescribe al abrir.

Opciones (OpenSpec fix-stereo-consistency-followup, punto 1):
1. `reflect`: conservar el descriptor original y reflejar el dibujo del
   componente afectado (comando `MoveAtomsCommand` sobre las coordenadas).
2. `recalculate`: conservar el dibujo y recalcular los descriptores
   (`RecalculateStereoDescriptorsCommand`, con undo exacto).
3. `defer`: decidir después; el documento queda con la contradicción y se
   vuelve a avisar antes de exportar datos químicos
   (`warn_if_unresolved_stereo`).
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from PyQt6.QtWidgets import QMessageBox

from chemuson.chemio import stereo_sync


def unresolved_stereo_contradictions(canvas) -> List[Dict[str, Any]]:
    """Contradicciones vigentes del documento (sin estado; siempre exactas)."""
    try:
        return stereo_sync.contradictions_on_load(canvas.model)
    except Exception:
        return []


def _describe(contradictions: List[Dict[str, Any]]) -> str:
    parts: List[str] = []
    for entry in contradictions:
        kind = entry.get("kind")
        if kind == "derivation_error":
            parts.append(f"no se pudo derivar la estereoquímica del dibujo ({entry.get('error')})")
            continue
        drawn = entry.get("drawn") or "sin descriptor"
        if kind == "cip":
            parts.append(
                f"átomo {entry.get('id')}: guardado {entry.get('saved')}, "
                f"el dibujo indica {drawn}"
            )
        elif kind == "ez":
            parts.append(
                f"enlace doble {entry.get('id')}: guardado {entry.get('saved')}, "
                f"el dibujo indica {drawn}"
            )
    return "; ".join(parts)


def _build_contradiction_box(parent, contradictions):
    """Construye (sin ejecutar) el cuadro de contradicción.

    Devuelve `(box, choice)`: `choice` es un dict mutable cuya clave `value`
    los botones actualizan (`reflect`/`recalculate`/`defer`), para poder
    probar los botones sin abrir el bucle de eventos.
    """
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle("Contradicción estereoquímica en el documento")
    box.setText(
        "Este documento fue guardado con una versión anterior (beta.4 o previa): "
        "el dibujo y los descriptores estereoquímicos guardados pueden describir "
        "estereoisómeros diferentes.\n\n"
        + _describe(contradictions)
        + "\n\nEl archivo no se sobrescribe al abrir; cualquier resolución puede "
        "deshacerse con Undo."
    )
    choice = {"value": None}
    reflect_btn = box.addButton(
        "Conservar descriptor y reflejar dibujo", QMessageBox.ButtonRole.ActionRole
    )
    recalc_btn = box.addButton(
        "Conservar dibujo y recalcular descriptores", QMessageBox.ButtonRole.ActionRole
    )
    defer_btn = box.addButton("Decidir después", QMessageBox.ButtonRole.ActionRole)
    box.setDefaultButton(defer_btn)
    reflect_btn.clicked.connect(lambda: choice.update(value="reflect"))
    recalc_btn.clicked.connect(lambda: choice.update(value="recalculate"))
    defer_btn.clicked.connect(lambda: choice.update(value="defer"))
    return box, choice


def present_stereo_contradictions(parent, canvas, contradictions) -> Optional[str]:
    """Muestra las tres opciones; devuelve `reflect`/`recalculate`/`defer`/None."""
    box, choice = _build_contradiction_box(parent, contradictions)
    box.exec()
    return choice["value"]


def register_load_contradictions(canvas, contradictions) -> None:
    """Registra las contradicciones detectadas al abrir como pendientes.

    Mientras queden pendientes y vigentes, sus componentes están protegidos
    del recálculo automático (`ChemusonCanvas._protected_stereo_components`):
    el descriptor original se conserva de forma recuperable y el aviso antes
    de exportar sigue vigente.
    """
    canvas.stereo_pending_contradictions = list(contradictions or [])


def _refresh_pending(canvas) -> None:
    """Mantiene sólo las contradicciones pendientes que siguen vigentes."""
    pending = getattr(canvas, "stereo_pending_contradictions", None) or []
    if not pending:
        return
    try:
        current_keys = {
            (entry.get("kind"), entry.get("id"))
            for entry in stereo_sync.contradictions_on_load(canvas.model)
        }
    except Exception:
        return
    canvas.stereo_pending_contradictions = [
        entry
        for entry in pending
        if (entry.get("kind"), entry.get("id")) in current_keys
    ]


def apply_stereo_resolution(canvas, contradictions, choice: Optional[str]) -> bool:
    """Aplica la resolución elegida como comando deshacible."""
    if choice == "reflect":
        applied = _apply_reflect(canvas, contradictions)
    elif choice == "recalculate":
        from chemuson.gui.commands.transform_commands import (
            RecalculateStereoDescriptorsCommand,
        )

        canvas.undo_stack.push(
            RecalculateStereoDescriptorsCommand(canvas.model, canvas)
        )
        applied = True
    else:
        applied = False
    _refresh_pending(canvas)
    return applied


def _apply_reflect(canvas, contradictions) -> bool:
    """Opción 1: refleja el dibujo de los componentes afectados (deshacible)."""
    from chemuson.gui.commands.transform_commands import MoveAtomsCommand

    components = stereo_sync.affected_components(canvas.model, contradictions)
    if not components:
        return False
    before: Dict[int, tuple] = {}
    after: Dict[int, tuple] = {}
    for component in components:
        atom_ids = sorted(component)
        centroid_y = sum(canvas.model.atoms[a].y for a in atom_ids) / len(atom_ids)
        for atom_id in atom_ids:
            atom = canvas.model.atoms[atom_id]
            before[atom_id] = (atom.x, atom.y)
            after[atom_id] = (atom.x, 2.0 * centroid_y - atom.y)
    command = MoveAtomsCommand(canvas.model, canvas, before, after)
    # Ni el redo (refleja el dibujo hacia los descriptores guardados) ni el
    # undo (restaura el dibujo reflejado y la contradicción original) deben
    # recalcular descriptores encima: el propósito del comando es alinear el
    # dibujo con lo guardado, no lo contrario.
    command.skip_stereo_sync = True
    canvas.undo_stack.push(command)
    return True


def warn_if_unresolved_stereo(parent, canvas) -> bool:
    """Avisa (sin bloquear) antes de exportar datos químicos contradictorios."""
    contradictions = unresolved_stereo_contradictions(canvas)
    if not contradictions:
        return False
    QMessageBox.warning(
        parent,
        "Contradicción estereoquímica sin resolver",
        "El documento todavía tiene contradicciones entre el dibujo y los "
        "descriptores guardados; los datos exportados pueden describir un "
        "estereoisómero diferente:\n\n" + _describe(contradictions),
    )
    return True
