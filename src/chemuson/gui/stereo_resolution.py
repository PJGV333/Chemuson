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
   (`gui.stereo_export`).
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, List, Optional

from PyQt6.QtWidgets import QMessageBox

from chemuson.chemio import stereo_sync


def unresolved_stereo_contradictions(canvas) -> List[Dict[str, Any]]:
    """Contradicciones vigentes de todo el documento.

    Un fallo al comprobar aparece como `derivation_error`: nunca se confunde
    con un documento coherente.
    """
    recover = getattr(canvas, "recover_unverified_stereo", None)
    if callable(recover):
        recover()
    # Se exporta `graph`, que en el lienzo es el mismo objeto que `model`.
    return stereo_sync.current_contradictions(
        canvas.graph, getattr(canvas, "stereo_pending_contradictions", None) or []
    )


def _wedge_removed_ids(entries) -> set[int]:
    return {int(entry["id"]) for entry in entries if entry.get("wedge_removed")}


def _describe(contradictions: List[Dict[str, Any]]) -> str:
    parts: List[str] = []
    for entry in contradictions:
        kind = entry.get("kind")
        if entry.get("after_edit"):
            parts.append(
                "se editó la estructura y RDKit no pudo recalcular su estereoquímica: "
                f"los R/S y E/Z guardados son los anteriores ({entry.get('error')})"
            )
            continue
        if kind == "derivation_error":
            parts.append(f"no se pudo derivar la estereoquímica del dibujo ({entry.get('error')})")
            continue
        if entry.get("wedge_removed"):
            parts.append(
                f"átomo {entry.get('id')}: guardado {entry.get('saved')}, pero se "
                "quitó la cuña que lo definía; recalcular borrará ese descriptor"
            )
            continue
        if entry.get("drawn") is None:
            parts.append(
                f"átomo/enlace {entry.get('id')}: no se pudo derivar R/S o E/Z "
                "del dibujo; no se puede concluir que sea un problema de beta.4"
            )
            continue
        drawn = entry.get("drawn")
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


def _notice(entries) -> str:
    """Motivo por el que se pregunta ahora, si no es la apertura."""
    notice = next((entry["notice"] for entry in entries if entry.get("notice")), "")
    return f"{notice}\n\n" if notice else ""


def _build_contradiction_box(parent, contradictions):
    """Construye (sin ejecutar) el cuadro de contradicción.

    Devuelve `(box, choice)`: `choice` es un dict mutable cuya clave `value`
    los botones actualizan (`reflect`/`recalculate`/`defer`), para poder
    probar los botones sin abrir el bucle de eventos.
    """
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle("Contradicción estereoquímica en el documento")
    derivable = _derivable_contradictions(contradictions)
    if derivable and derivable[0].get("independent"):
        introduction = (
            "El dibujo de esta molécula y la configuración guardada en el archivo "
            "no coinciden. No sabemos cuál de las dos es la correcta."
        )
    elif derivable:
        introduction = (
            "Este documento fue guardado con una versión anterior (beta.4 o previa): "
            "el dibujo y los descriptores estereoquímicos guardados pueden describir "
            "estereoisómeros diferentes."
        )
    else:
        introduction = (
            "No se pudo derivar la estereoquímica del dibujo. Esto no demuestra "
            "que el documento sea beta.4 ni que exista una contradicción."
        )
    box.setText(
        _notice(contradictions)
        + introduction
        + "\n\n"
        + _describe(contradictions)
        + "\n\nEl archivo no se sobrescribe al abrir; cualquier resolución puede "
        "deshacerse con Undo."
    )
    choice = {"value": None}
    reflect_btn = None
    if derivable and derivable[0].get("can_reflect", True):
        reflect_btn = box.addButton(
            "Conservar descriptor y reflejar dibujo", QMessageBox.ButtonRole.ActionRole
        )
    recalc_btn = box.addButton(
        "Conservar dibujo y recalcular descriptores", QMessageBox.ButtonRole.ActionRole
    )
    defer_btn = box.addButton("Decidir después", QMessageBox.ButtonRole.ActionRole)
    box.setDefaultButton(defer_btn)
    if reflect_btn is not None:
        reflect_btn.clicked.connect(lambda: choice.update(value="reflect"))
    recalc_btn.clicked.connect(lambda: choice.update(value="recalculate"))
    defer_btn.clicked.connect(lambda: choice.update(value="defer"))
    return box, choice


def present_stereo_contradictions(parent, canvas, contradictions) -> Optional[str]:
    """Muestra las tres opciones; devuelve `reflect`/`recalculate`/`defer`/None."""
    box, choice = _build_contradiction_box(parent, contradictions)
    box.exec()
    return choice["value"]


def _capture_current(canvas) -> None:
    capture = getattr(canvas.undo_stack, "capture_current", None)
    if callable(capture):
        capture()


def _finalize_convention_if_ready(canvas) -> None:
    """Sella la convención sólo cuando no queda ninguna revisión pendiente."""
    pending_reviews = getattr(canvas, "stereo_pending_reviews", []) or []
    pending_contradictions = getattr(canvas, "stereo_pending_contradictions", []) or []
    if not pending_reviews and not pending_contradictions:
        canvas.stereo_convention = stereo_sync.CURRENT_STEREO_CONVENTION
    else:
        canvas.stereo_convention = None
    _capture_current(canvas)


def register_load_contradictions(canvas, contradictions) -> None:
    """Registra contradicciones sin modificar el archivo ni recalcular."""
    canvas.stereo_pending_contradictions = list(contradictions or [])
    if canvas.stereo_pending_contradictions:
        canvas.stereo_convention = None
    _capture_current(canvas)


def _refresh_pending(canvas) -> None:
    """Mantiene sólo las contradicciones pendientes que siguen vigentes."""
    pending = getattr(canvas, "stereo_pending_contradictions", None) or []
    if not pending:
        return
    canvas.stereo_pending_contradictions = stereo_sync.active_pending_contradictions(
        canvas.model, pending
    )


def _derivable_contradictions(contradictions) -> List[Dict[str, Any]]:
    """Sólo entradas con R/S/E/Z derivable; `None` queda pendiente."""
    return [
        entry for entry in contradictions
        if entry.get("kind") in {"cip", "ez"} and entry.get("drawn") is not None
    ]


def apply_stereo_resolution(canvas, contradictions, choice: Optional[str]) -> bool:
    """Aplica la resolución elegida como comando deshacible."""
    if contradictions and not getattr(canvas, "stereo_pending_contradictions", []):
        canvas.stereo_pending_contradictions = list(contradictions)
    derivable = _derivable_contradictions(contradictions)
    components: List[frozenset] = []
    if choice == "reflect":
        components = _reflectable_components(canvas, derivable)
        applied = _apply_reflect(canvas, components)
    elif choice == "recalculate":
        from chemuson.gui.commands.transform_commands import (
            RecalculateStereoDescriptorsCommand,
        )

        # Recalcular desde el dibujo es la decisión explícita que borra el CIP
        # de un centro pendiente cuya cuña se quitó.
        removed = [entry for entry in contradictions if entry.get("wedge_removed")]
        components = stereo_sync.affected_components(canvas.model, derivable + removed)
        if components:
            canvas.undo_stack.push(
                RecalculateStereoDescriptorsCommand(
                    canvas.model,
                    canvas,
                    components=components,
                    released=_wedge_removed_ids(removed),
                )
            )
            applied = True
        else:
            applied = False
    else:
        applied = False
    _refresh_pending(canvas)
    if applied:
        _close_reviews_of(canvas, components)
    if applied or choice == "defer":
        _finalize_convention_if_ready(canvas)
    else:
        _capture_current(canvas)
    return applied


def _reflectable_components(canvas, contradictions) -> List[frozenset]:
    """Componentes en contradicción que pueden reflejarse enteras.

    Una entrada drawn=None no autoriza a reflejar su componente. Tampoco una
    molécula que una versión intermedia unió a átomos ya resueltos.
    """
    blocked = {
        atom_id
        for review in getattr(canvas, "stereo_pending_reviews", []) or []
        if stereo_sync.review_is_inseparable(canvas.model, review["component"])
        for atom_id in review["component"]
    }
    return [
        component
        for component in stereo_sync.affected_components(
            canvas.model, _derivable_contradictions(contradictions)
        )
        if not component & blocked
    ]


def _reflection_is_an_answer(canvas, group) -> bool:
    """¿Tiene sentido ofrecer la reflexión para esta molécula?

    No, si estropearía otros centros o si sólo hay E/Z, que no cambia.
    """
    return any(entry["kind"] == "cip" for entry in _derivable_contradictions(group)) and any(
        stereo_sync.reflection_fixes_cip(canvas.model, component)
        for component in _reflectable_components(canvas, group)
    )


def _close_reviews_of(canvas, components) -> None:
    """Cierra la revisión de las moléculas cuya contradicción se resolvió.

    Las dos preguntas tratan del mismo dibujo: si la revisión quedara abierta,
    al reabrir se podría reflejar otra vez.
    """
    still_open = stereo_sync.pending_atoms(
        canvas.model, [], canvas.stereo_pending_contradictions
    )
    decided = set().union(*components) - still_open
    canvas.stereo_pending_reviews = [
        review
        for review in getattr(canvas, "stereo_pending_reviews", []) or []
        if not decided & {int(item) for item in review.get("component", [])}
    ]


def _apply_reflect(canvas, components) -> bool:
    """Opción 1: refleja el dibujo de los componentes afectados (deshacible)."""
    from chemuson.gui.commands.transform_commands import MoveAtomsCommand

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


def _same_review(left: dict, right: dict) -> bool:
    left_id = str(left.get("id") or "")
    right_id = str(right.get("id") or "")
    if left_id and right_id:
        return left_id == right_id
    return tuple(left.get("component", [])) == tuple(right.get("component", []))


def register_legacy_stereo_reviews(canvas) -> List[Dict[str, Any]]:
    """Fija qué moléculas del documento abierto siguen pendientes.

    Con lista de pendientes en el archivo, sólo cuentan esas moléculas. La
    detección completa queda para los archivos sin marcador ni lista. Un
    documento sin cuñas/rayados no tiene ambigüedad de origen y se sella.
    """
    if getattr(canvas, "stereo_needs_legacy_scan", False):
        reviews = stereo_sync.legacy_convention_reviews(canvas.model)
        canvas.stereo_needs_legacy_scan = False
    else:
        reviews = stereo_sync.refresh_convention_reviews(
            canvas.model, getattr(canvas, "stereo_pending_reviews", []) or []
        )
    canvas.stereo_pending_reviews = reviews
    _finalize_convention_if_ready(canvas)
    return deepcopy(reviews)


def _ask_contradictions(parent, canvas, entries, present, *, origin_atoms=None, notice="") -> bool:
    """Pregunta por cada molécula en contradicción y aplica su respuesta.

    `origin_atoms`: átomos cuyo origen es dudoso; el resto son contradicciones
    independientes del antiguo problema de orientación (None: todos dudosos).
    """
    resolved = False
    for group in stereo_sync.contradictions_by_molecule(canvas.model, entries):
        atoms = stereo_sync.pending_atoms(canvas.model, [], group)
        extra = {
            "can_reflect": _reflection_is_an_answer(canvas, group),
            "independent": origin_atoms is not None and not atoms & origin_atoms,
            "notice": notice,
        }
        choice = present(parent, canvas, [{**entry, **extra} for entry in group])
        if choice == "reflect" and not extra["can_reflect"]:
            choice = "defer"
        resolved = apply_stereo_resolution(canvas, group, choice) or resolved
    return resolved


def resolve_opened_document(
    parent, canvas, contradictions, *, present_reviews, present_contradictions
) -> bool:
    """Reglas únicas al abrir un `.cmsn` o recuperar una sesión.

    Devuelve True si se aplicó alguna resolución (el documento queda
    modificado).
    """
    register_ez_reviews(canvas)
    register_load_contradictions(canvas, contradictions)
    scanned = getattr(canvas, "stereo_needs_legacy_scan", False)
    reviews = register_legacy_stereo_reviews(canvas)
    origin_atoms = None if scanned else stereo_sync.pending_atoms(canvas.model, reviews, [])
    resolved = False
    if reviews:
        choices = present_reviews(parent, canvas, reviews)
        resolved = apply_stereo_convention_reviews(canvas, reviews, choices)
    # Decidir la convención puede eliminar una contradicción; se reevalúa el
    # estado actual antes de mostrar el otro diálogo.
    remaining = unresolved_stereo_contradictions(canvas)
    if remaining:
        register_load_contradictions(canvas, remaining)
        resolved = _ask_contradictions(
            parent, canvas, remaining, present_contradictions, origin_atoms=origin_atoms
        ) or resolved
    return resolved


def register_ez_reviews(canvas) -> None:
    """Fija los dobles enlaces por confirmar de un documento recién abierto.

    No pregunta: son frecuentes y casi nunca urgentes. Se avisa en la barra de
    estado y, antes de exportar, donde sí cambia el resultado.
    """
    known = None if canvas.stereo_needs_ez_scan else set(canvas.stereo_pending_ez)
    canvas.stereo_pending_ez = stereo_sync.ez_review(canvas.model, known)["bonds"]
    canvas.stereo_needs_ez_scan = False


def ez_review_notice(canvas) -> str:
    """Aviso no modal tras abrir; vacío si no hay nada que confirmar."""
    count = len(canvas.stereo_pending_ez)
    if not count:
        return ""
    subject = (
        "Hay 1 doble enlace cuya geometría E/Z no está confirmada"
        if count == 1
        else f"Hay {count} dobles enlaces cuya geometría E/Z no está confirmada"
    )
    return f"{subject}. Puedes revisarla en Estructura › Revisar geometría de dobles enlaces."


def review_double_bonds(parent, canvas) -> bool:
    """Pregunta por los dobles enlaces pendientes; True si algo se decidió."""
    review = stereo_sync.ez_review(canvas.model, set(canvas.stereo_pending_ez))
    canvas.stereo_pending_ez = review["bonds"]
    _capture_current(canvas)
    if not review["bonds"]:
        QMessageBox.information(
            parent,
            "Revisar geometría de dobles enlaces",
            "No hay dobles enlaces con una geometría pendiente de confirmar.",
        )
        return False
    from chemuson.gui.ez_review_dialog import EzReviewDialog

    dialog = EzReviewDialog(parent, canvas, review)
    dialog.exec()
    choices = dialog.choices
    dialog.deleteLater()
    return apply_ez_choices(canvas, choices)


def apply_ez_choices(canvas, choices: Dict[int, str]) -> bool:
    """Aplica `{enlace: "keep"|"unspecified"}` en una sola acción deshacible."""
    decided = {i: c for i, c in choices.items() if c in {"keep", "unspecified"}}
    if not decided:
        return False
    from chemuson.gui.commands.transform_commands import ResolveDoubleBondGeometryCommand

    canvas.undo_stack.push(ResolveDoubleBondGeometryCommand(
        canvas.model,
        canvas,
        keep=[i for i, choice in decided.items() if choice == "keep"],
        pending=[i for i in canvas.stereo_pending_ez if i not in decided],
    ))
    return True


_RESOLVE_FIRST = (
    "La edición todavía no se ha aplicado. Primero indica cuál es la "
    "estereoquímica correcta de esta molécula; después, repite la edición."
)


def resolve_before_edit(parent, canvas, atom_ids) -> bool:
    """Pide resolver las moléculas pendientes que una edición iba a mezclar."""
    atom_ids = {int(item) for item in atom_ids}
    canvas.stereo_pending_reviews = stereo_sync.refresh_convention_reviews(
        canvas.model, canvas.stereo_pending_reviews
    )
    reviews = [
        {**deepcopy(review), "notice": _RESOLVE_FIRST}
        for review in canvas.stereo_pending_reviews
        if atom_ids & set(review["component"])
    ]
    reviewed = stereo_sync.pending_atoms(canvas.model, reviews, [])
    resolved = False
    if reviews:
        choices = present_stereo_convention_reviews(parent, canvas, reviews)
        resolved = apply_stereo_convention_reviews(canvas, reviews, choices)
    molecules = set().union(*stereo_sync.connected_components(canvas.model, atom_ids))
    remaining = stereo_sync.contradictions_in_atoms(
        canvas.model, unresolved_stereo_contradictions(canvas), molecules
    )
    if remaining:
        resolved = _ask_contradictions(
            parent,
            canvas,
            remaining,
            present_stereo_contradictions,
            origin_atoms=reviewed,
            notice=_RESOLVE_FIRST,
        ) or resolved
    else:
        # Lo que el usuario ya corrigió a mano no debe bloquear más ediciones.
        _refresh_pending(canvas)
        _finalize_convention_if_ready(canvas)
    return resolved


def _build_legacy_convention_dialog(parent, canvas, review: dict, position=(1, 1)):
    """Construye el diálogo de una molécula sin ejecutar `exec()`."""
    from chemuson.gui.stereo_review_dialog import StereoReviewDialog

    dialog = StereoReviewDialog(parent, canvas, review, position)
    return dialog, dialog.choice


def present_stereo_convention_reviews(parent, canvas, reviews) -> List[Optional[str]]:
    """Pregunta una vez por molécula y devuelve una elección por revisión."""
    choices: List[Optional[str]] = []
    for index, review in enumerate(reviews, start=1):
        dialog, choice = _build_legacy_convention_dialog(
            parent, canvas, review, (index, len(reviews))
        )
        dialog.exec()
        choices.append(choice["value"])
        # Libera ya los lienzos de las vistas previas.
        dialog.deleteLater()
    return choices


def _document_state(canvas) -> dict:
    provider = getattr(canvas, "_capture_stereo_document_state", None)
    if callable(provider):
        return deepcopy(provider())
    return {
        "convention": getattr(canvas, "stereo_convention", None),
        "pending_reviews": deepcopy(getattr(canvas, "stereo_pending_reviews", []) or []),
        "pending_contradictions": deepcopy(
            getattr(canvas, "stereo_pending_contradictions", []) or []
        ),
    }


def apply_stereo_convention_reviews(canvas, reviews, choices) -> bool:
    """Aplica keep/reflect por componente y deja defer fuera del comando."""
    if isinstance(choices, dict):
        choice_values = [choices.get(str(review.get("id"))) for review in reviews]
    elif isinstance(choices, str) or choices is None:
        choice_values = [choices for _review in reviews]
    else:
        choice_values = list(choices)
    applied_any = False
    for index, review in enumerate(reviews):
        choice = choice_values[index] if index < len(choice_values) else None
        if choice not in {"keep", "reflect"}:
            continue
        component = [int(item) for item in review.get("component", []) if int(item) in canvas.model.atoms]
        if not component:
            continue
        option = review.get("current" if choice == "keep" else "reflected", {})
        if option.get("error"):
            continue
        if choice == "reflect" and stereo_sync.review_is_inseparable(canvas.model, component):
            continue
        before_document = _document_state(canvas)
        before_positions = {
            atom_id: (float(canvas.model.atoms[atom_id].x), float(canvas.model.atoms[atom_id].y))
            for atom_id in component
        }
        probe = deepcopy(canvas.model)
        after_positions = dict(before_positions)
        if choice == "reflect":
            after_positions = stereo_sync.reflected_component_positions(probe, component)
            for atom_id, (_x, y) in after_positions.items():
                probe.atoms[atom_id].y = y
        cip, ez, error = stereo_sync.derive_drawing_descriptors(probe)
        if error:
            continue
        after_probe = deepcopy(probe)
        pending = before_document.get("pending_contradictions", [])
        stereo_sync.apply_derived_component_descriptors(
            after_probe,
            component,
            cip,
            ez,
            released=_wedge_removed_ids(
                stereo_sync.active_pending_contradictions(canvas.model, pending)
            ),
        )
        before_cip = {
            atom_id: getattr(canvas.model.atoms[atom_id], "stereo_cip", None)
            for atom_id in component
        }
        after_cip = {
            atom_id: getattr(after_probe.atoms[atom_id], "stereo_cip", None)
            for atom_id in component
        }
        component_bonds = [
            bond for bond in canvas.model.bonds.values()
            if bond.a1_id in component and bond.a2_id in component
        ]
        before_ez = {bond.id: getattr(bond, "stereo_ez", None) for bond in component_bonds}
        after_ez = {
            bond.id: getattr(after_probe.bonds[bond.id], "stereo_ez", None)
            for bond in component_bonds
        }
        after_document = deepcopy(before_document)
        after_document["pending_reviews"] = [
            item for item in before_document.get("pending_reviews", [])
            if not _same_review(item, review)
        ]
        # El estado actual es la fuente de verdad: se quitan los pendientes
        # resueltos y se conservan los de las demás moléculas.
        after_document["pending_contradictions"] = deepcopy(
            stereo_sync.current_contradictions(after_probe, pending)
        )
        if not after_document["pending_reviews"] and not after_document["pending_contradictions"]:
            after_document["convention"] = stereo_sync.CURRENT_STEREO_CONVENTION
        else:
            after_document["convention"] = None
        from chemuson.gui.commands.transform_commands import ResolveLegacyStereoCommand

        command = ResolveLegacyStereoCommand(
            canvas.model,
            canvas,
            component=component,
            before_positions=before_positions,
            after_positions=after_positions,
            before_cip=before_cip,
            after_cip=after_cip,
            before_ez=before_ez,
            after_ez=after_ez,
            before_document=before_document,
            after_document=after_document,
            text="Conservar dibujo y derivar estereo" if choice == "keep" else "Reflejar Y y derivar estereo",
        )
        canvas.undo_stack.push(command)
        _refresh_pending(canvas)
        _finalize_convention_if_ready(canvas)
        applied_any = True
    return applied_any


def stereo_transfer_problems(canvas, atom_ids=None) -> List[str]:
    """Motivos por los que no se garantiza la identidad de lo que se transfiere.

    `atom_ids` son los átomos que salen del documento (None: todos). Lo que le
    pase a otra molécula no es asunto de esta transferencia. No modifica nada
    salvo reintentar una comprobación que había fallado.
    """
    contradictions = unresolved_stereo_contradictions(canvas)
    reviews = list(getattr(canvas, "stereo_pending_reviews", []) or [])
    if atom_ids is not None:
        atom_ids = {int(item) for item in atom_ids}
        contradictions = stereo_sync.contradictions_in_atoms(canvas.graph, contradictions, atom_ids)
        reviews = [
            review for review in reviews
            if atom_ids & {int(item) for item in review.get("component", [])}
        ]
    details = []
    if reviews:
        details.append(
            "Hay componentes sin resolver la convención estereoquímica "
            "heredada; no se debe exportar como si el origen fuese conocido."
        )
    if contradictions:
        details.append(_describe(contradictions))
    return details


def pending_double_bonds(canvas, graph) -> List[int]:
    """Dobles enlaces de `graph` cuya geometría sigue sin confirmar."""
    pending = set(getattr(canvas, "stereo_pending_ez", None) or [])
    return [i for i in graph.bonds if i in pending]


def stereo_copy_notice(canvas, graph, *, molfile: str) -> str:
    """Mensaje no modal para Ctrl+C; vacío si no hay nada que advertir.

    La copia interna conserva los pendientes y no necesita aviso; el problema
    son los formatos que leerán otros programas.
    """
    if not molfile:
        return (
            "Copiado para ChemUSON y como imagen. No se pudo generar una estructura "
            "química fiable para otros programas."
        )
    from chemuson.chemio.stereo_losses import stereo_losses

    if stereo_transfer_problems(canvas, graph.atoms):
        return (
            "Copiado. La estereoquímica de la selección no está comprobada: otros "
            "programas pueden recibir un isómero distinto."
        )
    if pending_double_bonds(canvas, graph):
        return (
            "Copiado. Otros programas recibirán sin especificar los dobles enlaces cuya "
            "geometría no está confirmada."
        )
    losses = stereo_losses(graph, "mol", molfile)
    if losses.lost or losses.uncertain:
        return (
            "Copiado. ChemUSON conserva toda la estereoquímica; otros programas pueden "
            "no recibirla completa."
        )
    return ""
