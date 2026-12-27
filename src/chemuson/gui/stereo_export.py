"""Un único aviso, cancelable, antes de exportar datos químicos.

Reúne lo que el documento no tiene resuelto y lo que el formato no conserva.
Se pregunta con el texto ya generado y sin haber escrito nada: cancelar no deja
archivo, portapapeles ni historial modificados. Las exportaciones gráficas no
pasan por aquí.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Callable, List, Optional

from PyQt6.QtWidgets import QMessageBox

from chemuson.chemio.stereo_losses import FORMAT_NAMES, StereoLosses, stereo_losses
from chemuson.core.model import BondStyle
from chemuson.gui.stereo_review_dialog import fit_button
from chemuson.gui.stereo_resolution import (
    pending_double_bonds,
    review_double_bonds,
    stereo_transfer_problems,
)


@dataclass
class ExportConcerns:
    """Lo que hay que decir antes de exportar; vacío si no hay nada."""

    paragraphs: List[str] = field(default_factory=list)
    # Identificación interna de cada discrepancia, para quien la necesite.
    details: str = ""
    reviewable: bool = False

    def __bool__(self) -> bool:
        return bool(self.paragraphs)


def _count(number: int, one: str, many: str) -> str:
    return f"un {one}" if number == 1 else f"{number} {many}"


def _join(parts: List[str]) -> str:
    return " y ".join([", ".join(parts[:-1]), parts[-1]]) if len(parts) > 1 else parts[0]


def loss_paragraphs(losses: StereoLosses, format_name: str) -> List[str]:
    """Frases sobre lo que el formato pierde o no permite comprobar."""
    kept = []
    if losses.centers:
        kept.append("la configuración R/S de "
                    + _count(losses.centers, "centro quiral", "centros quirales"))
    if losses.double_bonds:
        kept.append("la configuración E/Z de "
                    + _count(losses.double_bonds, "doble enlace", "dobles enlaces"))
    if losses.descriptors:
        kept.append("los descriptores axiales, helicoidales o de cara de "
                    + _count(losses.descriptors, "elemento", "elementos"))
    paragraphs = []
    if kept and format_name == "cml":
        paragraphs.append(
            f"Otros programas no recibirán {_join(kept)}: el CML estándar no lo incluye. "
            "ChemUSON sí lo recuperará al abrir el archivo."
        )
    elif kept:
        paragraphs.append(
            f"El formato {FORMAT_NAMES[format_name]} no conservará {_join(kept)}. El documento "
            "nativo (.cmsn) sí lo conserva."
        )
    unknown = []
    if losses.unverified:
        unknown.append("No se pudo verificar la estereoquímica del resultado.")
    if losses.unchecked_double_bonds:
        unknown.append(
            "No se puede comprobar la geometría de "
            + _count(losses.unchecked_double_bonds, "doble enlace", "dobles enlaces")
            + " con átomos distintos de C, N, P o As."
        )
    if losses.changed:
        unknown.append("La estereoquímica del resultado no coincide con la del dibujo.")
    if unknown:
        paragraphs.append(" ".join(unknown) + " El resultado podría representar una estructura diferente.")
    return paragraphs


def document_concerns(canvas, graph) -> ExportConcerns:
    """Lo que el documento tiene sin resolver en los átomos exportados."""
    problems = stereo_transfer_problems(canvas, graph.atoms)
    concerns = ExportConcerns(details="\n\n".join(problems))
    if problems:
        concerns.paragraphs.append(
            "La estereoquímica de esta estructura está sin resolver: el dibujo y la "
            "configuración guardada pueden no coincidir. El resultado podría representar "
            "una estructura diferente."
        )
    pending = len(pending_double_bonds(canvas, graph))
    if pending:
        concerns.reviewable = True
        concerns.paragraphs.append(
            f"La geometría de {_count(pending, 'doble enlace', 'dobles enlaces')} no está "
            "confirmada y se exportará sin especificar."
        )
    cut = sum(
        1 for atom in graph.atoms.values()
        if canvas.graph.atoms[atom.id].stereo_cip and not atom.stereo_cip
        and sum(atom.id in (b.a1_id, b.a2_id) for b in graph.bonds.values()) >= 3
    )
    if cut:
        concerns.paragraphs.append(
            f"La selección deja fuera un sustituyente de {_count(cut, 'centro quiral', 'centros quirales')}; "
            "se exportará sin configuración."
        )
    return concerns


def ask_about_export(parent, concerns: ExportConcerns, format_name: str) -> str:
    """Muestra el aviso; devuelve `export`, `review` o `cancel`."""
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle(f"Exportar como {FORMAT_NAMES[format_name]}")
    box.setText("\n\n".join(concerns.paragraphs))
    if concerns.details:
        box.setDetailedText(concerns.details)
    roles = QMessageBox.ButtonRole
    review = None
    if concerns.reviewable:
        review = box.addButton("Revisar dobles enlaces…", roles.ActionRole)
    export = box.addButton("Exportar de todos modos", roles.AcceptRole)
    cancel = box.addButton("Cancelar", roles.RejectRole)
    box.setDefaultButton(cancel)
    box.setEscapeButton(cancel)
    for button in box.buttons():
        fit_button(button)
    box.exec()
    clicked = box.clickedButton()
    box.deleteLater()
    if clicked is export:
        return "export"
    return "review" if review is not None and clicked is review else "cancel"


def confirm_export(parent, canvas, concerns: ExportConcerns, format_name: str) -> str:
    """Pregunta si hace falta; tras revisar, quien llama debe volver a empezar."""
    if not concerns:
        return "export"
    decision = ask_about_export(parent, concerns, format_name)
    if decision == "review":
        review_double_bonds(parent, canvas)
    return decision


def checked_export_text(
    parent, canvas, graph, format_name: str, generate: Callable[[object], str]
) -> Optional[str]:
    """Genera el texto, lo comprueba y pregunta una vez; None si se cancela."""
    while True:
        concerns = document_concerns(canvas, graph)
        text = generate(graph)
        concerns.paragraphs += loss_paragraphs(stereo_losses(graph, format_name, text), format_name)
        decision = confirm_export(parent, canvas, concerns, format_name)
        if decision == "export":
            return text
        if decision == "cancel":
            return None
        if graph is not canvas.graph:
            graph = canvas._build_selection_graph(
                set(graph.atoms), [b for b in canvas.graph.bonds.values() if b.id in graph.bonds]
            )


def unspecified_note(graph, format_name: str) -> str:
    """Nota no modal: CML no puede decir «sin especificar» a otros programas."""
    if format_name != "cml" or not any(
        bond.order == 2 and bond.style == BondStyle.WAVY for bond in graph.bonds.values()
    ):
        return ""
    return ". Otros programas pueden leer como definidos los dobles enlaces sin especificar"


def write_text_atomically(filepath: str, text: str) -> None:
    """Escribe el archivo entero o no toca el que hubiera."""
    temp_path = f"{filepath}.tmp"
    try:
        with open(temp_path, "w", encoding="utf-8") as handle:
            handle.write(text)
        os.replace(temp_path, filepath)
    except OSError:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise
