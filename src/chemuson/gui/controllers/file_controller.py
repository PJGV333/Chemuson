from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Callable

from PyQt6.QtWidgets import QApplication, QFileDialog, QMessageBox, QWidget

from chemuson.chemio import stereo_sync
from chemuson.chemio.cml_io import molgraph_to_cml, read_cml
from chemuson.chemio.persistence import PersistenceManager
from chemuson.chemio.rdkit_io import (
    molfile_to_molgraph,
    molgraph_to_molfile,
)
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.stereo_resolution import (
    ez_review_notice,
    present_stereo_contradictions,
    present_stereo_convention_reviews,
    resolve_opened_document,
)
from chemuson.gui.stereo_export import (
    checked_export_text,
    unspecified_note,
    write_text_atomically,
)


def _isolated_text(name: str):
    """Generador que usa el worker y convierte su error en excepción."""

    def generate(graph) -> str:
        from chemuson.chemio import rdkit_safe

        text, error = getattr(rdkit_safe, name)(graph, timeout_s=5.0)
        if error:
            raise RuntimeError(error)
        return text or ""

    return generate


# Formato de «Copiar como»: (formato que se comprueba, generador).
_COPY_FORMATS = {
    "smiles": ("smiles", _isolated_text("molgraph_to_smiles_isolated")),
    "molfile": ("mol", lambda graph: molgraph_to_molfile(graph)),
    "cml": ("cml", lambda graph: molgraph_to_cml(graph)),
    "inchi": ("inchi", _isolated_text("molgraph_to_inchi_isolated")),
}


@dataclass(slots=True)
class FileWorkflowContext:
    """Dependencias mínimas para abrir/guardar documentos desde la shell principal."""

    parent: QWidget
    canvas: ChemusonCanvas
    tabs: object
    tab_manager: object
    create_document_tab: Callable[[bool], ChemusonCanvas]
    apply_toolbar_defaults: Callable[[ChemusonCanvas], None]
    set_active_canvas: Callable[[ChemusonCanvas], None]
    before_canvas_discard: Callable[[ChemusonCanvas], None]
    add_recent_file: Callable[[str], None]
    refresh_recent_menu: Callable[[], None]
    update_total_charge_indicator: Callable[[], None]
    show_status: Callable[[str], None]


class FileController:
    """Flujos de archivo desacoplados de `ChemusonWindow`."""

    def load_file_into_canvas(self, filepath: str, canvas: ChemusonCanvas) -> bool:
        """Carga un archivo químico dentro de un canvas específico.

        Returns:
            True si se aplicó una resolución de contradicción estereoquímica
            (el documento queda modificado; el llamador no debe marcarlo
            limpio).
        """
        if filepath.lower().endswith(".sdf"):
            raise ValueError("SDF multi-registro no está soportado; abre un archivo MOL (.mol).")
        if filepath.lower().endswith(".cmsn"):
            canvas.clear_canvas()
            contradictions = PersistenceManager.load_from_file(filepath, canvas)
            resolved = resolve_opened_document(
                canvas.window(),
                canvas,
                contradictions,
                present_reviews=present_stereo_convention_reviews,
                present_contradictions=present_stereo_contradictions,
            )
            return resolved

        with open(filepath, "r", encoding="utf-8") as fh:
            text = fh.read()
        if filepath.lower().endswith(".cml"):
            return self._load_cml(text, canvas)
        graph = molfile_to_molgraph(text)
        canvas.clear_canvas()
        canvas._insert_molgraph(graph)

    def _load_cml(self, text: str, canvas: ChemusonCanvas) -> bool:
        """Abre un CML con las mismas preguntas que un documento nativo."""
        document = read_cml(text)
        canvas.clear_canvas()
        canvas._insert_molgraph(document.graph)
        if document.unread_stereo:
            QMessageBox.warning(
                canvas.window(),
                "Estereoquímica no reconocida",
                "Este archivo CML contiene indicaciones estereoquímicas incompletas, "
                "contradictorias o que ChemUSON no reconoce. No se han aplicado: compara la estructura con el original.",
            )
        # Insertar sincroniza los descriptores con el dibujo; los del archivo son
        # los que permiten detectar una contradicción.
        ids = dict(zip(document.graph.atoms, canvas.model.atoms))
        for atom in document.graph.atoms.values():
            canvas.model.atoms[ids[atom.id]].stereo_cip = atom.stereo_cip
        for bond in document.graph.bonds.values():
            inserted = canvas.model.find_bond_between(ids[bond.a1_id], ids[bond.a2_id])
            inserted.stereo_ez = bond.stereo_ez
        # Igual que un `.cmsn` sin marcador: no se sabe si se dibujó o se importó.
        canvas.stereo_needs_legacy_scan = document.legacy
        canvas.stereo_needs_ez_scan = document.undeclared_double_bonds
        return resolve_opened_document(
            canvas.window(),
            canvas,
            stereo_sync.current_contradictions(canvas.model),
            present_reviews=present_stereo_convention_reviews,
            present_contradictions=present_stereo_contradictions,
        )

    def open_recent_file(self, context: FileWorkflowContext, filepath: str) -> None:
        """Abre una entrada reciente si el archivo sigue existiendo."""
        if not filepath or not os.path.exists(filepath):
            QMessageBox.warning(context.parent, "Archivo no encontrado", "El archivo no existe.")
            context.refresh_recent_menu()
            return
        self.open_file_path(context, filepath)

    def open_file_path(self, context: FileWorkflowContext, filepath: str) -> None:
        """Abre un archivo en una pestaña nueva manteniendo el documento actual intacto."""
        if not filepath:
            return
        canvas = context.create_document_tab(True)
        context.apply_toolbar_defaults(canvas)
        try:
            resolved = self.load_file_into_canvas(filepath, canvas)
            if not resolved:
                # Con resolución de contradicciones el documento queda
                # modificado (hay un comando deshacible pendiente).
                canvas.undo_stack.setClean()
            context.tab_manager.set_canvas_file_path(canvas, filepath)
            context.tabs.setCurrentWidget(canvas)
            context.set_active_canvas(canvas)
            context.add_recent_file(filepath)
            context.update_total_charge_indicator()
            context.show_status(ez_review_notice(canvas) or f"Abierto: {filepath}")
        except Exception as exc:
            context.before_canvas_discard(canvas)
            context.tab_manager.discard_canvas(canvas)
            if context.tabs.count() == 0:
                replacement = context.create_document_tab(True)
                context.apply_toolbar_defaults(replacement)
                context.set_active_canvas(replacement)
            QMessageBox.critical(context.parent, "Error", f"No se pudo abrir el archivo:\n{exc}")

    def save_file(self, context: FileWorkflowContext) -> None:
        """Guarda el documento completo en su formato nativo `.cmsn`."""
        filepath = context.tab_manager.file_path_for(context.canvas)
        if filepath and filepath.lower().endswith(".mol"):
            # Un Molfile contiene sólo la estructura y no puede ser la ruta
            # nativa de un documento que también puede tener anotaciones.
            filepath = ""
        selected_filter = ""
        if not filepath:
            filepath, selected_filter = QFileDialog.getSaveFileName(
                context.parent,
                "Guardar documento nativo",
                "",
                "Documento ChemUSON (*.cmsn);;Archivo CML (*.cml);;Todos los archivos (*.*)",
            )
        if not filepath:
            return
        if filepath.lower().endswith(".sdf"):
            QMessageBox.critical(
                context.parent,
                "Formato no soportado",
                "SDF multi-registro no está soportado. Exporta la estructura como MOL (.mol).",
            )
            return
        if filepath.lower().endswith(".mol") or "MOL" in selected_filter.upper():
            QMessageBox.critical(
                context.parent,
                "Exportación molecular",
                "MOL exporta sólo la estructura molecular; no incluye anotaciones de texto ni flechas. "
                "Usa «Exportar como > Estructura molecular (MOL)» para exportarla. "
                "El documento nativo debe guardarse como .cmsn.",
            )
            return
        try:
            note = ""
            autosave_manager = context.tab_manager.autosave_manager_for(context.canvas)
            if filepath.lower().endswith(".cml") or "CML" in selected_filter:
                text = checked_export_text(
                    context.parent, context.canvas, context.canvas.graph, "cml",
                    lambda graph: molgraph_to_cml(graph),
                )
                if text is None:
                    context.show_status("Guardado cancelado")
                    return
                target_path = filepath if filepath.lower().endswith(".cml") else filepath + ".cml"
                write_text_atomically(target_path, text)
                note = unspecified_note(context.canvas.graph, "cml")
                if not filepath.lower().endswith(".cml"):
                    filepath = target_path
            else:
                if not filepath.lower().endswith(".cmsn"):
                    filepath += ".cmsn"
                PersistenceManager.save_to_file(filepath, context.canvas)
            context.tab_manager.set_canvas_file_path(context.canvas, filepath)
            context.canvas.undo_stack.setClean()
            if autosave_manager is not None:
                autosave_manager.cleanup_after_save()
            context.add_recent_file(filepath)
            context.show_status(f"Guardado: {filepath}{note}")
        except Exception as exc:
            QMessageBox.critical(context.parent, "Error", f"No se pudo guardar:\n{exc}")

    def export_mol(self, context: FileWorkflowContext) -> None:
        """Exporta únicamente la estructura molecular, sin mutar el documento."""
        filepath, _selected_filter = QFileDialog.getSaveFileName(
            context.parent,
            "Exportar estructura molecular como MOL",
            "",
            "Molfile — sólo estructura molecular (*.mol)",
        )
        if not filepath:
            return
        if filepath.lower().endswith(".sdf"):
            QMessageBox.critical(
                context.parent,
                "Formato no soportado",
                "SDF multi-registro no está soportado. Exporta como MOL (.mol).",
            )
            return
        target_path = filepath if filepath.lower().endswith(".mol") else filepath + ".mol"
        try:
            molfile = checked_export_text(
                context.parent, context.canvas, context.canvas.graph, "mol",
                lambda graph: molgraph_to_molfile(graph),
            )
            if molfile is None:
                context.show_status("Exportación cancelada")
                return
            write_text_atomically(target_path, molfile)
        except Exception as exc:
            QMessageBox.critical(
                context.parent,
                "Error al exportar estructura molecular",
                f"No se pudo exportar el MOL:\n{exc}",
            )
            return
        context.show_status(
            f"Estructura molecular exportada: {target_path}. MOL no incluye texto ni flechas; "
            "el documento nativo y su estado de guardado no se modificaron."
        )

    def copy_as(self, context: FileWorkflowContext, format_name: str) -> None:
        """Copia la estructura actual en el formato textual solicitado."""
        try:
            clipboard = QApplication.clipboard()
            graph, _bbox = context.canvas._analysis_graph_and_bbox()
            target_graph = graph if graph is not None else context.canvas.graph
            text = ""
            if target_graph.atoms and format_name in _COPY_FORMATS:
                kind, generate = _COPY_FORMATS[format_name]
                text = checked_export_text(
                    context.parent, context.canvas, target_graph, kind, generate
                )
                if text is None:
                    context.show_status("Copia cancelada")
                    return
                note = unspecified_note(target_graph, kind)
            else:
                note = ""
            clipboard.setText(text)
            context.show_status(f"Copiado como {format_name.upper()}{note}")
        except Exception as exc:
            context.show_status(f"Error: {exc}")
