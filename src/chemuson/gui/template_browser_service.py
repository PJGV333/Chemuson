from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Callable

from PyQt6.QtCore import QPointF, Qt
from PyQt6.QtGui import (
    QAction,
    QBrush,
    QPolygonF,
    QColor,
    QGuiApplication,
    QIcon,
    QPainter,
    QPen,
    QPixmap,
)
from PyQt6.QtWidgets import QMessageBox, QWidget


@dataclass(slots=True)
class TemplateBrowserContext:
    parent: QWidget
    template_library: object
    templates_menu: object
    templates_dock: object
    action_save_template: QAction
    action_template_new_category: QAction
    action_template_import_library: QAction
    action_template_export_library: QAction
    preview_cache: dict[str, QIcon]
    show_status: Callable[[str], None]
    start_template_insert_by_id: Callable[[str], None]
    insert_template: Callable[[str, object], None]
    default_category_user: str


def preview_map_point(
    x: float,
    y: float,
    min_x: float,
    min_y: float,
    scale: float,
    margin: float,
) -> tuple[float, float]:
    """Mapea coordenadas de grafo a píxeles de previsualización.

    Orientación del lienzo Qt (+Y abajo): `y` creciente hacia abajo. NO se
    invierte la Y: la vista previa debe coincidir con lo que se dibuja en el
    lienzo (corrección 2 del OpenSpec fix-stereo-consistency-followup).
    """
    return margin + (x - min_x) * scale, margin + (y - min_y) * scale


class TemplateBrowserService:
    """Presentación y migración de biblioteca de plantillas."""

    @staticmethod
    def _device_pixel_ratio() -> float:
        """Ratio de dispositivo de la pantalla primaria (HiDPI, Fase 7).

        Mismo patrón que :meth:`chemuson.gui.theme.icon_provider.
        IconProvider.application_device_pixel_ratio`: sin aplicación activa
        devuelve 1.0. El contenido químico del thumbnail no cambia; solo la
        escala de render se multiplica por este factor.
        """
        app = QGuiApplication.instance()
        if app is None:
            return 1.0
        screen = app.primaryScreen()
        return float(screen.devicePixelRatio()) if screen is not None else 1.0

    def migrate_legacy_templates(self, context: TemplateBrowserContext) -> None:
        try:
            templates_dir = self._get_templates_dir()
            files = [
                path
                for path in sorted(os.listdir(templates_dir))
                if path.lower().endswith(".mol")
            ]
            if not files:
                return
            existing = {
                (
                    str(template.get("name", "")).strip().lower(),
                    str(template.get("molblock", "")).strip(),
                )
                for template in context.template_library.list_templates()
            }
            changed = False
            for filename in files:
                filepath = os.path.join(templates_dir, filename)
                try:
                    with open(filepath, "r", encoding="utf-8") as handle:
                        molblock = handle.read().strip()
                except Exception:
                    continue
                if not molblock:
                    continue
                name = os.path.splitext(filename)[0].replace("_", " ").strip() or "Plantilla"
                signature = (name.lower(), molblock)
                if signature in existing:
                    continue
                context.template_library.add_template(
                    name=name,
                    category=context.default_category_user,
                    molblock=molblock,
                )
                existing.add(signature)
                changed = True
            if changed:
                context.show_status("Plantillas legadas importadas a la biblioteca.")
        except Exception:
            return

    def template_preview_icon(
        self,
        context: TemplateBrowserContext,
        template_id: str,
    ) -> QIcon:
        cache = context.preview_cache.get(template_id)
        if cache is not None:
            return cache
        icon = QIcon()
        try:
            graph = context.template_library.graph_from_template(template_id)
            if not graph.atoms:
                context.preview_cache[template_id] = icon
                return icon
            pixmap = self._render_template_pixmap(context, graph)
            icon = QIcon(pixmap)
        except Exception:
            icon = QIcon()
        context.preview_cache[template_id] = icon
        return icon

    def _render_template_pixmap(self, context: TemplateBrowserContext, graph) -> QPixmap:
        """Renderiza un grafo de plantilla como pixmap de previsualización.

        Fase 7: HiDPI sin artefactos. El pixmap se renderiza a
        ``(88×56) × dpr`` píxeles físicos y se marca con
        ``setDevicePixelRatio`` para que la UI lo pinte a 88×56 lógicos
        nítido en pantallas de 125/150/200 %. El grafo químico (átomos,
        enlaces, posiciones relativas) NO se modifica: solo cambia la
        escala de render.

        Orden obligatorio (patrón de ``theme.icon_provider._render_svg``):
          1. backing físico ``logical × dpr``;
          2. ``painter.scale(dpr, dpr)`` con DPR = 1 durante el pintado;
          3. dibujar;
          4. ``painter.end()``;
          5. ``setDevicePixelRatio(dpr)`` (nunca 4 y 5 al revés: el
             contenido se dibujaría a escala dpr²).
        """
        logical_w, logical_h = 88, 56
        dpr = self._device_pixel_ratio()
        pixmap = QPixmap(max(1, int(round(logical_w * dpr))),
                        max(1, int(round(logical_h * dpr))))
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.scale(dpr, dpr)  # coordenadas lógicas -> píxeles físicos
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)

        xs = [atom.x for atom in graph.atoms.values()]
        ys = [atom.y for atom in graph.atoms.values()]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        width = max(1.0, max_x - min_x)
        height = max(1.0, max_y - min_y)
        margin = 8.0
        scale = min(
            (logical_w - 2.0 * margin) / width,
            (logical_h - 2.0 * margin) / height,
        )

        def map_point(x: float, y: float) -> tuple[float, float]:
            return preview_map_point(x, y, min_x, min_y, scale, margin)

        bond_pen = QPen(QColor("#222222"))
        bond_pen.setWidth(2)
        bond_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        painter.setPen(bond_pen)
        for bond in graph.bonds.values():
            a1 = graph.get_atom(bond.a1_id)
            a2 = graph.get_atom(bond.a2_id)
            x1, y1 = map_point(a1.x, a1.y)
            x2, y2 = map_point(a2.x, a2.y)
            style_value = getattr(bond.style, "value", bond.style)
            stereo_value = getattr(bond.stereo, "value", bond.stereo)
            directional = style_value in ("wedge", "hashed") or stereo_value in (
                "up",
                "down",
            )
            if not directional:
                painter.drawLine(
                    int(round(x1)), int(round(y1)), int(round(x2)), int(round(y2))
                )
                continue
            # Cuña/rayado con la orientación del lienzo: la punta estrecha va
            # en a1 (estereocentro) y la base/marcas ensanchan hacia a2.
            dx, dy = x2 - x1, y2 - y1
            norm = max(1e-9, (dx * dx + dy * dy) ** 0.5)
            px, py = -dy / norm, dx / norm
            half_width = 3.0
            is_hashed = style_value == "hashed" or stereo_value == "down"
            if is_hashed:
                for t in (0.35, 0.55, 0.75, 0.95):
                    cx, cy = x1 + dx * t, y1 + dy * t
                    width = half_width * t
                    painter.drawLine(
                        int(round(cx - px * width)),
                        int(round(cy - py * width)),
                        int(round(cx + px * width)),
                        int(round(cy + py * width)),
                    )
            else:
                painter.setBrush(QBrush(QColor("#222222")))
                painter.drawPolygon(
                    QPolygonF(
                        [
                            QPointF(x1, y1),
                            QPointF(x2 + px * half_width, y2 + py * half_width),
                            QPointF(x2 - px * half_width, y2 - py * half_width),
                        ]
                    )
                )
                painter.setBrush(Qt.BrushStyle.NoBrush)

        color_map = {
            "N": QColor("#2A56D1"),
            "O": QColor("#D11E1E"),
            "S": QColor("#D48400"),
            "P": QColor("#E66A00"),
            "Cl": QColor("#18B81F"),
            "Br": QColor("#A04300"),
            "I": QColor("#5E2A88"),
        }
        font = painter.font()
        font.setPointSize(8)
        painter.setFont(font)
        for atom in graph.atoms.values():
            if atom.element == "C":
                continue
            x, y = map_point(atom.x, atom.y)
            painter.setPen(color_map.get(atom.element, QColor("#1A1A1A")))
            painter.drawText(int(round(x)) - 6, int(round(y)) + 4, atom.element)
        painter.end()
        # El DPR se asigna después del pintado: el tamaño lógico del
        # backing queda en 88×56 y su contenido ya está en píxeles físicos.
        pixmap.setDevicePixelRatio(dpr)
        return pixmap

    def review_stereo_templates(self, context: TemplateBrowserContext) -> int:
        """Revisión con vista previa de plantillas beta.4 marcadas (punto 2).

        Para cada plantilla con ``stereo_review`` muestra el dibujo actual y
        su versión reflejada (Y invertida, cuñas intactas) y aplica la opción:
        ``flip`` invierte la Y del molblock y recalcula el SMILES; ``keep`` y
        ``skip`` descartan la marca sin tocar el contenido. Devuelve cuántas
        plantillas se revisaron.
        """
        flagged = [
            template
            for template in context.template_library.list_templates()
            if template.get("stereo_review")
        ]
        reviewed = 0
        for template in flagged:
            template_id = str(template.get("id", "")).strip()
            if not template_id:
                continue
            choice = self._review_single_template(context, template)
            if choice == "flip":
                context.template_library.flip_template_stereo(template_id)
            elif choice == "keep":
                context.template_library.dismiss_stereo_review(template_id)
            # «Omitir» (skip) deja la revisión pendiente: sólo Conservar y
            # Reflejar la cierran.
            reviewed += 1
        if reviewed:
            context.show_status(
                f"Revisión estereoquímica de plantillas: {reviewed} resuelta(s)."
            )
            self.refresh_template_views(context)
        return reviewed

    def _flipped_preview_graph(self, template: dict):
        """Grafo de la plantilla con la Y invertida (vista previa «reflejada»)."""
        from chemuson.chemio.rdkit_io import molfile_to_molgraph

        molblock = str(template.get("molblock") or "")
        if not molblock:
            return None
        try:
            graph = molfile_to_molgraph(molblock)
        except Exception:
            return None
        for atom in graph.atoms.values():
            atom.y = -atom.y
        return graph

    def _review_single_template(self, context: TemplateBrowserContext, template: dict) -> str:
        """Diálogo de una plantilla; devuelve ``flip``/``keep``/``skip``."""
        dialog, choice = self._build_review_dialog(context, template)
        dialog.exec()
        return choice["value"]

    def _build_review_dialog(self, context: TemplateBrowserContext, template: dict):
        """Construye (sin ejecutar) el diálogo de revisión.

        Devuelve ``(dialog, choice)`` donde `choice` es un dict mutable con
        clave ``value`` (``skip`` por defecto) que los botones actualizan, para
        poder probar los botones sin abrir el bueno de eventos.
        """
        from PyQt6.QtWidgets import (
            QDialog,
            QDialogButtonBox,
            QHBoxLayout,
            QLabel,
            QVBoxLayout,
        )

        template_id = str(template.get("id", "")).strip()
        choice = {"value": "skip"}
        dialog = QDialog(context.parent)
        dialog.setWindowTitle("Revisión estereoquímica de plantilla")
        layout = QVBoxLayout(dialog)
        layout.addWidget(
            QLabel(
                f"«{template.get('name', '')}» fue guardada con una versión "
                "anterior (beta.4) y su orientación Y es incierta. Compara el "
                "dibujo actual con su versión reflejada (la cuña no cambia):"
            )
        )
        previews = QHBoxLayout()
        current_graph = None
        try:
            current_graph = context.template_library.graph_from_template(template_id)
        except Exception:
            current_graph = None
        flipped_graph = self._flipped_preview_graph(template)
        for caption, graph in (("Actual", current_graph), ("Reflejada", flipped_graph)):
            column = QVBoxLayout()
            column.addWidget(QLabel(caption))
            if graph is not None and graph.atoms:
                view = QLabel()
                view.setPixmap(self._render_template_pixmap(context, graph))
                column.addWidget(view)
            previews.addLayout(column)
        layout.addLayout(previews)
        buttons = QDialogButtonBox(dialog)
        keep_btn = buttons.addButton("Conservar", QDialogButtonBox.ButtonRole.AcceptRole)
        flip_btn = buttons.addButton("Reflejar", QDialogButtonBox.ButtonRole.ActionRole)
        skip_btn = buttons.addButton("Omitir", QDialogButtonBox.ButtonRole.RejectRole)
        keep_btn.clicked.connect(lambda: (choice.update(value="keep"), dialog.accept()))
        flip_btn.clicked.connect(lambda: (choice.update(value="flip"), dialog.accept()))
        skip_btn.clicked.connect(lambda: (choice.update(value="skip"), dialog.reject()))
        layout.addWidget(buttons)
        return dialog, choice


    def refresh_template_views(self, context: TemplateBrowserContext) -> None:
        context.preview_cache.clear()
        grouped = context.template_library.grouped_templates()
        grouped_with_icons: list[dict] = []
        for group in grouped:
            templates = []
            for template in group.get("templates", []):
                entry = dict(template)
                template_id = str(entry.get("id", "")).strip()
                if template_id:
                    entry["icon"] = self.template_preview_icon(context, template_id)
                templates.append(entry)
            grouped_with_icons.append({"name": group.get("name", ""), "templates": templates})
        context.templates_dock.set_templates(grouped_with_icons)
        self.refresh_templates_menu(context)

    def refresh_templates_menu(self, context: TemplateBrowserContext) -> None:
        context.templates_menu.clear()
        grouped = context.template_library.grouped_templates()
        total_templates = 0
        for group in grouped:
            category = str(group.get("name", "")).strip()
            if not category:
                continue
            submenu = context.templates_menu.addMenu(category)
            templates = list(group.get("templates", []))
            if not templates:
                empty = QAction("(Vacío)", context.parent)
                empty.setEnabled(False)
                submenu.addAction(empty)
                continue
            for template in templates:
                template_id = str(template.get("id", "")).strip()
                label = str(template.get("name", "")).strip() or "Plantilla"
                if not template_id:
                    continue
                action = QAction(label, context.parent)
                action.triggered.connect(
                    lambda checked=False, tid=template_id: context.start_template_insert_by_id(tid)
                )
                submenu.addAction(action)
                total_templates += 1
        if total_templates == 0:
            empty = QAction("(Sin plantillas)", context.parent)
            empty.setEnabled(False)
            context.templates_menu.addAction(empty)
        context.templates_menu.addSeparator()
        context.templates_menu.addAction(context.action_save_template)
        context.templates_menu.addAction(context.action_template_new_category)
        context.templates_menu.addAction(context.action_template_import_library)
        context.templates_menu.addAction(context.action_template_export_library)

    def insert_template_from_file(self, context: TemplateBrowserContext, filepath: str) -> None:
        try:
            from chemuson.chemio.rdkit_io import molfile_to_molgraph

            with open(filepath, "r", encoding="utf-8") as handle:
                molblock = handle.read()
            graph = molfile_to_molgraph(molblock)
            name = os.path.splitext(os.path.basename(filepath))[0]
            context.insert_template(name, graph)
        except Exception as exc:
            QMessageBox.critical(context.parent, "Error", f"Error al cargar plantilla:\n{exc}")

    @staticmethod
    def _get_templates_dir() -> str:
        base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        templates_dir = os.path.join(base_dir, "templates")
        if not os.path.exists(templates_dir):
            os.makedirs(templates_dir)
        return templates_dir
