"""Diálogo «Revisar estereoquímica» para moléculas de origen desconocido.

Sólo presenta y pregunta: recibe una revisión ya calculada por
`chemio.stereo_sync` y devuelve la elección. No calcula química ni modifica el
documento. Las estructuras las dibuja un lienzo oculto, es decir, el mismo
renderizador del editor, sobre una copia del grafo.
"""

from __future__ import annotations

import math
from copy import deepcopy
from typing import Any, Dict, List, Optional

from PyQt6.QtCore import QPointF, QRectF, QSize, Qt
from PyQt6.QtGui import QColor, QPainter, QPen, QPixmap
from PyQt6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QFrame,
    QGridLayout,
    QHeaderView,
    QLabel,
    QScrollArea,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemuson.chemio import stereo_sync

OPTIONS = {
    "keep": ("current", "La dibujé a mano", "Conservar el dibujo actual."),
    "reflect": (
        "reflected",
        "La importé desde SMILES o MOL",
        "Corregir la orientación del dibujo: se voltea de arriba abajo, con las mismas cuñas.",
    ),
}
_WHY = (
    "Los programas químicos miden la altura hacia arriba y la pantalla, hacia "
    "abajo. Algunas versiones anteriores de ChemUSON no lo tenían en cuenta al "
    "importar: el dibujo quedaba volteado con las mismas cuñas y mostraba la "
    "configuración contraria. Lo dibujado a mano no tenía ese problema.\n\n"
    "Si importaste la molécula y después cambiaste cuñas a mano, ninguna de las "
    "dos respuestas es segura: compara ambas estructuras con una referencia."
)
_BADGE_RADIUS = 8.0
_NOT_CALCULATED = "No calculado"
_SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
# Hasta aquí la configuración cabe bajo cada estructura; si no, va en una tabla.
_MAX_INLINE_CENTERS = 4


class StereoLabel:
    """Un centro o doble enlace, con lo que vale en cada alternativa."""

    def __init__(self, tag: str, kind: str, atoms: List[int], name: str, values) -> None:
        self.tag = tag
        self.kind = kind
        self.atoms = atoms
        self.name = name
        self.values: Dict[str, str] = values

    @property
    def changes(self) -> bool:
        values = set(self.values.values())
        return len(values) > 1 and _NOT_CALCULATED not in values


def _tag(index: int) -> str:
    """a, b, …, z, aa, ab… Letras: no se confunden con localizadores IUPAC."""
    text = ""
    index += 1
    while index:
        index, digit = divmod(index - 1, 26)
        text = chr(ord("a") + digit) + text
    return text


def stereo_labels(graph, review: Dict[str, Any]) -> List[StereoLabel]:
    """Centros y dobles enlaces de la revisión, sin inventar configuraciones."""
    options = {side: review.get(side, {}) or {} for side in ("current", "reflected")}

    def value(side: str, kind: str, item: int) -> str:
        option = options[side]
        if option.get("error"):
            return _NOT_CALCULATED
        label = (option.get(kind, {}) or {}).get(str(item))
        if label:
            return str(label)
        missing = "unspecified" if kind == "cip" else "unspecified_ez"
        return "Sin especificar" if item in option.get(missing, []) else "No determinado"

    def items(*keys: str) -> List[int]:
        return sorted({int(i) for option in options.values() for key in keys for i in option.get(key) or []})

    result: List[StereoLabel] = []
    for atom_id in items("cip", "unspecified", "unlabeled"):
        atom = graph.atoms[atom_id]
        values = {side: value(side, "cip", atom_id) for side in options}
        result.append(StereoLabel(_tag(len(result)), "cip", [atom_id], atom.element, values))
    for bond_id in items("ez", "unspecified_ez"):
        bond = graph.bonds[bond_id]
        name = f"{graph.atoms[bond.a1_id].element}={graph.atoms[bond.a2_id].element}"
        values = {side: value(side, "ez", bond_id) for side in options}
        result.append(
            StereoLabel(_tag(len(result)), "ez", [bond.a1_id, bond.a2_id], name, values)
        )
    return result


class MoleculePreview(QWidget):
    """Vista previa con el renderizador del editor y etiquetas superpuestas.

    La escena se construye una vez. Al cambiar de tamaño sólo se vuelve a
    pintar; la química no se recalcula.
    """

    def __init__(self, graph, source_canvas, labels: List[StereoLabel], parent=None) -> None:
        super().__init__(parent)
        from chemuson.gui.canvas import ChemusonCanvas

        self.graph = graph
        self.labels = labels
        # El editor no rotula los isótopos y aquí pueden decidir el centro.
        self.isotopes = [
            StereoLabel(f"{str(atom.isotope).translate(_SUPERSCRIPT)}{atom.element}",
                        "isotope", [atom_id], atom.element, {})
            for atom_id, atom in graph.atoms.items() if atom.isotope
        ]
        self.show_labels = True
        self.peer: Optional["MoleculePreview"] = None
        self._pixmap: Optional[QPixmap] = None
        self._pixmap_key: tuple = ()
        canvas = ChemusonCanvas(self)
        canvas.hide()
        canvas.state = deepcopy(source_canvas.state)
        canvas.state.selected_atoms, canvas.state.selected_bonds = set(), set()
        canvas.state.numbering_enabled = False
        canvas.drawing_style = source_canvas.drawing_style
        canvas._group_anchor_overrides = {
            atom_id: anchor
            for atom_id, anchor in source_canvas._group_anchor_overrides.items()
            if atom_id in graph.atoms
        }
        canvas.model.atoms = dict(graph.atoms)
        canvas.model.bonds = dict(graph.bonds)
        canvas.rebuild_persistence_view()
        self._canvas = canvas
        self.bounds = canvas._render_scene_bounds() or QRectF(0, 0, 1, 1)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMinimumSize(130, 130)

    def sizeHint(self) -> QSize:
        return QSize(330, 230)

    def _own_scale(self) -> float:
        """Escala con la que cabe la mayor de las dos vistas en este hueco."""
        both = [self.bounds] + ([self.peer.bounds] if self.peer else [])
        margin = 2.0 * (_BADGE_RADIUS * 2.0 + 8.0)
        return min(
            (self.width() - margin) / max(rect.width() for rect in both),
            (self.height() - margin) / max(rect.height() for rect in both),
            1.6,
        )

    def molecule_scale(self) -> float:
        """Escala común: las dos estructuras se ven siempre del mismo tamaño."""
        scale = self._own_scale()
        return max(0.05, min(scale, self.peer._own_scale()) if self.peer else scale)

    def map_point(self, x: float, y: float) -> QPointF:
        scale, center = self.molecule_scale(), self.bounds.center()
        return QPointF(
            self.width() / 2.0 + (x - center.x()) * scale,
            self.height() / 2.0 + (y - center.y()) * scale,
        )

    def set_labels_visible(self, visible: bool) -> None:
        self.show_labels = bool(visible)
        self.update()

    def paintEvent(self, _event) -> None:
        scale, ratio = self.molecule_scale(), self.devicePixelRatioF()
        key = (self.width(), self.height(), round(scale, 5), ratio, self.show_labels)
        if self._pixmap is None or key != self._pixmap_key:
            self._pixmap, self._pixmap_key = self._render(scale, ratio), key
        painter = QPainter(self)
        painter.drawPixmap(0, 0, self._pixmap)

    def _render(self, scale: float, ratio: float) -> QPixmap:
        pixmap = QPixmap(math.ceil(self.width() * ratio), math.ceil(self.height() * ratio))
        pixmap.setDevicePixelRatio(ratio)
        # Papel blanco también en el tema oscuro, como la hoja del editor.
        pixmap.fill(QColor("#FFFFFF"))
        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        source = QRectF(0, 0, self.width() / scale, self.height() / scale)
        source.moveCenter(self.bounds.center())
        self._canvas._with_hidden_render_items(
            lambda: self._canvas.scene.render(
                painter, QRectF(0, 0, self.width(), self.height()), source
            )
        )
        self._paint_labels(painter)
        painter.setPen(QPen(QColor("#94A3B8"), 1.0))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRect(QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0))
        painter.end()
        return pixmap

    def callouts(self) -> List[StereoLabel]:
        """Etiquetas visibles; las de isótopo no se ocultan."""
        return (self.labels if self.show_labels else []) + self.isotopes

    def label_positions(self) -> List[QPointF]:
        """Sitio de cada una de `callouts()`: cerca de su centro y lejos del dibujo."""
        points = {i: self.map_point(a.x, a.y) for i, a in self.graph.atoms.items()}
        segments = [(points[b.a1_id], points[b.a2_id]) for b in self.graph.bonds.values()]
        if self.peer is None:
            # Vista de dobles enlaces: cuenta también su segunda línea.
            gap = 4.5 * self.molecule_scale()
            for bond, (start, end) in zip(list(self.graph.bonds.values()), list(segments)):
                length = _distance(start, end)
                if bond.order == 2 and length > 0:
                    shift = QPointF(-(end.y() - start.y()), end.x() - start.x()) * (gap / length)
                    segments += [(start + shift, end + shift), (start - shift, end - shift)]
        # Sólo estorban los rótulos visibles: los carbonos suelen ser vértices.
        texts = [
            points[i] for i, a in self.graph.atoms.items()
            if a.element != "C" or a.charge or a.isotope or a.is_explicit
        ]
        text_radius = 11.0 * self.molecule_scale()
        placed: List[QPointF] = []
        limit = _BADGE_RADIUS + 2.0
        for label in self.callouts():
            anchor = sum((points[i] for i in label.atoms), QPointF()) / len(label.atoms)
            best, best_score = anchor, -math.inf
            others = [point for i, point in points.items() if i not in label.atoms]
            for distance in (22.0, 27.0, 33.0) if label.kind == "isotope" else (15.0, 20.0, 26.0, 33.0):
                for step in range(24):
                    angle = math.pi * step / 12.0
                    spot = anchor + QPointF(math.cos(angle), math.sin(angle)) * distance
                    if not (limit <= spot.x() <= self.width() - limit
                            and limit <= spot.y() <= self.height() - limit):
                        continue
                    free = min(
                        [_distance_to_segment(spot, *segment) for segment in segments]
                        + [_distance(spot, text) - text_radius for text in texts]
                        + [_distance(spot, other) - _BADGE_RADIUS for other in placed]
                    ) - _BADGE_RADIUS
                    # Más cerca de su centro que de cualquier otro átomo.
                    lead = min([_distance(spot, other) for other in others], default=99.0) - distance
                    # Con 3 px libres basta; después se prefiere lo más cercano.
                    score = min(free, 3.0) * 10.0 + min(lead, 6.0) * 3.0 - distance
                    if score > best_score:
                        best, best_score = spot, score
            placed.append(best)
        return placed

    def _paint_labels(self, painter: QPainter) -> None:
        font = painter.font()
        font.setBold(True)
        for label, spot in zip(self.callouts(), self.label_positions()):
            anchor = sum(
                (self.map_point(self.graph.atoms[i].x, self.graph.atoms[i].y) for i in label.atoms),
                QPointF(),
            ) / len(label.atoms)
            if label.kind != "isotope":  # Junto a la H, la línea parecería un enlace.
                painter.setPen(QPen(QColor("#155E75"), 1.0))
                painter.drawLine(anchor, spot)
            box = QRectF(0, 0, 4 * _BADGE_RADIUS, 2 * _BADGE_RADIUS)
            box.moveCenter(spot)
            font.setPixelSize(15 if label.kind == "isotope" else 11)
            painter.setFont(font)
            if label.kind == "isotope":
                text_box = painter.fontMetrics().boundingRect(label.tag).size()
                paper = QRectF(0, 0, text_box.width() + 4, text_box.height())
                paper.moveCenter(spot)
                painter.fillRect(paper, QColor("#FFFFFF"))
                painter.setPen(QColor("#0F172A"))
                painter.drawText(box, Qt.AlignmentFlag.AlignCenter, label.tag)
                continue
            # Relleno = cambia; hueco = no cambia. No depende del color.
            painter.setPen(QPen(QColor("#155E75"), 1.2))
            painter.setBrush(QColor("#155E75") if label.changes else QColor("#FFFFFF"))
            painter.drawEllipse(spot, _BADGE_RADIUS, _BADGE_RADIUS)
            painter.setPen(QColor("#FFFFFF") if label.changes else QColor("#155E75"))
            painter.drawText(box, Qt.AlignmentFlag.AlignCenter, label.tag)


def fit_button(button) -> None:
    """Evita que el margen del tema recorte el texto del botón."""
    button.ensurePolished()
    button.setMinimumWidth(button.fontMetrics().horizontalAdvance(button.text()) + 44)


def _distance(first: QPointF, second: QPointF) -> float:
    return math.hypot(first.x() - second.x(), first.y() - second.y())


def _distance_to_segment(point: QPointF, start: QPointF, end: QPointF) -> float:
    dx, dy = end.x() - start.x(), end.y() - start.y()
    length = dx * dx + dy * dy
    if length <= 1e-12:
        return _distance(point, start)
    t = max(0.0, min(1.0, ((point.x() - start.x()) * dx + (point.y() - start.y()) * dy) / length))
    return _distance(point, QPointF(start.x() + t * dx, start.y() + t * dy))


def _wrapped(text: str, *, bold: bool = False, name: str = "") -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.TextFormat.PlainText)
    if bold:
        font = label.font()
        font.setBold(True)
        label.setFont(font)
    if name:
        label.setObjectName(name)
    return label


def _configuration_text(labels: List[StereoLabel], side: str, option: Dict[str, Any]) -> str:
    if option.get("error") == stereo_sync.INSEPARABLE_REVIEW_ERROR:
        return (
            "No disponible: esta molécula está unida a otra cuya configuración ya es "
            "correcta. Sepáralas antes de voltearla."
        )
    if option.get("error"):
        return "No disponible: no se pudo calcular la configuración."
    if not labels:
        return "Configuración: el dibujo no define ningún centro R/S ni E/Z."
    if len(labels) > _MAX_INLINE_CENTERS:
        return f"Configuración: {_count_text(labels)}, en la tabla."
    return "Configuración: " + ", ".join(
        f"{label.tag} ({label.name}) {label.values[side]}" for label in labels
    )


def _count_text(labels: List[StereoLabel]) -> str:
    bonds = sum(label.kind == "ez" for label in labels)
    parts = [f"{count} {one if count == 1 else many}" for count, one, many in (
        (len(labels) - bonds, "centro", "centros"),
        (bonds, "doble enlace", "dobles enlaces"),
    ) if count]
    return " y ".join(parts)


def _summary_text(review: Dict[str, Any], labels: List[StereoLabel]) -> str:
    errors = [bool(review.get(side, {}).get("error")) for side in ("current", "reflected")]
    if all(errors):
        return (
            "No se pudo calcular la estereoquímica de esta molécula. Puedes seguir "
            "trabajando y decidir más tarde."
        )
    if any(errors):
        return ""
    if review.get("same_compound"):
        return (
            "Las dos opciones son el mismo compuesto: sólo cambia la orientación del dibujo."
        )
    if labels and not any(label.changes for label in labels):
        return "Las etiquetas R/S y E/Z coinciden en las dos opciones; compara los dibujos."
    return ""


def _comparison_table(labels: List[StereoLabel]) -> QTableWidget:
    table = QTableWidget(len(labels), 3)
    table.setObjectName("stereo_table")
    table.setAccessibleName("Configuración de cada centro en las dos opciones")
    table.setHorizontalHeaderLabels(["Centro", "Dibujada a mano", "Importada"])
    table.verticalHeader().hide()
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
    table.setTabKeyNavigation(False)
    table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
    for row, label in enumerate(labels):
        texts = (f"{label.tag} ({label.name})", label.values["current"], label.values["reflected"])
        for column, text in enumerate(texts):
            item = QTableWidgetItem(text)
            item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
            if column and label.changes:
                font = item.font()
                font.setBold(True)
                item.setFont(font)
            table.setItem(row, column, item)
    for row in range(len(labels)):
        table.setRowHeight(row, table.fontMetrics().height() + 12)
    rows = min(len(labels), 6)
    table.setFixedHeight(
        table.horizontalHeader().sizeHint().height()
        + sum(table.rowHeight(row) for row in range(rows))
        + 2 * table.frameWidth() + 2
    )
    return table


class StereoReviewDialog(QDialog):
    """Pregunta cómo se creó una molécula y enseña el resultado de cada respuesta.

    `choice` empieza en «defer» y sólo cambia al pulsar un botón: Escape, la X
    y Enter sin mover el foco equivalen a decidir después.
    """

    def __init__(self, parent, canvas, review: Dict[str, Any], position=(1, 1)) -> None:
        super().__init__(parent)
        self.choice: Dict[str, str] = {"value": "defer"}
        self.setWindowTitle("Revisar estereoquímica")
        component = [int(i) for i in review.get("component", []) if int(i) in canvas.model.atoms]
        current = stereo_sync.component_graph(canvas.model, component)
        reflected = deepcopy(current)
        for atom_id, (_x, y) in stereo_sync.reflected_component_positions(
            reflected, component
        ).items():
            reflected.atoms[atom_id].y = y
        self.labels = stereo_labels(current, review)

        content = QWidget()
        body = QVBoxLayout(content)
        body.setSpacing(8)
        if review.get("notice"):
            banner = QFrame()
            banner.setObjectName("stereo_notice")
            banner.setFrameShape(QFrame.Shape.StyledPanel)
            QVBoxLayout(banner).addWidget(_wrapped(review["notice"], bold=True))
            body.addWidget(banner)
        question = _wrapped("¿Cómo se creó esta molécula?", bold=True)
        # El tema fija el tamaño por hoja de estilo; `setFont` no tendría efecto.
        question.setStyleSheet("font-size: 17px; font-weight: 700;")
        body.addWidget(question)
        if position[1] > 1:
            body.addWidget(_wrapped(f"Molécula {position[0]} de {position[1]}"))
        body.addWidget(_wrapped(
            "El archivo no indica cómo se creó, y algunas versiones anteriores de "
            "ChemUSON podían guardar volteadas las moléculas importadas. Elige la opción "
            "cuya estructura sea la correcta."
        ))
        body.addLayout(self._comparison(canvas, review, current, reflected), 1)
        summary = _summary_text(review, self.labels)
        if summary:
            body.addWidget(_wrapped(summary, bold=True, name="stereo_summary"))
        if len(self.labels) > _MAX_INLINE_CENTERS:
            body.addWidget(_comparison_table(self.labels))
        if self.labels:
            known = not any(review.get(s, {}).get("error") for s in ("current", "reflected"))
            toggle = QCheckBox("Señalar los centros en el dibujo")
            toggle.setChecked(True)
            for preview in self.previews.values():
                toggle.toggled.connect(preview.set_labels_visible)
            body.addWidget(toggle)
            if known:
                body.addWidget(_wrapped(
                    "Círculo relleno: cambia entre las dos opciones. Hueco: no cambia."
                ))
        body.addWidget(_wrapped(
            "Si no recuerdas cómo se creó, compara ambas estructuras con una referencia "
            "conocida. También puedes decidir más adelante. Cualquier elección se puede "
            "deshacer."
        ))
        why = QToolButton()
        why.setText("¿Por qué aparece este aviso?")
        why.setCheckable(True)
        why.setAutoRaise(True)
        why.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        why.setArrowType(Qt.ArrowType.RightArrow)
        explanation = _wrapped(_WHY, name="stereo_why")
        explanation.hide()
        why.toggled.connect(explanation.setVisible)
        why.toggled.connect(lambda opened: why.setArrowType(
            Qt.ArrowType.DownArrow if opened else Qt.ArrowType.RightArrow
        ))
        body.addWidget(why)
        body.addWidget(explanation)

        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.setWidget(content)
        layout = QVBoxLayout(self)
        layout.addWidget(self.scroll, 1)
        buttons = self._buttons(review)
        layout.addWidget(buttons)
        self._fit_to_screen(parent, content, buttons)

    def _comparison(self, canvas, review, current, reflected) -> QGridLayout:
        """Dos columnas iguales; las filas alinean dibujo y configuración."""
        grid = QGridLayout()
        grid.setHorizontalSpacing(14)
        self.previews: Dict[str, MoleculePreview] = {}
        for column, (key, graph) in enumerate((("keep", current), ("reflect", reflected))):
            side, title, effect = OPTIONS[key]
            option = review.get(side, {}) or {}
            preview = MoleculePreview(graph, canvas, self.labels)
            configuration = _configuration_text(self.labels, side, option)
            preview.setAccessibleName(f"Estructura si la opción es: {title}")
            preview.setAccessibleDescription(configuration)
            self.previews[key] = preview
            grid.addWidget(_wrapped(title, bold=True), 0, column)
            grid.addWidget(preview, 1, column)
            text = _wrapped(configuration, name=f"configuration_{key}")
            if option.get("error"):
                text.setToolTip(str(option["error"]))
            grid.addWidget(text, 2, column, Qt.AlignmentFlag.AlignTop)
            grid.addWidget(_wrapped(effect), 3, column, Qt.AlignmentFlag.AlignTop)
            grid.setColumnStretch(column, 1)
        grid.setRowStretch(1, 1)
        self.previews["keep"].peer = self.previews["reflect"]
        self.previews["reflect"].peer = self.previews["keep"]
        return grid

    def _buttons(self, review) -> QDialogButtonBox:
        box = QDialogButtonBox(self)
        # El tema no marca el foco en los botones y aquí Enter pulsa el enfocado.
        box.setStyleSheet(
            "QPushButton:focus { border: 2px solid palette(window-text); padding: 8px 20px; }"
        )
        roles = QDialogButtonBox.ButtonRole
        for key, text, role in (
            ("keep", "La dibujé a mano", roles.ActionRole),
            ("reflect", "La importé", roles.ActionRole),
            ("defer", "Decidir después", roles.RejectRole),
        ):
            button = box.addButton(text, role)
            button.setObjectName(key)
            if key in OPTIONS:
                side, _title, effect = OPTIONS[key]
                failed = bool((review.get(side, {}) or {}).get("error"))
                button.setEnabled(not failed)
                button.setAccessibleDescription(effect)
                button.setToolTip(effect if not failed else "Opción no disponible")
                button.clicked.connect(lambda _checked=False, value=key: self._choose(value))
            else:
                button.clicked.connect(self.reject)
                # Enter sin elegir nada pulsa este botón, que no cambia nada.
                button.setDefault(True)
                button.setFocus()
        return box

    def _choose(self, value: str) -> None:
        self.choice["value"] = value
        self.accept()

    def _fit_to_screen(self, parent, content: QWidget, buttons: QWidget) -> None:
        """Cabe en pantallas pequeñas; el contenido se desplaza, los botones no."""
        screen = (parent.screen() if parent is not None else None) or self.screen()
        available = screen.availableGeometry()
        width = min(760, available.width() - 40)
        wanted = content.layout().heightForWidth(width - 40)
        if wanted <= 0:
            wanted = content.sizeHint().height()
        narrowest = max(content.minimumSizeHint().width(), buttons.minimumSizeHint().width()) + 40
        self.setMinimumSize(min(narrowest, width), min(280, available.height() - 60))
        self.resize(width, min(wanted + 90, available.height() - 60))
