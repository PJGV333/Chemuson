"""Diálogo «Revisar geometría de dobles enlaces».

Los documentos anteriores no guardaban si la geometría E/Z de un doble enlace
era intencionada. Aquí se pregunta, enseñando la molécula. Sólo presenta y
pregunta: `choices` lleva las respuestas y quien llama las aplica. Aceptar no
mueve ningún átomo.
"""

from __future__ import annotations

from typing import Dict, List

from PyQt6.QtCore import Qt
from PyQt6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QScrollArea,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemuson.chemio import stereo_sync
from chemuson.gui.stereo_review_dialog import MoleculePreview, StereoLabel, _tag, fit_button

DEFER, KEEP, UNSPECIFIED = "defer", "keep", "unspecified"
_ACTIONS = (
    (DEFER, "Decidir después"),
    (KEEP, "Conservar la observada"),
    (UNSPECIFIED, "Dejar sin especificar"),
)
_VISIBLE_ROWS = 6


def _label(text: str, *, bold: bool = False) -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.TextFormat.PlainText)
    if bold:
        label.setStyleSheet("font-size: 17px; font-weight: 700;")
    return label


def _fit_table(table: QTableWidget) -> None:
    """Filas en las que cabe el desplegable y altura para las primeras."""
    table.ensurePolished()
    table.horizontalHeader().ensurePolished()
    width = 0
    for row in range(table.rowCount()):
        combo = table.cellWidget(row, 2)
        combo.ensurePolished()
        combo.setMinimumHeight(combo.fontMetrics().height() + 20)
        table.setRowHeight(row, combo.minimumHeight() + 12)
        width = max(width, combo.sizeHint().width() + 40)
    header = table.horizontalHeader()
    header.setSectionResizeMode(2, QHeaderView.ResizeMode.Fixed)
    header.resizeSection(2, width)
    shown = sum(table.rowHeight(row) for row in range(min(table.rowCount(), _VISIBLE_ROWS)))
    table.setFixedHeight(
        table.horizontalHeader().sizeHint().height() + shown + 2 * table.frameWidth() + 4
    )


class EzReviewDialog(QDialog):
    """Pregunta por los dobles enlaces de `review` (`stereo_sync.ez_review`).

    `choices` empieza vacío y sólo se rellena al pulsar «Aplicar»: cerrar la
    ventana de cualquier otra forma equivale a decidir después.
    """

    def __init__(self, parent, canvas, review: Dict) -> None:
        super().__init__(parent)
        self.choices: Dict[int, str] = {}
        self.setWindowTitle("Revisar geometría de dobles enlaces")
        self._canvas = canvas
        self._sized = False
        self._review = review
        graph = canvas.model
        atoms = {a for i in review["bonds"] for a in (graph.bonds[i].a1_id, graph.bonds[i].a2_id)}
        self._pages: List[Dict] = []
        letter = 0
        for component in stereo_sync.connected_components(graph, atoms):
            labels = {}
            for bond_id in review["bonds"]:
                bond = graph.bonds[bond_id]
                if bond.a1_id not in component:
                    continue
                name = f"{graph.atoms[bond.a1_id].element}={graph.atoms[bond.a2_id].element}"
                observed = self._observed(bond_id)
                labels[bond_id] = StereoLabel(
                    _tag(letter), "ez", [bond.a1_id, bond.a2_id], name, {"current": observed}
                )
                letter += 1
            self._pages.append({"component": component, "labels": labels})

        content = QWidget()
        layout = QVBoxLayout(content)
        layout.setSpacing(8)
        layout.addWidget(_label("¿Deseas conservar la geometría de los dobles enlaces?", bold=True))
        layout.addWidget(_label(
            "Este documento se guardó sin indicar si la geometría E/Z de estos dobles "
            "enlaces era intencionada. Conservarla no cambia el dibujo; dejarla sin "
            "especificar significa que puede ser cualquiera de las dos."
        ))
        self.position = _label("")
        navigation = QHBoxLayout()
        navigation.addWidget(self.position, 1)
        self.previous, self.next = QPushButton("Molécula anterior"), QPushButton("Molécula siguiente")
        for button, step in ((self.previous, -1), (self.next, 1)):
            button.setAutoDefault(False)
            button.clicked.connect(lambda _checked=False, step=step: self._show(self._index + step))
            navigation.addWidget(button)
        if len(self._pages) > 1:
            layout.addLayout(navigation)
        else:
            for widget in (self.position, self.previous, self.next):
                widget.setParent(self)
                widget.hide()

        self.combos: Dict[int, QComboBox] = {}
        self.stack = QStackedWidget()
        for page in self._pages:
            self.stack.addWidget(self._table_page(page["labels"]))
        self.previews = QStackedWidget()
        for _page in self._pages:
            self.previews.addWidget(QWidget())
        layout.addWidget(self.previews, 1)
        layout.addWidget(self.stack)

        everything = QHBoxLayout()
        for value, text in ((KEEP, "Conservar todas"), (UNSPECIFIED, "Dejar todas sin especificar")):
            button = QPushButton(text)
            button.setObjectName(f"all_{value}")
            button.setAutoDefault(False)
            button.clicked.connect(lambda _checked=False, value=value: self.set_all(value))
            everything.addWidget(button)
            if value == KEEP:
                button.setEnabled(any(self._can_keep(i) for i in self.combos))
        everything.addStretch(1)
        layout.addLayout(everything)
        if review["error"]:
            layout.addWidget(_label(
                "No se pudo comprobar la geometría en este momento. Puedes seguir "
                "trabajando y revisarla más tarde."
            ))
        buttons = QDialogButtonBox(self)
        buttons.setStyleSheet(
            "QPushButton:focus { border: 2px solid palette(window-text); padding: 8px 20px; }"
        )
        self.apply_button = buttons.addButton("Aplicar", QDialogButtonBox.ButtonRole.AcceptRole)
        later = buttons.addButton("Decidir después", QDialogButtonBox.ButtonRole.RejectRole)
        self.apply_button.clicked.connect(self._apply)
        later.clicked.connect(self.reject)
        later.setDefault(True)
        later.setFocus()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(content)
        # El fondo lo pone el diálogo; si no, el tema oscuro queda ilegible.
        scroll.viewport().setAutoFillBackground(False)
        content.setAutoFillBackground(False)
        outer = QVBoxLayout(self)
        outer.addWidget(scroll, 1)
        outer.addWidget(buttons)
        self._content = content
        for combo in self.combos.values():
            combo.currentIndexChanged.connect(self._refresh_apply)
        self._refresh_apply()
        self._show(0)

    def showEvent(self, event) -> None:
        """Ajusta tamaños cuando el tema ya se ha aplicado a los controles."""
        for button in self.findChildren(QPushButton):
            fit_button(button)
        for table in self.findChildren(QTableWidget):
            _fit_table(table)
        self.stack.setFixedHeight(self.stack.currentWidget().height())
        self._content.layout().activate()
        screen = self.screen().availableGeometry()
        narrowest = self._content.minimumSizeHint().width() + 50
        wanted = self._content.layout().heightForWidth(580) + 90
        self.setMinimumSize(min(narrowest, screen.width() - 40), min(280, screen.height() - 60))
        if not self._sized:
            self._sized = True
            self.resize(min(620, screen.width() - 40), min(max(620, wanted), screen.height() - 60))
        super().showEvent(event)

    def _observed(self, bond_id: int) -> str:
        if self._review["error"]:
            return "No comprobada"
        return self._review["observed"].get(bond_id, "Indeterminada")

    def _can_keep(self, bond_id: int) -> bool:
        return bond_id in self._review["observed"]

    def _table_page(self, labels: Dict[int, StereoLabel]) -> QTableWidget:
        table = QTableWidget(len(labels), 3)
        table.setAccessibleName("Dobles enlaces y qué hacer con cada uno")
        table.setHorizontalHeaderLabels(["Enlace", "Geometría observada", "Acción"])
        table.verticalHeader().hide()
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        table.setTabKeyNavigation(False)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        for row, (bond_id, label) in enumerate(labels.items()):
            for column, text in enumerate((f"{label.tag} ({label.name})", label.values["current"])):
                item = QTableWidgetItem(text)
                item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                table.setItem(row, column, item)
            combo = QComboBox()
            combo.setAccessibleName(f"Acción para el doble enlace {label.tag}")
            for value, text in _ACTIONS:
                if value != KEEP or self._can_keep(bond_id):
                    combo.addItem(text, value)
            # La rueda desplaza la tabla; no debe cambiar una respuesta.
            combo.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            combo.wheelEvent = lambda event: event.ignore()
            table.setCellWidget(row, 2, combo)
            self.combos[bond_id] = combo
        _fit_table(table)
        return table

    def _show(self, index: int) -> None:
        """Cambia de molécula. Cada vista previa se dibuja al llegar a ella."""
        self._index = max(0, min(index, len(self._pages) - 1))
        page = self._pages[self._index]
        if "preview" not in page:
            preview = MoleculePreview(
                stereo_sync.component_graph(self._canvas.model, page["component"]),
                self._canvas, list(page["labels"].values()),
            )
            preview.setAccessibleName("Molécula con los dobles enlaces señalados")
            page["preview"] = preview
            self.previews.insertWidget(self._index, preview)
            self.previews.removeWidget(self.previews.widget(self._index + 1))
        self.previews.setCurrentIndex(self._index)
        self.stack.setCurrentIndex(self._index)
        self.stack.setFixedHeight(self.stack.currentWidget().height())
        self.position.setText(f"Molécula {self._index + 1} de {len(self._pages)}")
        self.previous.setEnabled(self._index > 0)
        self.next.setEnabled(self._index < len(self._pages) - 1)

    def set_all(self, value: str) -> None:
        """Marca la misma acción en todos los que la admiten, sin aplicarla."""
        for combo in self.combos.values():
            if combo.findData(value) >= 0:
                combo.setCurrentIndex(combo.findData(value))

    def _refresh_apply(self) -> None:
        self.apply_button.setEnabled(any(c.currentData() != DEFER for c in self.combos.values()))

    def _apply(self) -> None:
        self.choices = {
            bond_id: combo.currentData()
            for bond_id, combo in self.combos.items() if combo.currentData() != DEFER
        }
        self.accept()
