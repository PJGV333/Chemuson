"""Clase pública del canvas compuesta por mixins de responsabilidad."""
from __future__ import annotations

import math
import uuid
from copy import deepcopy
from typing import Dict, List, Optional, Tuple

from PyQt6.QtCore import QPoint, QPointF, QRectF, QTimer, Qt, pyqtSignal
from PyQt6.QtGui import QBrush, QColor, QFont, QPainter, QPainterPath, QPen
from PyQt6.QtWidgets import (
    QGraphicsDropShadowEffect,
    QGraphicsEllipseItem,
    QGraphicsItem,
    QGraphicsLineItem,
    QGraphicsPathItem,
    QGraphicsRectItem,
    QGraphicsScene,
    QGraphicsTextItem,
    QGraphicsView,
)

from chemuson.chemio import stereo_sync
from chemuson.core.model import ChemState, MolGraph
from chemuson.geometry3d.model import CoordinateSet3D
from chemuson.gui.commands._shared import StereoSyncJournal, StereoSyncUndoStack
from chemuson.gui.composite_diagram_item import CompositeDiagramItem
from chemuson.gui.items import (
    AromaticCircleItem,
    ArrowItem,
    AtomItem,
    BondItem,
    BracketItem,
    EnergyDiagramItem,
    HoverAtomIndicatorItem,
    HoverBondIndicatorItem,
    ImageAnnotationItem,
    OptimizeZoneItem,
    OrbitalAnnotationItem,
    PreviewArrowItem,
    PreviewBondItem,
    PreviewChainItem,
    PreviewChainLabelItem,
    PreviewRingItem,
    TextAnnotationItem,
    WavyAnchorItem,
)
from chemuson.gui.numbering import NumberedStructure, compute_atom_numbers, compute_structure_numbers
from chemuson.gui.style import CHEMDOODLE_LIKE, DrawingStyle

from .canvas_constants import (
    DEFAULT_PAPER_HEIGHT,
    DEFAULT_PAPER_WIDTH,
    GRID_MAJOR_STEP_PX,
    GRID_MINOR_STEP_PX,
    NUMBERING_AUTO_TEXT_ROLE,
    NUMBERING_KEY_ROLE,
    NUMBERING_KIND_ROLE,
    NUMBERING_TEXT_ROLE,
    PAPER_ITEM_ROLE,
    RULER_MAJOR_STEP_PX,
    RULER_MINOR_STEP_PX,
    RULER_THICKNESS_PX,
)
from .canvas_input import CanvasInputMixin
from .canvas_selection import CanvasSelectionMixin
from .canvas_text import CanvasTextMixin
from .canvas_render import CanvasRenderMixin
from .canvas_structure import CanvasStructureMixin

class ChemusonCanvas(
    CanvasInputMixin,
    CanvasSelectionMixin,
    CanvasTextMixin,
    CanvasRenderMixin,
    CanvasStructureMixin,
    QGraphicsView,
):
    """Lienzo principal para dibujar moleculas en paginas."""

    selection_changed = pyqtSignal(int, int, int, dict)
    geometry3d_changed = pyqtSignal(object, int)

    def __init__(self, parent=None) -> None:
        """Inicializa la instancia.

        Args:
            parent: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        super().__init__(parent)
        self._shutdown_started = False
        self.document_token = uuid.uuid4().hex
        self.document_revision = 0

        self.scene = QGraphicsScene()
        self.setScene(self.scene)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)

        self.paper_width = DEFAULT_PAPER_WIDTH
        self.paper_height = DEFAULT_PAPER_HEIGHT
        self.model = MolGraph()
        self.coordinate_set_3d: CoordinateSet3D | None = None
        self.geometry3d_revision = 0
        self.geometry3d_graph_signature: tuple | None = None
        self.geometry3d_is_stale: bool = False
        self.geometry3d_load_error: str | None = None
        self.state = ChemState()
        # Preferencias de nomenclatura avanzada (fase 4/6) por documento.
        self.name_advanced_enabled = True
        self.name_rdkit_isolated = True
        self.stereo_pending_contradictions: list = []
        self.stereo_pending_reviews: list = []
        self.stereo_convention = stereo_sync.CURRENT_STEREO_CONVENTION
        # Sólo al abrir un archivo sin marcador ni lista de pendientes.
        self.stereo_needs_legacy_scan = False
        # Dobles enlaces cuya geometría nadie ha confirmado (sólo IDs).
        self.stereo_pending_ez: list = []
        self.stereo_needs_ez_scan = False
        self._stereo_join_request: set[int] = set()
        self._stereo_journal = StereoSyncJournal(
            self.model,
            protected_provider=self._protected_stereo_components,
            withheld_callback=self._register_withheld_stereo_centers,
            unverified=self,
        )
        self.undo_stack = StereoSyncUndoStack(
            self,
            self._stereo_journal,
            document_state_provider=self._capture_stereo_document_state,
            document_state_restorer=self._restore_stereo_document_state,
            pending_guard=self,
        )
        self.drawing_style: DrawingStyle = CHEMDOODLE_LIKE
        self._ring_centers: dict[int, QPointF] = {}
        self._next_ring_id = 1
        self._electron_dots: set[TextAnnotationItem] = set()
        self._wavy_anchors: set[WavyAnchorItem] = set()

        self._ring_pairs: set[frozenset[int]] = set()
        self._ring_pairs_connectivity: Optional[list[tuple[int, int]]] = None
        self._ring_flags_deferred = False
        self._pending_labels: Optional[dict[int, None]] = None
        self._ring_pairs_applied: set[frozenset[int]] = set()
        self._ring_refresh_pending = False
        self._selection_sync_deferred = False
        self._iupac_name_key: Optional[tuple] = None
        self._iupac_name = ""
        self.atom_items: dict[int, AtomItem] = {}
        self.bond_items: dict[int, BondItem] = {}
        self.aromatic_circles: list[AromaticCircleItem] = []

        self.current_tool: str = self.state.active_tool
        self.bond_anchor_id: Optional[int] = None
        self.hovered_atom_id: Optional[int] = None
        self.hovered_bond_id: Optional[int] = None
        self._last_scene_pos = QPointF(0, 0)
        self._bond_last_angle: Optional[float] = None
        self._bond_zigzag_sign = 1
        self._drag_free_orientation = False
        self._bond_drag_start: Optional[QPointF] = None
        self._flex_bond_pending: Optional[dict] = None
        self._arrow_start_pos: Optional[QPointF] = None
        self._arrow_end_pos: Optional[QPointF] = None
        self._arrow_curve_adjust_mode = False
        self._arrow_curve_factor = ArrowItem.CURVE_FACTOR_DEFAULT
        self.arrow_items: list[ArrowItem] = []
        self._bracket_drag_start: Optional[QPointF] = None
        self._bracket_preview: Optional[QGraphicsRectItem] = None
        self.bracket_items: list[BracketItem] = []
        self.energy_diagram_items: list[EnergyDiagramItem] = []
        self.plate_items: list = []
        self.semantic_diagram_items: list[CompositeDiagramItem] = []
        self.orbital_items: list[OrbitalAnnotationItem] = []
        self.image_items: list[ImageAnnotationItem] = []
        
        # Text tool state
        self._current_text_settings = {
            "family": "Arial",
            "size": 12,
            "bold": False,
            "italic": False,
            "underline": False,
            "sub": False,
            "sup": False,
            "color": QColor("black")
        }

        self._dragging_selection = False
        self._drag_start_pos: Optional[QPointF] = None
        self._drag_start_positions: Dict[int, Tuple[float, float]] = {}
        self._drag_start_text_positions: Dict[TextAnnotationItem, Tuple[QPointF, float]] = {}
        self._drag_start_arrow_positions: Dict[ArrowItem, Tuple[QPointF, QPointF]] = {}
        self._drag_start_bracket_rects: Dict[BracketItem, QRectF] = {}
        self._drag_start_energy_diagram_snapshots: Dict[EnergyDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._drag_start_semantic_diagram_snapshots: Dict[CompositeDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._drag_start_orbital_snapshots: Dict[OrbitalAnnotationItem, Tuple[QPointF, QPointF]] = {}
        self._drag_start_image_snapshots: Dict[ImageAnnotationItem, Tuple[QPointF, float, float, float]] = {}
        self._drag_start_selection_bbox: Optional[QRectF] = None
        self._drag_affected_bond_ids: set[int] = set()
        self._drag_affects_ring_centers = False
        self._drag_has_moved = False
        self._interaction_mouse_grabbed = False
        self._select_drag_mode: Optional[str] = None
        self._select_start_pos: Optional[QPointF] = None
        self._select_path: Optional[QPainterPath] = None
        self._select_preview_path: Optional[QGraphicsPathItem] = None
        self._select_preview_rect: Optional[QGraphicsRectItem] = None
        self._select_additive = False
        self._panning = False
        self._space_panning = False
        self._pan_last_pos: Optional[QPoint] = None

        self._drag_mode = "none"
        self._drag_anchor: Optional[dict] = None
        self._ring_last_vertices: Optional[List[QPointF]] = None
        self._chain_last_points: Optional[List[QPointF]] = None
        self._pending_template_graph: Optional[MolGraph] = None
        self._pending_template_label: Optional[str] = None
        self._overlays_ready = False
        self.show_rulers = False
        self.show_grid = False
        self._grid_minor_item: Optional[QGraphicsPathItem] = None
        self._grid_major_item: Optional[QGraphicsPathItem] = None
        self._selection_box: Optional[QGraphicsRectItem] = None
        self._selection_handle: Optional[QGraphicsEllipseItem] = None
        self._selection_move_handle: Optional[QGraphicsEllipseItem] = None
        self._selection_scale_handle: Optional[QGraphicsRectItem] = None
        self._rotation_dragging = False
        self._rotation_center: Optional[QPointF] = None
        self._rotation_start_angle: Optional[float] = None
        self._rotation_start_positions: Dict[int, Tuple[float, float]] = {}
        self._rotation_start_arrow_positions: Dict[ArrowItem, Tuple[QPointF, QPointF]] = {}
        self._rotation_start_energy_diagram_snapshots: Dict[EnergyDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._rotation_start_semantic_diagram_snapshots: Dict[CompositeDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._rotation_start_orbital_snapshots: Dict[OrbitalAnnotationItem, Tuple[QPointF, QPointF]] = {}
        self._rotation_start_image_snapshots: Dict[ImageAnnotationItem, Tuple[QPointF, float, float, float]] = {}
        self._is_rotating_3d = False
        self._rotation_3d_start_view_pos: Optional[QPoint] = None
        self._rotation_3d_before_positions: Dict[int, Tuple[float, float]] = {}
        self._rotation_3d_click_atom_id: Optional[int] = None
        self._rotation_3d_has_moved = False
        self._rotation_3d_ref_atom_ids: tuple[int, ...] = tuple()
        self._rotation_3d_ref_positions: Dict[int, Tuple[float, float]] = {}
        self._rotation_3d_real_positions: Dict[int, Tuple[float, float, float]] = {}
        self._rotation_3d_pitch_deg = 0.0
        self._rotation_3d_yaw_deg = 0.0
        self._rotation_3d_drag_start_pitch_deg = 0.0
        self._rotation_3d_drag_start_yaw_deg = 0.0
        self._fragment_pivot_atom_id: Optional[int] = None
        self._validation_issues: dict[int, object] = {}
        self._validation_error_order: list[int] = []
        self._validation_error_index = -1
        self._scale_dragging = False
        self._scale_anchor: Optional[QPointF] = None
        self._scale_start_handle: Optional[QPointF] = None
        self._scale_start_length = 0.0
        self._scale_start_positions: Dict[int, Tuple[float, float]] = {}
        self._scale_start_text_positions: Dict[TextAnnotationItem, Tuple[QPointF, float]] = {}
        self._scale_start_text_styles: Dict[TextAnnotationItem, Tuple[str, float]] = {}
        self._scale_start_arrow_positions: Dict[ArrowItem, Tuple[QPointF, QPointF]] = {}
        self._scale_start_arrow_strokes: Dict[ArrowItem, Optional[float]] = {}
        self._scale_start_bracket_rects: Dict[BracketItem, QRectF] = {}
        self._scale_start_bracket_styles: Dict[BracketItem, Tuple[float, Optional[float]]] = {}
        self._scale_start_energy_diagram_snapshots: Dict[EnergyDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._scale_start_semantic_diagram_snapshots: Dict[CompositeDiagramItem, Tuple[QPointF, float, float, float]] = {}
        self._scale_start_orbital_snapshots: Dict[OrbitalAnnotationItem, Tuple[QPointF, QPointF]] = {}
        self._scale_start_image_snapshots: Dict[ImageAnnotationItem, Tuple[QPointF, float, float, float]] = {}
        self._scale_start_atom_label_scales: Dict[int, Optional[float]] = {}
        self._scale_start_atom_sphere_radii: Dict[int, Tuple[Optional[float], float]] = {}
        self._scale_start_bond_strokes: Dict[int, Tuple[Optional[float], float]] = {}
        self._scale_start_bond_lengths: Dict[int, Optional[float]] = {}
        self._scale_start_text_effective_widths: Dict[TextAnnotationItem, float] = {}
        self._scale_text_reflow_only = False
        self._scale_has_moved = False
        self._implicit_h_overlays: Dict[int, list[tuple[QGraphicsLineItem, QGraphicsTextItem]]] = {}
        self._group_anchor_overrides: Dict[int, str] = {}
        self._numbering_overlay_items: list[TextAnnotationItem] = []
        self._numbering_atom_items: dict[int, TextAnnotationItem] = {}
        self._numbering_structure_items: dict[int, TextAnnotationItem] = {}
        self._numbering_atom_base_pos: dict[int, tuple[float, float]] = {}
        self._numbering_structure_base_pos: dict[int, tuple[float, float]] = {}
        self._atom_numbering: dict[int, int] = {}
        self._structure_numbering: list[NumberedStructure] = []
        self._suspend_numbering_refresh = False
        self._validation_batch_depth = 0
        self._validation_dirty = False
        self._force_full_scene_sync_on_undo_change = False

        self._setup_view()
        self._pending_initial_center = True
        self._create_paper()
        self._create_overlays()

        self.scene.selectionChanged.connect(self._sync_selection_from_scene)
        self.undo_stack.indexChanged.connect(self._on_undo_stack_changed)
        self.undo_stack.indexChanged.connect(self._advance_document_revision)
        self.setMouseTracking(True)
        self.viewport().setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    @property
    def graph(self) -> MolGraph:
        """Alias for model for compatibility."""
        return self.model

    def _capture_stereo_document_state(self) -> dict:
        """Estado estereoquímico que debe acompañar a cada índice undo."""
        return {
            "convention": getattr(self, "stereo_convention", None),
            "pending_reviews": deepcopy(getattr(self, "stereo_pending_reviews", []) or []),
            "pending_contradictions": deepcopy(
                getattr(self, "stereo_pending_contradictions", []) or []
            ),
            "pending_ez": list(self.stereo_pending_ez),
        }

    def _restore_stereo_document_state(self, state) -> None:
        """Restaura pendiente y convención sin recalcular el dibujo."""
        if not isinstance(state, dict):
            return
        self.stereo_convention = state.get("convention")
        self.stereo_pending_reviews = deepcopy(state.get("pending_reviews", []) or [])
        self.stereo_pending_contradictions = deepcopy(
            state.get("pending_contradictions", []) or []
        )
        self.stereo_pending_ez = list(state.get("pending_ez", []) or [])

    def _protected_stereo_components(self) -> set:
        """Componentes con contradicción estereoquímica pendiente de resolver.

        Las contradicciones detectadas al abrir un `.cmsn` heredado y no
        resueltas («Decidir después») protegen a su componente del recálculo
        automático: el descriptor original se conserva de forma recuperable y
        el aviso sigue vigente antes de exportar (OpenSpec
        fix-stereo-consistency-followup, corrección 1).
        """
        from chemuson.chemio.stereo_sync import (
            active_pending_contradictions,
            affected_components,
            annotated_components,
            connected_components,
            pending_atoms,
        )

        protected: set = set()
        # Una edición sin comprobar no se protege: se quiere recalcular.
        _unverified, pending = stereo_sync.split_unverified(
            getattr(self, "stereo_pending_contradictions", None) or []
        )
        if pending:
            try:
                active = active_pending_contradictions(self.model, pending)
                protected.update(affected_components(self.model, active))
                if any(entry.get("kind") == "derivation_error" for entry in active):
                    # Nunca se pudo comparar el dibujo con lo guardado.
                    scope = pending_atoms(self.model, [], active)
                    protected.update(
                        item for item in annotated_components(self.model) if item & scope
                    )
            except Exception:
                pass

        # Una revisión de convención también está pendiente aunque todavía no
        # tenga CIP/E/Z guardados: no debe recalcularse silenciosamente al
        # mover o editar esa componente.
        for review in getattr(self, "stereo_pending_reviews", []) or []:
            atom_ids = [
                int(item)
                for item in review.get("component", [])
                if int(item) in self.model.atoms
            ]
            if atom_ids:
                protected.update(connected_components(self.model, atom_ids))
        return protected

    def _register_withheld_stereo_centers(self, atom_ids) -> None:
        """Deja constancia de los centros pendientes a los que se quitó la cuña.

        Su CIP no se borra porque la decisión del documento antiguo sigue
        abierta; el usuario la verá al exportar o reabrir.
        """
        known = {
            int(entry["id"])
            for entry in self.stereo_pending_contradictions
            if entry.get("kind") == "cip" and entry.get("id") is not None
        }
        # Lista nueva: los snapshots del historial no deben compartir estado.
        self.stereo_pending_contradictions = list(self.stereo_pending_contradictions) + [
            {
                "kind": "cip",
                "id": int(atom_id),
                "saved": self.model.atoms[atom_id].stereo_cip,
                "drawn": None,
                "wedge_removed": True,
            }
            for atom_id in sorted(atom_ids)
            if int(atom_id) not in known
        ]
        self.stereo_convention = None

    # --- Ediciones cuyo recálculo falló ---------------------------------------

    def unverified_stereo_components(self) -> list:
        """Moléculas editadas cuyos descriptores no se pudieron recalcular."""
        return stereo_sync.unverified_components(self.model, self.stereo_pending_contradictions)

    def set_unverified_stereo(self, components, error: str) -> None:
        """Sustituye la lista de moléculas editadas que faltan por comprobar."""
        _old, decisions = stereo_sync.split_unverified(self.stereo_pending_contradictions)
        atoms = set().union(*components)
        self.stereo_pending_contradictions = decisions + (
            [stereo_sync.unverified_entry(atoms, error)] if atoms else []
        )
        self._settle_stereo_convention()
        if atoms:
            self._show_status_message(
                "No se pudo comprobar la estereoquímica tras editar. Los R/S y E/Z "
                "guardados son los anteriores; se volverá a intentar."
            )

    def recover_unverified_stereo(self) -> bool:
        """Reintenta el recálculo; True si no queda ninguna edición sin comprobar."""
        pending = self.stereo_pending_contradictions
        if not stereo_sync.split_unverified(pending)[0]:
            return True
        self.stereo_pending_contradictions = stereo_sync.recover_unverified(self.model, pending)
        self._settle_stereo_convention()
        self.undo_stack.capture_current()
        return not stereo_sync.split_unverified(self.stereo_pending_contradictions)[0]

    def _settle_stereo_convention(self) -> None:
        pending = self.stereo_pending_reviews or self.stereo_pending_contradictions
        self.stereo_convention = None if pending else stereo_sync.CURRENT_STEREO_CONVENTION

    # --- Decisiones pendientes por molécula ---------------------------------
    # El historial llama a estos tres métodos alrededor de cada comando o macro.

    def stereo_pending_state(self):
        """Moléculas pendientes antes de editar; None si no hay ninguna."""
        reviews = self.stereo_pending_reviews
        # Un fallo técnico tras editar no bloquea las ediciones siguientes.
        _unverified, decisions = stereo_sync.split_unverified(self.stereo_pending_contradictions)
        atoms = stereo_sync.pending_atoms(self.model, reviews, decisions)
        if not atoms:
            return None
        reviewed = stereo_sync.pending_atoms(self.model, reviews, [])
        return (
            stereo_sync.connected_components(self.model, atoms),
            reviewed,
            stereo_sync.drawn_wedges(self.model, reviewed),
        )

    def stereo_edit_conflict(self, state, *, keeps_configuration: bool = False) -> set:
        """Átomos pendientes que la edición mezcló con dibujo de hoy.

        Reflejar después la molécula estropearía lo que ya estaba bien: los
        átomos ajenos que se le unieron o las cuñas dibujadas con la convención
        actual. Voltear 180° conserva la configuración y no mezcla nada.
        """
        if state is None:
            return set()
        molecules, reviewed, wedges = state
        conflict: set[int] = set()
        for molecule in molecules:
            kept = molecule & set(self.model.atoms)
            if any(item - molecule for item in stereo_sync.connected_components(self.model, kept)):
                conflict |= kept
        if not keeps_configuration:
            for a1, a2, *_look in stereo_sync.drawn_wedges(self.model, reviewed) - wedges:
                conflict |= {a1, a2}
        return conflict

    def settle_stereo_pending(self) -> None:
        """Adapta los pendientes a lo borrado, dividido o pegado."""
        if self.stereo_pending_ez:
            self.stereo_pending_ez = stereo_sync.undeclared_double_bonds(
                self.model, set(self.stereo_pending_ez)
            )
        if not self.stereo_pending_reviews and not self.stereo_pending_contradictions:
            return
        self.stereo_pending_reviews = stereo_sync.reconcile_convention_reviews(
            self.model, self.stereo_pending_reviews
        )
        self.stereo_pending_contradictions = stereo_sync.reconcile_contradictions(
            self.model, self.stereo_pending_contradictions
        )
        self._settle_stereo_convention()

    def request_stereo_decision(self, atom_ids) -> None:
        """Pide resolver las moléculas cuya edición se acaba de revertir.

        Se aplaza al bucle de eventos: el historial llama en mitad de un gesto
        del ratón, antes de que la herramienta limpie su estado.
        """
        if not self._stereo_join_request:
            QTimer.singleShot(0, self._ask_stereo_decision)
        self._stereo_join_request |= set(atom_ids)

    def _ask_stereo_decision(self) -> None:
        from chemuson.gui.stereo_resolution import resolve_before_edit

        atom_ids, self._stereo_join_request = self._stereo_join_request, set()
        if self.bond_anchor_id is not None and self.bond_anchor_id not in self.model.atoms:
            self._clear_bond_anchor()
        resolve_before_edit(self.window(), self, atom_ids)

    def has_pending_stereo(self, atom_ids) -> bool:
        """¿Alguno de estos átomos pertenece a una molécula sin decidir?"""
        return bool(
            set(atom_ids)
            & stereo_sync.pending_atoms(
                self.model, self.stereo_pending_reviews, self.stereo_pending_contradictions
            )
        )

    def _selection_stereo_pending(self, atom_ids, bonds) -> dict:
        """Pendientes de la selección, para que la copia también lo esté."""
        copied = stereo_sync.pending_for_copy(
            self.model,
            self.stereo_pending_reviews,
            self.stereo_pending_contradictions,
            atom_ids,
            bonds,
        )
        pending = set(self.stereo_pending_ez)
        copied["ez"] = [[int(b.a1_id), int(b.a2_id)] for b in bonds if b.id in pending]
        return copied

    def _register_pasted_stereo_pending(self, copied, id_map) -> None:
        """Marca como pendiente la copia de una molécula pendiente."""
        if not isinstance(copied, dict):
            return
        try:
            reviews, entries = stereo_sync.pending_from_copy(self.model, copied, id_map)
            pasted = [
                self.model.find_bond_between(id_map[int(a1)], id_map[int(a2)])
                for a1, a2 in copied.get("ez", []) or []
            ]
        except (KeyError, TypeError, ValueError):
            return
        self.stereo_pending_ez = [*self.stereo_pending_ez, *(int(b.id) for b in pasted if b)]
        if reviews or entries:
            self.stereo_pending_reviews = [*self.stereo_pending_reviews, *reviews]
            self.stereo_pending_contradictions = [
                *self.stereo_pending_contradictions, *entries
            ]
            self.stereo_convention = None

    def _sync_stereo_descriptors(self) -> None:
        """Compatibilidad: el recálculo lo orquesta StereoSyncJournal.sync."""
        self._stereo_journal.sync()

    def set_geometry3d_coordinates(self, coordinates: CoordinateSet3D | None) -> None:
        """Actualiza la conformación 3D de este documento y notifica su revisión."""
        self.coordinate_set_3d = coordinates
        self.geometry3d_revision += 1
        self.document_revision += 1
        self.geometry3d_changed.emit(coordinates, self.geometry3d_revision)

    def _advance_document_revision(self, _index: int) -> None:
        """Invalida snapshots asíncronos tras cualquier comando/undo/redo."""
        self.document_revision += 1

    def _setup_view(self) -> None:
        """Método auxiliar para  setup view.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        self.setBackgroundBrush(QBrush(QColor("#E0E0E0")))
        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setRenderHint(QPainter.RenderHint.TextAntialiasing)

        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)

        self._update_scene_rect()

        self.setDragMode(QGraphicsView.DragMode.NoDrag)

        self._zoom_factor = 1.0
        self._min_zoom = 0.25
        self._max_zoom = 4.0

    def set_show_rulers(self, enabled: bool) -> None:
        """Actualiza el estado de show rulers.

        Args:
            enabled: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        self.show_rulers = enabled
        self.viewport().update()

    def set_show_grid(self, enabled: bool) -> None:
        """Actualiza el estado de show grid.

        Args:
            enabled: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        self.show_grid = enabled
        if self._grid_minor_item is not None:
            self._grid_minor_item.setVisible(enabled)
        if self._grid_major_item is not None:
            self._grid_major_item.setVisible(enabled)
        self.viewport().update()

    @staticmethod
    def _normalize_numbering_mode(mode: str) -> str:
        """Normaliza el modo de numeración a un valor soportado."""
        value = str(mode or "").strip().lower()
        if value in {"atoms", "structures", "both"}:
            return value
        return "atoms"

    def set_numbering_enabled(self, enabled: bool) -> None:
        """Activa/desactiva la numeración visual del lienzo."""
        self.state.numbering_enabled = bool(enabled)
        self.recompute_numbering()

    def set_numbering_mode(self, mode: str) -> None:
        """Configura modo de numeración: atoms, structures o both."""
        self.state.numbering_mode = self._normalize_numbering_mode(mode)
        self.recompute_numbering()

    def set_numbering_include_in_export(self, enabled: bool) -> None:
        """Define si la numeración se incluye en exportaciones."""
        self.state.numbering_include_in_export = bool(enabled)

    def set_numbering_style(
        self,
        *,
        font_size: Optional[float] = None,
        offset_x: Optional[float] = None,
        offset_y: Optional[float] = None,
        circle: Optional[bool] = None,
        color: Optional[str] = None,
        background: Optional[str] = None,
    ) -> None:
        """Actualiza estilo visual de numeración y refresca overlay."""
        if font_size is not None:
            self.state.numbering_font_size = max(1.0, float(font_size))
        if offset_x is not None:
            self.state.numbering_offset_x = float(offset_x)
        if offset_y is not None:
            self.state.numbering_offset_y = float(offset_y)
        if circle is not None:
            self.state.numbering_circle = bool(circle)
        if color:
            self.state.numbering_color = str(color)
        if background:
            self.state.numbering_background = str(background)
        # Si se actualiza estilo explícitamente, aplicarlo en todos los números existentes.
        if font_size is not None or color:
            font = self._numbering_font()
            color_value = QColor(self.state.numbering_color)
            for item in self._numbering_overlay_items:
                if item is None or item.scene() is not self.scene:
                    continue
                if font_size is not None:
                    item.setFont(font)
                if color:
                    item.setDefaultTextColor(color_value)
        self.recompute_numbering(force_reset=False)

    def recompute_numbering(self, force_reset: bool = False) -> None:
        """Recalcula y redibuja overlays de numeración."""
        if self._suspend_numbering_refresh:
            return
        self._cleanup_numbering_overlays()
        if not self.state.numbering_enabled or not self.model.atoms:
            self._clear_numbering_overlays()
            self._atom_numbering = {}
            self._structure_numbering = []
            return

        font = self._numbering_font()
        color = QColor(self.state.numbering_color)
        mode = self._normalize_numbering_mode(self.state.numbering_mode)
        self.state.numbering_mode = mode

        required_atom_ids: set[int] = set()
        required_structure_ids: set[int] = set()

        if mode in {"atoms", "both"}:
            self._atom_numbering = compute_atom_numbers(self.model)
            off_x = float(self.state.numbering_offset_x)
            off_y = float(self.state.numbering_offset_y)
            for atom_id, number in sorted(self._atom_numbering.items(), key=lambda item: item[0]):
                atom = self.model.atoms.get(atom_id)
                if atom is None:
                    continue
                required_atom_ids.add(int(atom_id))
                item = self._numbering_atom_items.get(int(atom_id))
                if item is None or item.scene() is not self.scene:
                    item = self._create_numbering_item(kind="atom", key=int(atom_id), auto_text=str(number))
                    self._numbering_atom_items[int(atom_id)] = item
                    self._numbering_overlay_items.append(item)
                self._update_numbering_item(
                    item=item,
                    auto_text=str(number),
                    anchor_x=float(atom.x) + off_x,
                    anchor_y=float(atom.y) + off_y,
                    base_positions=self._numbering_atom_base_pos,
                    key=int(atom_id),
                    font=font,
                    color=color,
                    force_reset=force_reset,
                )
        else:
            self._atom_numbering = {}

        if mode in {"structures", "both"}:
            self._structure_numbering = compute_structure_numbers(self.model)
            for numbered_structure in self._structure_numbering:
                structure_id = int(numbered_structure.structure_id)
                required_structure_ids.add(structure_id)
                item = self._numbering_structure_items.get(structure_id)
                auto_text = f"({numbered_structure.number})"
                if item is None or item.scene() is not self.scene:
                    item = self._create_numbering_item(
                        kind="structure",
                        key=structure_id,
                        auto_text=auto_text,
                    )
                    self._numbering_structure_items[structure_id] = item
                    self._numbering_overlay_items.append(item)
                self._update_numbering_item(
                    item=item,
                    auto_text=auto_text,
                    anchor_x=float(numbered_structure.x),
                    anchor_y=float(numbered_structure.y),
                    base_positions=self._numbering_structure_base_pos,
                    key=structure_id,
                    font=font,
                    color=color,
                    force_reset=force_reset,
                )
        else:
            self._structure_numbering = []

        for atom_id in list(self._numbering_atom_items.keys()):
            if atom_id not in required_atom_ids:
                self._drop_numbering_item(self._numbering_atom_items.pop(atom_id, None))
                self._numbering_atom_base_pos.pop(atom_id, None)
        for structure_id in list(self._numbering_structure_items.keys()):
            if structure_id not in required_structure_ids:
                self._drop_numbering_item(self._numbering_structure_items.pop(structure_id, None))
                self._numbering_structure_base_pos.pop(structure_id, None)

    def _numbering_font(self) -> QFont:
        """Fuente por defecto para números de numeración."""
        font = QFont(self.state.label_font_family)
        font_size = float(self.state.numbering_font_size)
        if font_size <= 0.0:
            font_size = 10.0
        font.setPointSizeF(font_size)
        font.setBold(False)
        font.setItalic(False)
        font.setUnderline(False)
        return font

    def _create_numbering_item(self, *, kind: str, key: int, auto_text: str) -> TextAnnotationItem:
        """Crea un item de texto para numeración editable/movible."""
        item = TextAnnotationItem(auto_text, 0.0, 0.0)
        item.setData(NUMBERING_TEXT_ROLE, True)
        item.setData(NUMBERING_KIND_ROLE, str(kind))
        item.setData(NUMBERING_KEY_ROLE, int(key))
        item.setData(NUMBERING_AUTO_TEXT_ROLE, str(auto_text))
        item.setFont(self._numbering_font())
        item.setDefaultTextColor(QColor(self.state.numbering_color))
        item.setOpacity(self.canvas_default_opacity())
        item.setZValue(35)
        self.scene.addItem(item)
        return item

    def _update_numbering_item(
        self,
        *,
        item: TextAnnotationItem,
        auto_text: str,
        anchor_x: float,
        anchor_y: float,
        base_positions: dict[int, tuple[float, float]],
        key: int,
        font: QFont,
        color: QColor,
        force_reset: bool,
    ) -> None:
        """Actualiza texto y posición de un item de numeración."""
        previous_auto = str(item.data(NUMBERING_AUTO_TEXT_ROLE) or "")
        current_text = item.toPlainText().strip()

        # Mantiene texto manual del usuario, salvo recalculo forzado.
        if force_reset or not current_text or current_text == previous_auto:
            if item.toPlainText() != auto_text:
                item.setPlainText(auto_text)
        item.setData(NUMBERING_AUTO_TEXT_ROLE, str(auto_text))

        if force_reset:
            item.setFont(font)
            item.setDefaultTextColor(color)

        rect = item.boundingRect()
        base_x = float(anchor_x) - rect.width() * 0.5
        base_y = float(anchor_y) - rect.height() * 0.5

        if force_reset:
            offset_x = 0.0
            offset_y = 0.0
        else:
            previous_base = base_positions.get(int(key))
            if previous_base is None:
                offset_x = 0.0
                offset_y = 0.0
            else:
                offset_x = float(item.pos().x()) - float(previous_base[0])
                offset_y = float(item.pos().y()) - float(previous_base[1])

        item.setPos(base_x + offset_x, base_y + offset_y)
        base_positions[int(key)] = (base_x, base_y)

    def _drop_numbering_item(self, item: Optional[TextAnnotationItem]) -> None:
        """Elimina un item de numeración de la escena y colecciones."""
        if item is None:
            return
        if item in self._numbering_overlay_items:
            self._numbering_overlay_items.remove(item)
        if item.scene() is self.scene:
            self.scene.removeItem(item)

    def _cleanup_numbering_overlays(self) -> None:
        """Limpia referencias a items de numeración borrados externamente."""
        self._numbering_overlay_items = [
            item
            for item in self._numbering_overlay_items
            if item is not None and item.scene() is self.scene
        ]
        for atom_id, item in list(self._numbering_atom_items.items()):
            if item is None or item.scene() is not self.scene:
                self._numbering_atom_items.pop(atom_id, None)
                self._numbering_atom_base_pos.pop(atom_id, None)
        for structure_id, item in list(self._numbering_structure_items.items()):
            if item is None or item.scene() is not self.scene:
                self._numbering_structure_items.pop(structure_id, None)
                self._numbering_structure_base_pos.pop(structure_id, None)

    def _clear_numbering_overlays(self) -> None:
        """Elimina todos los overlays de numeración."""
        for item in list(self._numbering_overlay_items):
            self._drop_numbering_item(item)
        self._numbering_overlay_items.clear()
        self._numbering_atom_items.clear()
        self._numbering_structure_items.clear()
        self._numbering_atom_base_pos.clear()
        self._numbering_structure_base_pos.clear()

    def paintEvent(self, event) -> None:
        """Método auxiliar para paintEvent.

        Args:
            event: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        super().paintEvent(event)
        if not self.show_rulers:
            return
        painter = QPainter(self.viewport())
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        if self.show_rulers:
            self._paint_rulers(painter)
        painter.end()

    def _paint_rulers(self, painter: QPainter) -> None:
        """Método auxiliar para  paint rulers.

        Args:
            painter: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        rect = self.viewport().rect()
        thickness = RULER_THICKNESS_PX
        bg = QColor("#F2F2F2")
        border = QColor("#B0B0B0")
        text_color = QColor("#4A4A4A")
        painter.fillRect(0, 0, rect.width(), thickness, bg)
        painter.fillRect(0, 0, thickness, rect.height(), bg)
        painter.setPen(QPen(border, 1))
        painter.drawLine(thickness, thickness, rect.width(), thickness)
        painter.drawLine(thickness, thickness, thickness, rect.height())

        font = painter.font()
        font.setPointSize(8)
        painter.setFont(font)
        painter.setPen(QPen(text_color, 1))

        top_left_scene = self.mapToScene(0, 0)
        bottom_right_scene = self.mapToScene(rect.width(), rect.height())
        x_start = math.floor(top_left_scene.x() / RULER_MAJOR_STEP_PX) * RULER_MAJOR_STEP_PX
        x_end = math.ceil(bottom_right_scene.x() / RULER_MAJOR_STEP_PX) * RULER_MAJOR_STEP_PX
        y_start = math.floor(top_left_scene.y() / RULER_MAJOR_STEP_PX) * RULER_MAJOR_STEP_PX
        y_end = math.ceil(bottom_right_scene.y() / RULER_MAJOR_STEP_PX) * RULER_MAJOR_STEP_PX

        minor_step_view = abs(
            self.mapFromScene(QPointF(RULER_MINOR_STEP_PX, 0)).x()
            - self.mapFromScene(QPointF(0, 0)).x()
        )
        draw_minor = minor_step_view >= 4

        x = x_start
        while x <= x_end:
            x_view = self.mapFromScene(QPointF(x, 0)).x()
            if x_view >= thickness:
                painter.drawLine(
                    x_view, thickness - 1, x_view, thickness - 9
                )
                painter.drawText(x_view + 2, thickness - 11, str(int(x)))
                if draw_minor:
                    minor = x + RULER_MINOR_STEP_PX
                    while minor < x + RULER_MAJOR_STEP_PX and minor <= x_end:
                        minor_view = self.mapFromScene(QPointF(minor, 0)).x()
                        if minor_view >= thickness:
                            painter.drawLine(
                                minor_view, thickness - 1, minor_view, thickness - 5
                            )
                        minor += RULER_MINOR_STEP_PX
            x += RULER_MAJOR_STEP_PX

        y = y_start
        while y <= y_end:
            y_view = self.mapFromScene(QPointF(0, y)).y()
            if y_view >= thickness:
                painter.drawLine(
                    thickness - 1, y_view, thickness - 9, y_view
                )
                painter.drawText(2, y_view - 2, str(int(y)))
                if draw_minor:
                    minor = y + RULER_MINOR_STEP_PX
                    while minor < y + RULER_MAJOR_STEP_PX and minor <= y_end:
                        minor_view = self.mapFromScene(QPointF(0, minor)).y()
                        if minor_view >= thickness:
                            painter.drawLine(
                                thickness - 1, minor_view, thickness - 5, minor_view
                            )
                        minor += RULER_MINOR_STEP_PX
            y += RULER_MAJOR_STEP_PX

    def leaveEvent(self, event) -> None:
        """Método auxiliar para leaveEvent.

        Args:
            event: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        super().leaveEvent(event)

    def _create_paper(self) -> None:
        """Método auxiliar para  create paper.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        for item in self._paper_scene_items():
            self.scene.removeItem(item)
        self.paper = QGraphicsRectItem(0, 0, self.paper_width, self.paper_height)
        self.paper.setBrush(QBrush(Qt.GlobalColor.white))
        self.paper.setPen(QPen(QColor("#CCCCCC"), 1))
        self.paper.setZValue(-10)
        self.paper.setData(PAPER_ITEM_ROLE, True)

        shadow = QGraphicsDropShadowEffect()
        shadow.setBlurRadius(20)
        shadow.setColor(QColor(0, 0, 0, 80))
        shadow.setOffset(5, 5)
        self.paper.setGraphicsEffect(shadow)

        self.scene.addItem(self.paper)
        self._create_grid()
        self.center_on_paper()

    def _is_paper_scene_item(self, item: QGraphicsItem) -> bool:
        """Detecta la hoja de trabajo, incluyendo duplicados huérfanos legacy."""
        if item is None or item.scene() is not self.scene:
            return False
        try:
            if bool(item.data(PAPER_ITEM_ROLE)):
                return True
        except Exception:
            return False
        if not isinstance(item, QGraphicsRectItem):
            return False
        if item.parentItem() is not None or item.zValue() > -9.5:
            return False
        rect = item.rect()
        if (
            abs(float(rect.x())) > 0.1
            or abs(float(rect.y())) > 0.1
            or rect.width() <= 0.0
            or rect.height() <= 0.0
        ):
            return False
        try:
            brush = item.brush()
            pen = item.pen()
            brush_color = brush.color().name().lower()
            pen_color = pen.color().name().lower()
        except Exception:
            return False
        return brush_color == "#ffffff" and pen_color == "#cccccc"

    def _paper_scene_items(self) -> list[QGraphicsRectItem]:
        """Devuelve todas las hojas visibles/huérfanas presentes en la escena."""
        return [
            item
            for item in self.scene.items()
            if isinstance(item, QGraphicsRectItem) and self._is_paper_scene_item(item)
        ]

    def _create_grid(self) -> None:
        """Método auxiliar para  create grid.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        if self._grid_minor_item is not None:
            self.scene.removeItem(self._grid_minor_item)
            self._grid_minor_item = None
        if self._grid_major_item is not None:
            self.scene.removeItem(self._grid_major_item)
            self._grid_major_item = None
        minor_path = QPainterPath()
        for x in range(0, self.paper_width + 1, GRID_MINOR_STEP_PX):
            minor_path.moveTo(x, 0)
            minor_path.lineTo(x, self.paper_height)
        for y in range(0, self.paper_height + 1, GRID_MINOR_STEP_PX):
            minor_path.moveTo(0, y)
            minor_path.lineTo(self.paper_width, y)

        major_path = QPainterPath()
        for x in range(0, self.paper_width + 1, GRID_MAJOR_STEP_PX):
            major_path.moveTo(x, 0)
            major_path.lineTo(x, self.paper_height)
        for y in range(0, self.paper_height + 1, GRID_MAJOR_STEP_PX):
            major_path.moveTo(0, y)
            major_path.lineTo(self.paper_width, y)

        self._grid_minor_item = QGraphicsPathItem(minor_path)
        self._grid_minor_item.setPen(QPen(QColor("#D8D8D8"), 0))
        self._grid_minor_item.setZValue(-9)
        self._grid_minor_item.setVisible(self.show_grid)
        self.scene.addItem(self._grid_minor_item)

        self._grid_major_item = QGraphicsPathItem(major_path)
        self._grid_major_item.setPen(QPen(QColor("#C4C4C4"), 0))
        self._grid_major_item.setZValue(-9)
        self._grid_major_item.setVisible(self.show_grid)
        self.scene.addItem(self._grid_major_item)

    def _create_overlays(self) -> None:
        """Método auxiliar para  create overlays.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        self._hover_atom_indicator = HoverAtomIndicatorItem()
        self._hover_bond_indicator = HoverBondIndicatorItem()
        self._optimize_zone = OptimizeZoneItem()
        self._preview_bond_item = PreviewBondItem()
        self._preview_ring_item = PreviewRingItem()
        self._preview_chain_item = PreviewChainItem()
        self._preview_chain_label = PreviewChainLabelItem()
        self._preview_arrow_item = PreviewArrowItem()

        self.scene.addItem(self._hover_atom_indicator)
        self.scene.addItem(self._hover_bond_indicator)
        self.scene.addItem(self._optimize_zone)
        self.scene.addItem(self._preview_bond_item)
        self.scene.addItem(self._preview_ring_item)
        self.scene.addItem(self._preview_chain_item)
        self.scene.addItem(self._preview_chain_label)
        self.scene.addItem(self._preview_arrow_item)
        self._overlays_ready = True

    def center_on_paper(self) -> None:
        """Método auxiliar para center on paper.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        self.centerOn(self.paper_width / 2, self.paper_height / 2)

    def set_paper_size(self, width: int, height: int) -> None:
        """Actualiza el estado de paper size.

        Args:
            width: Descripción del parámetro.
            height: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        width = max(200, int(width))
        height = max(200, int(height))
        if width == self.paper_width and height == self.paper_height:
            return
        self.paper_width = width
        self.paper_height = height
        if getattr(self, "paper", None) is not None:
            self.scene.removeItem(self.paper)
            self.paper = None
        self._update_scene_rect()
        self._create_paper()
        self.center_on_paper()
        self._update_selection_overlay()
        self.viewport().update()

    def begin_validation_batch(self) -> None:
        """Agrupa validaciones y marcas de anillo para hacerlas una sola vez al final."""
        self._validation_batch_depth += 1

    def end_validation_batch(self) -> None:
        """Cierra un lote de validación y ejecuta la validación pendiente si toca."""
        if self._validation_batch_depth <= 0:
            self._validation_batch_depth = 0
            return
        self._validation_batch_depth -= 1
        if self._validation_batch_depth == 0 and self._ring_refresh_pending:
            self._refresh_bond_ring_flags()
        if self._validation_batch_depth == 0 and self._validation_dirty:
            self._validation_dirty = False
            self.validate_structure()

    def request_structure_validation(self) -> list[int]:
        """Valida ahora o difiere la validación si se está en un batch."""
        if self._validation_batch_depth > 0:
            self._validation_dirty = True
            return []
        self._validation_dirty = False
        return self.validate_structure()

    def request_full_scene_sync(self) -> None:
        """Marca que el siguiente cambio de undo stack debe resincronizar toda la escena."""
        self._force_full_scene_sync_on_undo_change = True

    def zoom_in(self) -> None:
        """Método auxiliar para zoom in.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        if self._zoom_factor < self._max_zoom:
            self._zoom_factor *= 1.2
            self.scale(1.2, 1.2)
            self._update_scene_rect()
            self._update_selection_overlay()

    def zoom_out(self) -> None:
        """Método auxiliar para zoom out.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        if self._zoom_factor > self._min_zoom:
            self._zoom_factor /= 1.2
            self.scale(1 / 1.2, 1 / 1.2)
            self._update_scene_rect()
            self._update_selection_overlay()

    def _show_status_message(self, message: str, timeout_ms: int = 7000) -> None:
        """Muestra un mensaje transitorio si la ventana padre expone barra de estado."""
        if not message:
            return
        try:
            window = self.window()
        except RuntimeError:
            return
        if window is None or not hasattr(window, "statusBar"):
            return
        try:
            status_bar = window.statusBar()
        except Exception:
            return
        if status_bar is None:
            return
        try:
            status_bar.showMessage(str(message), int(timeout_ms))
        except Exception:
            return

    def _update_scene_rect(self) -> None:
        # NOTE: The sceneRect drives scroll bar ranges. If we compute its margin
        # purely in view pixels, zooming out makes the visible scene area
        # (in scene units) much larger than the margin, which can clamp the view
        # and make parts of the paper unreachable after resizes.
        """Método auxiliar para  update scene rect.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        viewport_rect = self.viewport().rect()
        if viewport_rect.isEmpty():
            view_w = float(self.viewport().width())
            view_h = float(self.viewport().height())
        else:
            view_poly = self.mapToScene(viewport_rect)
            view_bounds = view_poly.boundingRect()
            view_w = float(view_bounds.width())
            view_h = float(view_bounds.height())

        margin = max(100.0, view_w, view_h)

        # Grow the workspace around the paper and all molecular coordinates.
        # Keep the current viewport in the new bounds so undoing an outlying
        # drawing cannot clamp the user back to the page.
        current_center = self.mapToScene(viewport_rect.center()) if not viewport_rect.isEmpty() else None
        content_bounds = QRectF(0.0, 0.0, float(self.paper_width), float(self.paper_height))
        for atom in self.model.atoms.values():
            atom_x = float(atom.x)
            atom_y = float(atom.y)
            if math.isfinite(atom_x) and math.isfinite(atom_y):
                content_bounds = content_bounds.united(
                    QRectF(atom_x - 1.0, atom_y - 1.0, 2.0, 2.0)
                )
        if not viewport_rect.isEmpty():
            visible_bounds = self.mapToScene(viewport_rect).boundingRect()
            if not visible_bounds.isEmpty():
                content_bounds = content_bounds.united(visible_bounds)
        self.scene.setSceneRect(
            content_bounds.adjusted(-margin, -margin, margin, margin)
        )
        if current_center is not None:
            self.centerOn(current_center)

    def resizeEvent(self, event) -> None:
        """Método auxiliar para resizeEvent.

        Args:
            event: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        super().resizeEvent(event)
        self._update_scene_rect()
        self._update_selection_overlay()
        # Compare in scene units so zoom level is respected.
        viewport_rect = self.viewport().rect()
        if viewport_rect.isEmpty():
            return
        view_bounds = self.mapToScene(viewport_rect).boundingRect()
        if view_bounds.width() >= self.paper_width and view_bounds.height() >= self.paper_height:
            self.center_on_paper()

    def showEvent(self, event) -> None:
        """Método auxiliar para showEvent.

        Args:
            event: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        super().showEvent(event)
        if not getattr(self, "_pending_initial_center", False):
            return
        self._pending_initial_center = False
        QTimer.singleShot(0, self._center_canvas_initial)

    def _center_canvas_initial(self) -> None:
        """Método auxiliar para  center canvas initial.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la escena.
        """
        if self.viewport().rect().isEmpty():
            self._pending_initial_center = True
            return
        self._update_scene_rect()
        self.center_on_paper()
        self._update_selection_overlay()
