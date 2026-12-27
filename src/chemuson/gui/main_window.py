"""
Ventana principal de Chemuson.

Compone menús, barras de herramientas, docks y el lienzo central.
"""

from collections.abc import Mapping
import json
from PyQt6 import sip
from PyQt6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QInputDialog,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QProgressDialog,
    QTextEdit,
)
from PyQt6.QtCore import Qt, QEvent, QPointF, QPoint, QThread, QTimer
from PyQt6.QtGui import QAction, QColor, QCursor, QTextCursor
from dataclasses import dataclass, fields
from typing import Optional
import copy
import math
import os

from chemuson.gui.canvas import (
    ChemusonCanvas,
)
from chemuson.core.model import MolGraph
from chemuson.gui.items import EnergyDiagramItem
from chemuson.gui.elemental_analysis_dialog import ElementalAnalysisDialog
from chemuson.gui.periodic_table import PeriodicTableDialog
from chemuson.gui.styles import get_tool_palette_stylesheet
from chemuson.gui.theme import apply_theme, resolve_theme_name
from chemuson.gui.icons import set_icon_theme
from chemuson.gui.dialogs import (
    MolecularAssistantDialog,
    PreferencesDialog,
    QuickStartDialog,
    StyleDialog,
)
from chemuson.gui.template_library import DEFAULT_CATEGORY_USER
from chemuson.gui.template_browser_service import (
    TemplateBrowserContext,
)
from chemuson.gui.semantic_diagram_workflow import (
    SemanticDiagramWorkflowContext,
)
from chemuson.gui.controllers import (
    CompChemJobSpec,
    DocumentDiscardContext,
    DocumentTabsContext,
    FileWorkflowContext,
    RecentFilesContext,
    RecoveryController,
    TemplateControllerContext,
    UpdateControllerContext,
)
from chemuson.geometry3d import (
    CoordinateSet3D,
    ForceField,
    OptimizationSettings,
    project_conformer_to_2d,
    scene_molecule_from_graph,
    translated_generated_hydrogen_metadata,
)
from chemuson.geometry3d.export_xyz import molgraph_to_xyz
from chemuson.compchem.exporters import (
    export_gaussian_input,
    export_nwchem_input,
    export_orca_input,
)
from chemuson.gui.rich_text_dialog_service import (
    open_rich_text_value_dialog,
    rich_text_editor_value,
)
from chemuson.gui.background_workers import (
    _DescriptorWorker,
    _NameToStructureWorker,
)
from chemuson.gui.clean2d_geometry import (
    align_coords_to_reference,
    average_bond_length,
    coords_center,
    project_missing_hydrogen_coords,
    rescale_coords_to_bond_length,
)
from chemuson.gui.shell import assemble_application_shell
from chemuson.gui.worker_threads import ownerless_threads, retain_until_stopped
from chemuson.platform.settings import (
    AIProviderPreferences,
    MolecularAssistantPreferences,
    NamingPreferences,
    UiPreferences,
    load_ai_provider_preferences,
    load_molecular_assistant_preferences,
    load_naming_preferences,
    load_ui_preferences,
    save_ai_provider_preferences,
    save_molecular_assistant_preferences,
    save_naming_preferences,
    save_ui_preferences,
    setting_bool,
)
from chemuson.update import UpdateSettings
from chemuson.version import get_app_version

__all__ = [
    "ChemusonWindow",
]


@dataclass(slots=True)
class _MolecularAssistantTransformContext:
    """Source snapshot plus worker-produced source SMILES."""

    canvas: ChemusonCanvas
    atom_ids: frozenset[int]
    source_graph: MolGraph
    source_signature: tuple
    target_center: QPointF
    source_smiles: str | None = None


class ChemusonWindow(QMainWindow):
    """
    Ventana principal del editor molecular Chemuson.
    Coordina acciones de menú, toolbars y el lienzo de dibujo.
    """
    def __init__(self) -> None:
        """Inicializa la instancia y delega el ensamblaje del application shell."""
        super().__init__()
        self._shutdown_started = False
        self._close_approved = False
        self._async_shutdown_complete = False
        self._shutdown_threads: set[QThread] = set()
        self._onboarding_start_scheduled = False
        assemble_application_shell(self)

    def showEvent(self, event) -> None:  # noqa: N802
        """Inicia el onboarding después del primer layout visible de Qt."""
        super().showEvent(event)
        if not self._onboarding_start_scheduled:
            self._onboarding_start_scheduled = True
            QTimer.singleShot(0, self._maybe_show_onboarding)

    def _apply_theme(self) -> None:
        """Aplica el tema actual a la ventana y a las barras con estilo propio."""
        resolved_theme = resolve_theme_name(self.current_theme)
        apply_theme(self, resolved_theme)
        viewport_dock = getattr(self, "viewport3d_dock", None)
        if viewport_dock is not None:
            viewport_dock.set_theme(resolved_theme)
        set_icon_theme(resolved_theme)
        toolbar_stylesheet = get_tool_palette_stylesheet(resolved_theme)
        for toolbar in (getattr(self, "toolbar", None), getattr(self, "symbols_toolbar", None)):
            if toolbar is not None:
                toolbar.setStyleSheet(toolbar_stylesheet)
        if hasattr(self, "_ui_builder"):
            self._ui_builder.refresh_main_toolbar_icons(self)
        if hasattr(self, "action_theme_toggle"):
            self.action_theme_toggle.blockSignals(True)
            self.action_theme_toggle.setChecked(resolved_theme == "dark")
            self.action_theme_toggle.blockSignals(False)
        app_bar = getattr(self, "app_bar", None)
        if app_bar is not None:
            app_bar.refresh_icons(resolved_theme)
        for widget_name in ("toolbar", "symbols_toolbar", "text_toolbar"):
            widget = getattr(self, widget_name, None)
            if widget is not None and hasattr(widget, "refresh_icons"):
                widget.refresh_icons()
        # Fase 4: el rail re-lee iconos de los toolbars (ya regenerados)
        # y reconstruye los flyouts (menús reconstruidos por los toolbars).
        tool_rail = getattr(self, "tool_rail", None)
        if tool_rail is not None:
            tool_rail.refresh_icons(resolved_theme)
        # Fase 6: la paleta de comandos re-tinta iconos y filas (su QSS viene
        # del stylesheet de la ventana aplicado por ``apply_theme``).
        command_palette = getattr(self, "command_palette", None)
        if command_palette is not None:
            command_palette.refresh_theme(resolved_theme)

    def toggle_theme(self, checked: bool | None = None) -> None:
        """Cambia entre modo claro y oscuro."""
        if checked is None:
            self.current_theme = "dark" if self.current_theme == "light" else "light"
        else:
            self.current_theme = "dark" if checked else "light"
        self._apply_theme()

    def _load_theme_preferences(self) -> None:
        """Carga las preferencias UI persistidas antes de montar las regiones."""
        preferences = load_ui_preferences(self._settings)
        self.current_theme = preferences.theme
        self._show_menu_bar = preferences.show_menu_bar
        self._show_main_toolbar = preferences.show_main_toolbar

    def _create_menu_bar(self) -> None:
        """Construye menús principales delegando el wiring repetitivo."""
        self._ui_builder.build_menu_bar(self)
        # El ``QMenuBar`` conserva los seis menús originales; el agregador
        # de la hamburguesa reutiliza esos mismos ``QMenu`` para el modo
        # compacto, sin duplicar acciones, atajos ni callbacks.
        self._menu_aggregator = QMenu("Menú", self)
        for top in self.menuBar().actions():
            top_menu = top.menu()
            if top_menu is not None:
                self._menu_aggregator.addMenu(top_menu)
        # La hamburguesa de la app bar abre ``_menu_aggregator`` vía la
        # señal ``menuRequested`` (una sola vía; sin ``setMenu`` para no
        # abrir dos popups simultáneos).

    def _on_toggle_menu_bar(self, visible: bool) -> None:
        """Alterna y persiste el menubar clásico sin reconstruir menús."""
        self._show_menu_bar = bool(visible)
        self.menuBar().setVisible(self._show_menu_bar)
        save_ui_preferences(
            self._settings,
            UiPreferences(
                theme=self.current_theme,
                show_menu_bar=self._show_menu_bar,
                show_main_toolbar=self._show_main_toolbar,
            ),
        )

    def _on_toggle_main_toolbar(self, visible: bool) -> None:
        """Persiste la visibilidad del QToolBar principal existente."""
        self._show_main_toolbar = bool(visible)
        toolbar = getattr(self, "main_toolbar", None)
        if toolbar is not None:
            toolbar.setVisible(self._show_main_toolbar)
        save_ui_preferences(
            self._settings,
            UiPreferences(
                theme=self.current_theme,
                show_menu_bar=self._show_menu_bar,
                show_main_toolbar=self._show_main_toolbar,
            ),
        )

    def _open_main_menu_popup(self) -> None:
        """Abre el menú agregado (los 6 menús originales) como popup.

        Anclado bajo la hamburguesa de la app bar (clic o tecla Alt).
        Navegación entre menús con las flechas, como en la barra clásica.
        """
        menu = getattr(self, "_menu_aggregator", None)
        if menu is None:
            return
        app_bar = getattr(self, "app_bar", None)
        if app_bar is not None:
            pos = app_bar.menu_button.mapToGlobal(
                QPoint(0, app_bar.menu_button.height())
            )
        else:
            pos = QCursor.pos()
        menu.popup(pos)

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        """Alt sin modificadores abre el agregador con los menús originales."""
        if (
            event.type() == QEvent.Type.KeyPress
            and event.key() == Qt.Key.Key_Alt
            and event.modifiers() == Qt.KeyboardModifier.NoModifier
        ):
            self._open_main_menu_popup()
            return True
        return super().eventFilter(obj, event)
    
    # -------------------------------------------------------------------------
    # Main Toolbar
    # -------------------------------------------------------------------------
    def _create_main_toolbar(self) -> None:
        """Construye la barra superior principal."""
        self._ui_builder.build_main_toolbar(self)

    def _create_document_tab(self, make_current: bool = False) -> ChemusonCanvas:
        """Crea una nueva pestaña con su propio canvas independiente."""
        return self._tab_manager.create_document_tab(
            make_current=make_current,
            prepare_canvas=lambda canvas: (
                self._apply_default_numbering_to_canvas(canvas),
                self._apply_default_naming_to_canvas(canvas),
            ),
            clean_state_changed=self._on_canvas_clean_state_changed,
        )

    def _apply_default_numbering_to_canvas(self, canvas: ChemusonCanvas) -> None:
        """Aplica preferencias globales de numeración a un nuevo documento."""
        self._view_controller.apply_default_numbering_to_canvas(self, canvas)

    def _apply_default_naming_to_canvas(self, canvas: ChemusonCanvas) -> None:
        """Aplica preferencias globales de nomenclatura al documento."""
        canvas.name_advanced_enabled = bool(self._name_advanced_default)
        canvas.name_rdkit_isolated = bool(self._name_rdkit_isolated_default)

    def _set_canvas_file_path(self, canvas: ChemusonCanvas, filepath: Optional[str]) -> None:
        """Asigna ruta de archivo a una pestaña y actualiza su título."""
        self._document_controller.set_canvas_file_path(
            self._document_tabs_context(),
            canvas,
            filepath,
        )

    def _on_canvas_clean_state_changed(
        self,
        canvas: ChemusonCanvas,
        clean: Optional[bool] = None,
    ) -> None:
        """Actualiza el título de pestaña cuando cambia estado clean/dirty."""
        self._tab_manager.on_canvas_clean_state_changed(canvas, clean)

    def _tabs_alive(self) -> bool:
        """Indica si el widget de pestañas sigue disponible."""
        return self._tab_manager.tabs_alive()

    def _canvas_from_tab_index(self, index: int) -> Optional[ChemusonCanvas]:
        """Obtiene el canvas asociado al índice de pestaña."""
        return self._tab_manager.canvas_from_tab_index(index)

    def _update_tab_title(self, canvas: ChemusonCanvas) -> None:
        """Actualiza título y tooltip de la pestaña asociada al canvas."""
        self._document_controller.update_tab_title(self._document_tabs_context(), canvas)

    def _on_tab_changed(self, index: int) -> None:
        """Activa el canvas correspondiente al cambiar de pestaña."""
        canvas = self._canvas_from_tab_index(index)
        if canvas is None:
            return
        self._set_active_canvas(canvas, clear_tool_selection=True)
        app_bar = getattr(self, "app_bar", None)
        if app_bar is not None:
            app_bar.select(index)

    # -------------------------------------------------------------------------
    # App bar / pestañas de documento (Fase 3)
    # -------------------------------------------------------------------------
    def _on_document_tabs_changed(self, _tab_manager) -> None:
        """Observer de ``CanvasTabManager``: resync completo del espejo."""
        self._sync_app_bar_tabs()

    def _on_document_tab_updated(self, _tab_manager, canvas) -> None:
        """Callback ``on_tab_updated`` de ``CanvasTabManager``.

        ``update_tab_title`` (contrato histórico de título + ``" *"``) acaba
        de ejecutarse; pasa el mismo estado real al espejo de la pestaña.
        """
        self._sync_app_bar_tab_text(self.tabs.indexOf(canvas))

    def _on_document_tab_activated(self, index: int) -> None:
        """Clic en una pestaña del espejo: activa la pestaña real existente."""
        if 0 <= index < self.tabs.count() and index != self.tabs.currentIndex():
            self.tabs.setCurrentIndex(index)

    def _on_document_tab_moved(self, from_index: int, to_index: int) -> None:
        """Reordenamiento por drag en el espejo: mueve la pestaña real."""
        if 0 <= from_index < self.tabs.count():
            self.tabs.tabBar().moveTab(from_index, to_index)

    # -------------------------------------------------------------------------
    # Paleta de comandos (Fase 6)
    # -------------------------------------------------------------------------
    def _open_command_palette(self) -> None:
        """Abre la paleta de comandos (camino único: Ctrl+P y la píldora)."""
        palette = getattr(self, "command_palette", None)
        if palette is None:
            return
        # La píldora y Ctrl+P comparten esta misma acción de apertura; si el
        # usuario pulsa Ctrl+P con la paleta ya abierta, se cierra (toggle).
        if palette.is_open():
            palette.close_overlay()
            return
        self._refresh_command_registry_templates()
        self.command_palette.open()

    def _on_command_palette_executed(self, action) -> None:
        """Callback tras ejecutar un comando desde la paleta.

        No hace nada funcional por sí mismo (la ``QAction`` ya se disparó por
        delegación a ``trigger``); se expone para tests y para refrescar
        entradas que dependen del estado (p. ej. plantillas tras añadir una).
        """
        if action is None:
            return
        self._refresh_command_registry_templates()

    def _refresh_command_registry_templates(self) -> None:
        """Resincroniza las entradas de plantilla del registro con el menú.

        El menú dinámico ``templates_menu`` es la fuente de verdad de las
        plantillas (``TemplateBrowserService``); al cambiar la biblioteca, las
        ``QAction`` del menú se regeneran, por lo que se reconstruye el registro
        una sola vez más (deduplicación por identidad evita duplicados).
        """
        registry = getattr(self, "_command_registry", None)
        palette = getattr(self, "command_palette", None)
        if registry is None or palette is None:
            return
        from chemuson.gui.command_registry import build_command_registry

        fresh = build_command_registry(self)
        registry._entries = fresh._entries
        registry._by_action = fresh._by_action

    def _maybe_show_onboarding(self) -> None:
        """Muestra el onboarding nativo después de finalizar el primer layout.

        Persiste ``ui/onboarding/completed`` **solo** cuando el onboarding se
        considera completado (el mismo ``QSettings`` que el resto de la GUI):
        - completar los tres pasos → ``True``;
        - cerrar anticipadamente con "No volver a mostrar" → ``True``;
        - cerrar anticipadamente sin marcar → NO se persiste: el onboarding
          se ofrece de nuevo en el siguiente arranque.
        El ``QuickStartDialog`` clásico (menú Ayuda) se conserva. El overlay
        se crea tras el primer ``showEvent`` para que sus objetivos visibles
        tengan geometría final; el tercer paso resalta el menú del AppBar y no
        abre ni usa la geometría del SidePanel oculto.
        """
        from chemuson.gui.onboarding import OnboardingOverlay
        from chemuson.platform.settings import application_settings, setting_bool

        settings = application_settings()
        if setting_bool(settings.value("ui/onboarding/completed", False), False):
            return
        overlay = OnboardingOverlay(
            self,
            targets=[self.tool_rail, self.canvas, self.app_bar.menu_button],
        )

        def _on_finished(completed: bool) -> None:
            if completed:
                settings.setValue("ui/onboarding/completed", True)
                settings.sync()
            overlay.deleteLater()

        overlay.finished.connect(_on_finished)
        overlay.show()

    def _sync_app_bar_tabs(self) -> None:
        """Resincroniza el espejo completo con el estado real de pestañas.

        Se invoca tras cada cambio estructural (observer de
        ``CanvasTabManager``). Títulos desde ``tab_manager.tab_titles`` y
        suciedad desde ``undo_stack.isClean()``: el mismo estado que usa
        ``CanvasTabManager.update_tab_title`` (no se inventa un segundo
        estado).
        """
        app_bar = getattr(self, "app_bar", None)
        if app_bar is None or not self._tabs_alive():
            return
        titles: list[str] = []
        dirty: list[bool] = []
        for index in range(self.tabs.count()):
            canvas = self._canvas_from_tab_index(index)
            if canvas is None:
                continue
            titles.append(self._tab_manager.tab_titles.get(canvas, "Sin título"))
            dirty.append(not canvas.undo_stack.isClean())
        app_bar.sync_tabs(titles, dirty, self.tabs.currentIndex())

    def _sync_app_bar_tab_text(self, index: int) -> None:
        """Actualiza título/suciedad de una pestaña del espejo (estado real)."""
        app_bar = getattr(self, "app_bar", None)
        if app_bar is None or not self._tabs_alive() or index < 0:
            return
        canvas = self._canvas_from_tab_index(index)
        if canvas is None:
            return
        app_bar.set_tab(
            index,
            self._tab_manager.tab_titles.get(canvas, "Sin título"),
            not canvas.undo_stack.isClean(),
        )

    def _on_tab_close_requested(self, index: int) -> None:
        """Maneja cierre por botón X de una pestaña."""
        canvas = self._canvas_from_tab_index(index)
        if canvas is None:
            return
        self._close_canvas_tab(canvas)

    def _close_canvas_tab(self, canvas: ChemusonCanvas) -> bool:
        """Cierra una pestaña si no hay cambios pendientes o el usuario confirma."""
        had_single_tab = self.tabs.count() == 1
        closed = self._tab_manager.close_canvas_tab(
            canvas,
            confirm_discard=self._confirm_discard_changes,
            before_discard=self._before_canvas_discard,
            create_replacement=lambda: self._create_document_tab(make_current=True),
            activate_canvas=self._set_active_canvas,
        )
        if closed and had_single_tab and self.tabs.count() == 1:
            self.statusBar().showMessage("Se creó un documento nuevo.")
        return closed

    def _before_canvas_discard(self, canvas: ChemusonCanvas) -> None:
        """Desconecta el canvas activo antes de retirarlo del tab widget."""
        if self._active_canvas_connected is canvas:
            self._disconnect_canvas_signals(canvas)
            self._active_canvas_connected = None

    def _connect_canvas_signals(self, canvas: ChemusonCanvas) -> None:
        """Conecta señales del canvas activo a la UI principal."""
        canvas.selection_changed.connect(self._on_selection_changed)
        canvas.undo_stack.canUndoChanged.connect(self.action_undo.setEnabled)
        canvas.undo_stack.canRedoChanged.connect(self.action_redo.setEnabled)
        canvas.undo_stack.indexChanged.connect(self._on_active_undo_index_changed)
        canvas.geometry3d_changed.connect(self._on_active_canvas_geometry3d_changed)

    def _disconnect_canvas_signals(self, canvas: ChemusonCanvas) -> None:
        """Desconecta señales del canvas activo anterior."""
        for signal, slot in (
            (canvas.selection_changed, self._on_selection_changed),
            (canvas.undo_stack.canUndoChanged, self.action_undo.setEnabled),
            (canvas.undo_stack.canRedoChanged, self.action_redo.setEnabled),
            (canvas.undo_stack.indexChanged, self._on_active_undo_index_changed),
            (canvas.geometry3d_changed, self._on_active_canvas_geometry3d_changed),
        ):
            try:
                signal.disconnect(slot)
            except (TypeError, RuntimeError):
                pass

    def _sync_view_actions_from_canvas(self) -> None:
        """Sincroniza checks de menú Ver con el estado del canvas activo."""
        values = (
            (self.action_show_carbons, bool(self.canvas.state.show_implicit_carbons)),
            (self.action_show_hydrogens, bool(self.canvas.state.show_implicit_hydrogens)),
            (self.action_aromatic_circles, bool(self.canvas.state.use_aromatic_circles)),
            (self.action_rules, bool(self.canvas.show_rulers)),
            (self.action_crosshair, bool(self.canvas.show_grid)),
        )
        for action, checked in values:
            was_blocked = action.blockSignals(True)
            action.setChecked(checked)
            action.blockSignals(was_blocked)

    def _on_viewport3d_visibility_changed(self, visible: bool) -> None:
        """Carga geometría válida o agenda su generación al abrir el dock."""
        if not visible:
            return
        canvas = getattr(self, "canvas", None)
        dock = getattr(self, "viewport3d_dock", None)
        if canvas is None or dock is None:
            return
        if not getattr(canvas.model, "atoms", None):
            self._geometry3d_sync_timer.stop()
            dock.clear_scene()
            dock.set_status("No hay estructura para mostrar.")
            return
        coordset = self._compchem_preview_coordset or self._compchem_coordset
        if coordset is not None and self._geometry3d_is_compatible(canvas, coordset):
            self._refresh_viewport3d_scene()
            return
        if self._has_current_geometry_generation_job():
            dock.set_status("Actualizando geometría 3D…")
            return
        dock.clear_scene()
        self._schedule_geometry3d_sync()

    def _current_compchem_snapshot(self, canvas=None) -> tuple[str, tuple] | None:
        canvas = canvas or getattr(self, "canvas", None)
        if canvas is None:
            return None
        return (
            str(canvas.document_token),
            self._geometry3d_graph_signature(canvas.model),
        )

    def _compchem_snapshot_matches_current(self, snapshot: object, canvas) -> bool:
        if not isinstance(snapshot, tuple) or len(snapshot) != 2:
            return False
        if snapshot[0] != canvas.document_token:
            return False
        if isinstance(snapshot[1], tuple):
            return snapshot == self._current_compchem_snapshot(canvas)
        # Accept revision snapshots from legacy callers/tests while all new jobs
        # use chemical identity so 2D layout edits do not invalidate 3D work.
        return snapshot[1] == canvas.document_revision

    def _schedule_geometry3d_sync(self) -> None:
        canvas = getattr(self, "canvas", None)
        dock = getattr(self, "viewport3d_dock", None)
        timer = getattr(self, "_geometry3d_sync_timer", None)
        if self._shutdown_started or canvas is None or dock is None or timer is None:
            return
        if not getattr(canvas.model, "atoms", None):
            timer.stop()
            dock.clear_scene()
            dock.set_status("No hay estructura para mostrar.")
            return
        dock.set_status("Actualizando geometría 3D…")
        timer.start()

    def _has_current_geometry_generation_job(self) -> bool:
        canvas = getattr(self, "canvas", None)
        controller = getattr(self, "_compchem3d_controller", None)
        if canvas is None or controller is None:
            return False
        for job_id in controller.active_jobs():
            if (
                self._compchem_job_operations.get(int(job_id)) == "generate"
                and self._compchem_snapshot_matches_current(
                    self._compchem_job_snapshots.get(int(job_id)), canvas
                )
            ):
                return True
        return False

    def _start_geometry3d_sync_job(self) -> None:
        canvas = getattr(self, "canvas", None)
        dock = getattr(self, "viewport3d_dock", None)
        if (
            self._shutdown_started
            or canvas is None
            or dock is None
            or not dock.isVisible()
        ):
            return
        if not getattr(canvas.model, "atoms", None):
            dock.clear_scene()
            dock.set_status("No hay estructura para mostrar.")
            return
        coordset = canvas.coordinate_set_3d
        if coordset is not None and self._geometry3d_is_compatible(canvas, coordset):
            self._compchem_coordset = coordset
            self._refresh_viewport3d_scene()
            return
        if self._has_current_geometry_generation_job():
            dock.set_status("Actualizando geometría 3D…")
            return
        self._compchem_preview_coordset = None
        self._compchem_coordset = coordset
        dock.clear_scene()
        self._start_compchem_job("generate", backend="rdkit", force=False)

    def _on_viewport_render_status(self, message: str) -> None:
        status = str(message or "")
        if not status.startswith(("display_failed:", "render_requested:")):
            return
        viewport = getattr(self, "viewport3d_dock", None)
        compchem_dock = getattr(self, "compchem_dock", None)
        if viewport is None or compchem_dock is None:
            return
        scene_diagnostics = viewport.viewport.scene_diagnostics
        diagnostic_payload = {
            "error_code": scene_diagnostics.get("error_code")
            or status.split(":", 1)[0],
            "stage": scene_diagnostics.get("stage", "scene_display"),
            "scene": scene_diagnostics,
        }
        compchem_dock.set_status(status)
        compchem_dock.status_label.setToolTip(
            self._format_compchem_diagnostic_tooltip(diagnostic_payload)
        )

    def _refresh_viewport3d_scene(self) -> None:
        """Reconstruye la escena 3D sin escribir en el documento activo."""
        dock = getattr(self, "viewport3d_dock", None)
        coordset = getattr(self, "_compchem_preview_coordset", None)
        if coordset is None:
            coordset = getattr(self, "_compchem_coordset", None)
        canvas = getattr(self, "canvas", None)
        if dock is None or canvas is None:
            return
        if dock.viewport.live_mm_playback_enabled:
            return
        if canvas.geometry3d_is_stale and self._compchem_preview_coordset is None:
            dock.clear_scene()
            dock.set_status("La topología 2D cambió; regenere la geometría 3D.")
            return
        if coordset is None:
            dock.clear_scene()
            return
        try:
            scene = scene_molecule_from_graph(canvas.model, coordset)
        except Exception as exc:
            dock.clear_scene()
            diagnostics = {
                "error_code": "scene_failed",
                "stage": "scene_construction",
                "detail": str(exc),
                "graph": {
                    "atom_count": len(canvas.model.atoms),
                    "bond_count": len(canvas.model.bonds),
                },
                "document": {
                    "revision": canvas.document_revision,
                    "snapshot_current": not canvas.geometry3d_is_stale,
                },
            }
            status = f"scene_failed: no se pudo preparar la escena 3D ({exc})"
            diagnostic_tooltip = self._format_compchem_diagnostic_tooltip(
                diagnostics
            )
            dock.set_status(status)
            dock.status_label.setToolTip(diagnostic_tooltip)
            compchem_dock = getattr(self, "compchem_dock", None)
            if compchem_dock is not None:
                compchem_dock.set_status(status)
                compchem_dock.status_label.setToolTip(diagnostic_tooltip)
            return
        dock.set_scene(
            scene,
            preserve_interaction=self._compchem_preview_coordset is not None,
        )
        if not scene.atoms:
            dock.set_status("El conformero no contiene coordenadas visibles.")

    def _on_active_canvas_geometry3d_changed(
        self, coordset: object, _revision: int
    ) -> None:
        """Sincroniza la geometría guardada del documento activo con el visor."""
        canvas = self.canvas
        self._compchem_coordset = coordset
        self._compchem_preview_coordset = None
        if coordset is None:
            canvas.geometry3d_graph_signature = None
            canvas.geometry3d_is_stale = False
        elif isinstance(coordset, CoordinateSet3D):
            position_ids = set(coordset.normalized_positions())
            canvas.geometry3d_graph_signature = self._geometry3d_graph_signature(
                canvas.model, position_ids
            )
            canvas.geometry3d_is_stale = not self._geometry3d_position_ids_compatible(
                canvas.model, coordset
            )
        else:
            return
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.set_has_coordinates(
                coordset is not None and not canvas.geometry3d_is_stale
            )
            if canvas.geometry3d_is_stale:
                dock.set_status("La topología 2D cambió; regenere la geometría 3D.")
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None and viewport.isVisible():
            self._refresh_viewport3d_scene()

    def _restore_compchem_state_for_canvas(self, canvas: ChemusonCanvas) -> None:
        """Restaura la geometría 3D propiedad del documento de la pestaña."""
        self._compchem_preview_coordset = None
        self._compchem_coordset = getattr(canvas, "coordinate_set_3d", None)
        compatible = self._geometry3d_is_compatible(canvas, self._compchem_coordset)
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.clear_frames()
            dock.set_busy(False)
            dock.set_has_coordinates(self._compchem_coordset is not None and compatible)
            dock.set_status(
                "Geometría 3D del documento lista."
                if self._compchem_coordset is not None and compatible
                else "La geometría 3D está desactualizada; regenérela."
                if self._compchem_coordset is not None
                else "Sin conformero 3D"
            )
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            if self._compchem_coordset is None or not compatible:
                viewport.clear_scene()
                viewport.set_status(
                    "La topología 2D cambió; actualizando geometría 3D…"
                    if self._compchem_coordset is not None
                    else "Sin geometría 3D para este documento."
                )
                if viewport.isVisible() and getattr(canvas.model, "atoms", None):
                    self._schedule_geometry3d_sync()
            elif viewport.isVisible():
                self._geometry3d_sync_timer.stop()
                self._refresh_viewport3d_scene()

    @staticmethod
    def _geometry3d_graph_signature(graph, atom_ids=None) -> tuple:
        """Firma química/topológica del grafo, sin coordenadas ni estilo 2D."""
        available = set(getattr(graph, "atoms", {}))
        included = available if atom_ids is None else available.intersection(atom_ids)
        atom_fields = (
            "element", "charge", "isotope", "radical_electrons", "oxidation_state",
            "stereo_cip", "stereo_axial", "stereo_helical", "stereo_si_re",
            "explicit_h", "group_h_cap", "mapping", "is_query",
            "no_implicit", "r_group_substituents",
            "is_coordination_center",
        )
        atoms = tuple(
            (
                int(atom_id),
                tuple(
                    tuple(getattr(atom, field))
                    if field == "r_group_substituents"
                    else getattr(atom, field, None)
                    for field in atom_fields
                ),
            )
            for atom_id, atom in sorted(graph.atoms.items())
            if atom_id in included
        )
        bond_fields = (
            "order", "stereo", "stereo_ez", "stereo_axial", "stereo_endo_exo",
            "stereo_helical", "is_aromatic", "is_query", "donor_atom_id",
            "interaction_kind",
        )
        bonds = tuple(
            sorted(
                (
                    min(int(bond.a1_id), int(bond.a2_id)),
                    max(int(bond.a1_id), int(bond.a2_id)),
                    tuple(getattr(bond, field, None) for field in bond_fields),
                )
                for bond in graph.bonds.values()
                if bond.a1_id in included and bond.a2_id in included
            )
        )
        return atoms, bonds

    @staticmethod
    def _geometry3d_position_ids_compatible(graph, coordset) -> bool:
        """Accept source atoms plus only explicitly declared calculation expansions."""
        position_ids = set(coordset.normalized_positions())
        graph_ids = set(getattr(graph, "atoms", {}))
        if not graph_ids.issubset(position_ids):
            return False
        extra_ids = position_ids - graph_ids

        metadata = getattr(coordset, "metadata", {})
        if not isinstance(metadata, Mapping):
            return not extra_ids
        if "template_normalization" in metadata and not isinstance(
            metadata["template_normalization"], Mapping
        ):
            return False

        normalization = metadata.get("template_normalization", {})
        has_declared_ids = isinstance(normalization, Mapping) and "expanded_atom_ids" in normalization
        declared_ids: set[int] = set()
        if has_declared_ids:
            raw_ids = normalization["expanded_atom_ids"]
            if not isinstance(raw_ids, (list, tuple, set, frozenset)):
                return False
            if any(type(atom_id) is not int for atom_id in raw_ids):
                return False
            declared_ids = set(raw_ids)
            if len(declared_ids) != len(raw_ids) or declared_ids & graph_ids:
                return False

        generated_ids: set[int] = set()
        has_generated_atoms = "generated_atoms" in metadata
        if has_generated_atoms:
            generated_atoms = metadata["generated_atoms"]
            if not isinstance(generated_atoms, list):
                return False
            for atom in generated_atoms:
                if not isinstance(atom, Mapping):
                    return False
                if str(atom.get("element", "")) == "H":
                    continue
                raw_id = str(atom.get("id", ""))
                if not raw_id.startswith("calc:"):
                    continue
                suffix = raw_id.split(":", 1)[1]
                if not suffix.isdecimal():
                    return False
                generated_id = int(suffix)
                if generated_id in generated_ids or generated_id in graph_ids:
                    return False
                generated_ids.add(generated_id)

        if has_declared_ids and has_generated_atoms and declared_ids != generated_ids:
            return False
        allowed_ids = declared_ids if has_declared_ids else generated_ids
        if not allowed_ids:
            return not extra_ids
        return extra_ids == allowed_ids

    def _geometry3d_is_compatible(self, canvas, coordset) -> bool:
        if coordset is None:
            canvas.geometry3d_graph_signature = None
            canvas.geometry3d_is_stale = False
            return False
        position_ids = set(coordset.normalized_positions())
        signature = self._geometry3d_graph_signature(canvas.model, position_ids)
        stored = getattr(canvas, "geometry3d_graph_signature", None)
        if stored is None:
            canvas.geometry3d_graph_signature = signature
            stored = signature
        compatible = (
            self._geometry3d_position_ids_compatible(canvas.model, coordset)
            and stored == signature
        )
        canvas.geometry3d_is_stale = not compatible
        return compatible

    def _cancel_compchem_jobs_for_canvas_switch(self) -> None:
        """Cancela trabajos ligados a la pestaña que dejará de estar activa."""
        controller = getattr(self, "_compchem3d_controller", None)
        if controller is not None:
            for job_id in list(getattr(self, "_compchem_job_backends", {})):
                controller.cancel_job(job_id)
        self._latest_compchem_job_id = 0
        self._compchem_preview_coordset = None
        self._live_mm_pending = False
        self._live_mm_pending_result = None
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            viewport.viewport.cancel_live_mm_playback()
        timer = getattr(self, "_live_mm_timer", None)
        if timer is not None:
            timer.stop()
        geometry_timer = getattr(self, "_geometry3d_sync_timer", None)
        if geometry_timer is not None:
            geometry_timer.stop()

    def _compchem_job_snapshot_matches(self, job_id: int) -> bool:
        snapshot = getattr(self, "_compchem_job_snapshots", {}).get(int(job_id))
        canvas = getattr(self, "canvas", None)
        return bool(
            snapshot is not None
            and canvas is not None
            and int(job_id) == int(getattr(self, "_latest_compchem_job_id", 0))
            and self._compchem_snapshot_matches_current(snapshot, canvas)
        )

    def _cancel_obsolete_compchem_jobs(self) -> None:
        """Cancela trabajos ligados a otra identidad química/documental."""
        controller = getattr(self, "_compchem3d_controller", None)
        canvas = getattr(self, "canvas", None)
        if controller is None or canvas is None:
            return
        pending_result = self._live_mm_pending_result
        if (
            isinstance(pending_result, tuple)
            and len(pending_result) == 5
            and not self._compchem_snapshot_matches_current(pending_result[3], canvas)
        ):
            self._cancel_live_mm_presentation(
                preserve_latest_snapshot=False,
                status_message="Live MM cancelado por edición del documento.",
            )
        for job_id, snapshot in list(
            getattr(self, "_compchem_job_snapshots", {}).items()
        ):
            if self._compchem_snapshot_matches_current(snapshot, canvas):
                continue
            controller.cancel_job(job_id)
            if int(job_id) == int(self._latest_compchem_job_id):
                self._latest_compchem_job_id = 0
                self._compchem_preview_coordset = None
                self._compchem_coordset = canvas.coordinate_set_3d
                dock = getattr(self, "compchem_dock", None)
                if dock is not None:
                    dock.set_busy(False)
                    dock.set_has_coordinates(
                        self._compchem_coordset is not None
                        and not canvas.geometry3d_is_stale
                    )
                    dock.set_status("Trabajo 3D cancelado por un cambio del documento.")
                viewport = getattr(self, "viewport3d_dock", None)
                if viewport is not None and viewport.isVisible():
                    viewport.clear_scene()

    def _reconcile_geometry3d_for_active_document(self) -> None:
        """Mantiene visible solo la geometría que coincide con la química actual."""
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            return
        coordset = canvas.coordinate_set_3d
        compatible = self._geometry3d_is_compatible(canvas, coordset)
        self._compchem_coordset = coordset
        if coordset is None:
            self._compchem_preview_coordset = None
        elif not compatible:
            self._live_mm_pending = False
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.set_has_coordinates(coordset is not None and compatible)
            if coordset is not None and not compatible:
                dock.set_status("La topología 2D cambió; actualizando geometría 3D…")
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is None:
            return
        if not getattr(canvas.model, "atoms", None):
            self._geometry3d_sync_timer.stop()
            viewport.clear_scene()
            viewport.set_status("No hay estructura para mostrar.")
            return
        if not compatible:
            viewport.clear_scene()
            if viewport.isVisible():
                self._schedule_geometry3d_sync()
            else:
                viewport.set_status(
                    "La topología 2D cambió; regenere la geometría 3D al abrir el visor."
                    if coordset is not None
                    else "Sin geometría 3D para este documento."
                )
        elif viewport.isVisible():
            self._geometry3d_sync_timer.stop()
            self._refresh_viewport3d_scene()

    def _set_active_canvas(
        self,
        canvas: ChemusonCanvas,
        clear_tool_selection: bool = False,
    ) -> None:
        """Activa un canvas de pestaña y actualiza conexiones/estado de UI."""
        if canvas is None:
            return
        if getattr(self, "canvas", None) is not canvas:
            self._cancel_compchem_jobs_for_canvas_switch()
        if self._active_canvas_connected is not None and self._active_canvas_connected is not canvas:
            self._disconnect_canvas_signals(self._active_canvas_connected)
        self.canvas = canvas
        self._current_file_path = self._tab_manager.file_path_for(canvas)
        if self._active_canvas_connected is not canvas:
            self._connect_canvas_signals(canvas)
            self._active_canvas_connected = canvas

        self.action_undo.setEnabled(self.canvas.undo_stack.canUndo())
        self.action_redo.setEnabled(self.canvas.undo_stack.canRedo())
        self._sync_clipboard_actions()
        self._sync_semantic_diagram_actions()
        self._sync_view_actions_from_canvas()
        self._sync_numbering_actions()
        self._sync_fragment_pivot_actions()
        self._sync_label_menu_state()
        if hasattr(self, "appearance_dock"):
            cap_mode = (
                "round"
                if self.canvas.drawing_style.cap_style == Qt.PenCapStyle.RoundCap
                else "flat"
            )
            self.appearance_dock.set_bond_caps(cap_mode)
        self._update_total_charge_indicator()
        self._update_iupac_name_indicator()
        self._schedule_chemical_properties_update()
        self._restore_compchem_state_for_canvas(canvas)
        self.text_toolbar.set_opacity_percent(self.canvas.current_opacity_percent())
        if clear_tool_selection:
            self._clear_active_tool_selection()
        else:
            self._update_status(self.canvas.state.active_tool)
        if hasattr(self, "inspector_dock"):
            self.inspector_dock.update_selection(0, 0, 0, {})

    def _clear_active_tool_selection(self) -> None:
        """Limpia herramienta activa al cambiar de pestaña."""
        self._current_tool_id = "tool_none"
        self.toolbar.clear_tool_selection()
        self.canvas.set_current_tool(self._current_tool_id)
        self._update_status(self._current_tool_id)
        tool_rail = getattr(self, "tool_rail", None)
        if tool_rail is not None:
            tool_rail.clear_active()

    def _on_active_undo_index_changed(self, _index: int) -> None:
        """Actualiza widgets dependientes del estado del undo activo."""
        self._cancel_obsolete_compchem_jobs()
        self._reconcile_geometry3d_for_active_document()
        self._update_total_charge_indicator()
        self._update_iupac_name_indicator()
        self._schedule_chemical_properties_update()
        self._sync_fragment_pivot_actions()
        self._update_tab_title(self.canvas)
        self.text_toolbar.set_opacity_percent(self.canvas.current_opacity_percent())

    def _update_iupac_name_indicator(self) -> None:
        """Refresca el indicador de nombre IUPAC en la barra de estado."""
        if not hasattr(self, "_iupac_name_label"):
            return
        try:
            name = self.canvas.current_iupac_name()
        except Exception:
            name = "N/D"
        self._iupac_name_label.setText(f"Nombre IUPAC: {name or 'N/D'}")

    def _schedule_chemical_properties_update(self) -> None:
        """Programa recálculo ligero del dock de propiedades químicas."""
        if self._shutdown_started:
            return
        timer = getattr(self, "_properties_update_timer", None)
        if timer is None:
            return
        timer.start()

    def _refresh_chemical_properties_dock(self) -> None:
        """Refresca propiedades calculadas del documento activo."""
        if self._shutdown_started:
            return
        dock = getattr(self, "chemical_properties_dock", None)
        if dock is None:
            return
        rows, descriptor_graph = self._chemical_properties_rows()
        dock.update_properties(rows)
        if descriptor_graph is not None:
            pending_rows = rows + [("Descriptores RDKit", "calculando...")]
            dock.update_properties(pending_rows)
            self._start_descriptor_job(descriptor_graph, rows)
        self._refresh_spectroscopy_dock(descriptor_graph)

    def _refresh_spectroscopy_dock(self, graph) -> None:
        """Actualiza la vista dedicada de espectros estimados."""
        dock = getattr(self, "spectroscopy_dock", None)
        if dock is None:
            return
        if graph is None:
            dock.update_prediction(None)
            return
        try:
            from chemuson.spectroscopy import predict_spectra

            dock.update_prediction(predict_spectra(graph))
        except Exception:
            dock.update_prediction(None)

    def _refresh_validation_dock(self, issues: dict[int, object] | None = None) -> None:
        """Sincroniza el dock de validación con el documento activo."""
        dock = getattr(self, "validation_dock", None)
        if dock is None:
            return
        if issues is None:
            try:
                issues = self.canvas.current_validation_issues()
            except Exception:
                issues = {}
        issues = {
            atom_id: self._validation_controller.with_available_actions(self.canvas, issue)
            for atom_id, issue in dict(issues or {}).items()
        }
        try:
            self.canvas._validation_issues = dict(issues)
        except Exception:
            pass
        dock.set_issues(dict(issues or {}))

    def _select_validation_issue_from_dock(self, atom_id: int) -> None:
        """Selecciona en el canvas el átomo elegido desde el dock de validación."""
        issues = self.canvas.current_validation_issues()
        issue = issues.get(int(atom_id))
        self._select_validation_atom(int(atom_id), issue)

    def _select_validation_atom(self, atom_id: int, issue: object | None = None) -> None:
        """Selecciona y centra un átomo con diagnóstico de validación."""
        canvas = getattr(self, "canvas", None)
        if canvas is None or int(atom_id) not in getattr(canvas.model, "atoms", {}):
            return
        item = canvas.atom_items.get(int(atom_id))
        if item is None:
            return
        canvas.scene.clearSelection()
        item.setSelected(True)
        canvas.centerOn(item.scenePos())
        canvas._sync_selection_from_scene()
        if issue is not None:
            message = getattr(issue, "message", f"Error de valencia en átomo {atom_id}")
            self.statusBar().showMessage(str(message), 9000)

    def _on_validation_correction_requested(self, atom_id: int, action_id: str) -> None:
        """Aplica una corrección segura de validación y refresca UI."""
        result = self._validation_controller.apply_correction(self.canvas, int(atom_id), str(action_id))
        if result.applied:
            self._refresh_validation_dock()
            self.statusBar().showMessage(result.message or "Corrección aplicada.", 7000)
            self._schedule_chemical_properties_update()
            return
        self.statusBar().showMessage(result.message or "No se aplicó corrección.", 7000)

    def _select_atom_from_spectrum(self, atom_id: int) -> None:
        """Selecciona en el canvas el átomo asignado al pico espectral."""
        canvas = getattr(self, "canvas", None)
        if canvas is None or int(atom_id) not in getattr(canvas.model, "atoms", {}):
            return
        item = canvas.atom_items.get(int(atom_id))
        if item is None:
            return
        canvas.scene.clearSelection()
        item.setSelected(True)
        canvas._sync_selection_from_scene()
        canvas.ensureVisible(item)

    def _chemical_properties_rows(self) -> tuple[list[tuple[str, str]], object | None]:
        """Calcula propiedades químicas rápidas sin bloquear con RDKit."""
        canvas = getattr(self, "canvas", None)
        if canvas is None or not getattr(canvas.model, "atoms", None):
            return [], None
        graph = canvas.model
        try:
            from chemuson.chemio.rdkit_io import expand_abbreviations_for_calculation

            calculation_graph = expand_abbreviations_for_calculation(graph)
            counts = canvas._analysis_atom_counts(calculation_graph)
            formula = canvas._analysis_formula(counts)
            exact_mass = canvas._analysis_exact_mass(counts)
            molecular_weight = canvas._analysis_molecular_weight(counts)
            issues = calculation_graph.validate_detailed()
        except Exception:
            return [("Estado", "N/D")], None

        rows = [
            ("Fórmula", formula or "N/D"),
            (
                "Masa exacta",
                f"{exact_mass:.4f}" if exact_mass is not None else "N/D",
            ),
            (
                "Peso molecular",
                f"{molecular_weight:.4f}" if molecular_weight is not None else "N/D",
            ),
            ("Carga total", str(graph.total_formal_charge())),
            ("Átomos", str(len(graph.atoms))),
            ("Enlaces", str(len(graph.bonds))),
            ("Issues de valencia", str(len(issues))),
        ]
        elemental_line = canvas._analysis_elemental_line(counts, molecular_weight)
        if elemental_line:
            rows.append(("Análisis elemental", elemental_line.replace("Elemental Analysis: ", "")))
        try:
            from chemuson.spectroscopy import predict_spectra

            spectra = predict_spectra(calculation_graph)
            rows.extend(self._spectral_prediction_rows(spectra))
        except Exception:
            pass
        return rows, calculation_graph

    @staticmethod
    def _spectral_prediction_rows(spectra) -> list[tuple[str, str]]:
        """Formatea predicción espectral heurística para el dock químico."""
        rows: list[tuple[str, str]] = []
        proton = getattr(spectra, "proton_nmr", []) or []
        carbon = getattr(spectra, "carbon_nmr", []) or []
        mass = getattr(spectra, "mass_spectrum", []) or []
        if proton:
            preview = ", ".join(
                f"{peak.shift_ppm:.2f} ({peak.hydrogens}H)"
                for peak in proton[:4]
            )
            if len(proton) > 4:
                preview += f", +{len(proton) - 4}"
            rows.append(("^1H NMR est.", preview))
        if carbon:
            shifts = [float(peak.shift_ppm) for peak in carbon]
            rows.append(("^13C NMR est.", f"{len(carbon)} señales; {min(shifts):.1f}-{max(shifts):.1f} ppm"))
        if mass:
            rows.append(("MS est.", ", ".join(f"{peak.label} {peak.mz:.4f}" for peak in mass[:2])))
        return rows

    def _start_descriptor_job(self, graph, base_rows: list[tuple[str, str]]) -> None:
        """Inicia cálculo asíncrono de descriptores RDKit para el dock."""
        if self._shutdown_started:
            return
        job_id = int(getattr(self, "_next_descriptor_job_id", 1))
        self._next_descriptor_job_id = job_id + 1
        self._latest_descriptor_job_id = job_id
        thread = QThread(self)
        worker = _DescriptorWorker(job_id, graph)
        worker.moveToThread(thread)
        retain_until_stopped(thread, self)
        thread.started.connect(worker.run)
        worker.finished.connect(self._on_descriptor_job_finished)
        worker.finished.connect(thread.quit)
        worker.finished.connect(worker.deleteLater)
        thread.finished.connect(thread.deleteLater)
        self._descriptor_jobs[job_id] = (thread, worker, list(base_rows))
        thread.start()

    @staticmethod
    def _format_descriptor_worker_error(error: str) -> str:
        """Map worker failure categories without conflating them with missing RDKit."""
        code, separator, detail = str(error or "worker_error").partition(":")
        code = code.strip()
        detail = detail.strip() if separator else ""
        if code == "rdkit_unavailable":
            message = "RDKit no disponible"
        elif code == "rdkit_extension_import_failed":
            message = "RDKit está presente, pero falló la carga de una extensión nativa"
        elif code == "rdkit_extension_not_packaged":
            message = "El paquete no contiene todas las extensiones nativas de RDKit"
        elif code == "timeout":
            message = "El worker aislado de RDKit superó el tiempo límite"
        elif code in {"invalid_worker_json", "invalid_worker_payload", "worker_no_response"}:
            message = "El worker aislado de RDKit devolvió una respuesta inválida"
        elif code.startswith("worker_start_failed") or code.startswith("worker_bootstrap_failed"):
            message = "No se pudo iniciar el worker aislado de RDKit"
        elif code.startswith("worker_exit_code") or code.startswith("worker_exit_signal"):
            message = "El proceso aislado de RDKit terminó inesperadamente"
        elif code in {"descriptors_failed", "invalid_descriptors", "invalid_graph", "invalid_graph_payload"}:
            message = "RDKit no pudo calcular descriptores para esta estructura"
        else:
            message = "Falló el cálculo aislado de descriptores RDKit"
        suffix = detail or code
        return f"{message}; resultado parcial ({suffix})"

    def _on_descriptor_job_finished(self, job_id: int, descriptors: dict, error: str) -> None:
        """Actualiza el dock cuando termina el worker de descriptores."""
        job = getattr(self, "_descriptor_jobs", {}).pop(int(job_id), None)
        if self._shutdown_started:
            return
        if job is None or int(job_id) != int(getattr(self, "_latest_descriptor_job_id", 0)):
            return
        _thread, _worker, base_rows = job
        dock = getattr(self, "chemical_properties_dock", None)
        if dock is None:
            return
        rows = list(base_rows)
        if error:
            rows.append(("Descriptores RDKit", self._format_descriptor_worker_error(error)))
            dock.update_properties(rows)
            return
        rows.extend(self._descriptor_rows(descriptors))
        dock.update_properties(rows)

    @staticmethod
    def _descriptor_rows(descriptors: dict) -> list[tuple[str, str]]:
        """Formatea descriptores RDKit para el dock."""
        if not descriptors:
            return [("Descriptores RDKit", "N/D")]
        return [
            ("logP", f"{float(descriptors.get('logp', 0.0)):.2f}"),
            ("TPSA", f"{float(descriptors.get('tpsa', 0.0)):.2f}"),
            ("HBD", str(int(descriptors.get("hbd", 0) or 0))),
            ("HBA", str(int(descriptors.get("hba", 0) or 0))),
            ("Enlaces rotables", str(int(descriptors.get("rotatable_bonds", 0) or 0))),
            ("Átomos pesados", str(int(descriptors.get("heavy_atoms", 0) or 0))),
            ("Alertas Lipinski", str(int(descriptors.get("lipinski_violations", 0) or 0))),
        ]

    def _reset_compchem_state(self, message: str = "Sin conformero 3D") -> None:
        """Descarta coordenadas 3D asociadas al documento activo."""
        self._compchem_coordset = None
        self._compchem_preview_coordset = None
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.clear_frames()
            dock.set_status(message)
            dock.set_busy(False)
            dock.set_has_coordinates(False)
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            viewport.clear_scene()
            viewport.set_status(message)

    def _compchem_settings(self) -> OptimizationSettings:
        dock = self.compchem_dock
        try:
            forcefield = ForceField(dock.selected_forcefield())
        except Exception:
            forcefield = ForceField.UFF
        return OptimizationSettings(
            forcefield=forcefield,
            max_iters=200,
            steps_per_update=25,
            timeout_s=20.0,
        )

    def _start_compchem_job(
        self,
        operation: str,
        *,
        backend: str | None = None,
        force: bool = False,
        fixed_atom_ids: tuple[int, ...] = (),
        settings: OptimizationSettings | None = None,
    ) -> None:
        if self._shutdown_started:
            return
        sync_timer = getattr(self, "_geometry3d_sync_timer", None)
        if sync_timer is not None:
            sync_timer.stop()
        canvas = getattr(self, "canvas", None)
        dock = getattr(self, "compchem_dock", None)
        if canvas is None or dock is None:
            return
        if not getattr(canvas.model, "atoms", None):
            dock.set_status("No hay estructura para calcular.")
            dock.set_has_coordinates(False)
            return
        if operation == "optimize" and canvas.geometry3d_is_stale:
            dock.set_status("La topología cambió; regenere la geometría antes de optimizar.")
            return
        selected_backend = backend or dock.selected_backend()
        settings = settings or self._compchem_settings()
        graph_copy = copy.deepcopy(canvas.model)
        coordset = self._compchem_preview_coordset
        if coordset is None:
            coordset = canvas.coordinate_set_3d
        if operation == "generate" and canvas.geometry3d_is_stale:
            coordset = None
        spec = CompChemJobSpec(
            operation=operation,
            backend=selected_backend,
            settings=settings,
            force=force,
            fixed_atom_ids=fixed_atom_ids,
        )
        dock.clear_frames()
        dock.set_busy(True)
        dock.set_retry_available(False)
        status = (
            f"{'Generando conformero' if operation == 'generate' else 'Optimizando'} "
            f"({selected_backend}, {settings.forcefield.value})..."
        )
        dock.set_status(status)
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            viewport.viewport.cancel_live_mm_playback()
            if operation == "optimize" and coordset is not None and viewport.isVisible():
                viewport.viewport.begin_live_mm_playback(coordset)
        self._live_mm_pending_result = None
        self._live_mm_energy_job_id = 0
        self._live_mm_previous_energy = None
        if viewport is not None:
            viewport.set_status(status)
        controller = getattr(self, "_compchem3d_controller", None)
        if controller is not None:
            for active_job_id in controller.active_jobs():
                controller.cancel_job(active_job_id)
        job_id = controller.start_job(graph_copy, spec, coordset) if controller is not None else None
        if job_id is None:
            dock.set_busy(False)
            dock.set_status("No se pudo iniciar el trabajo 3D.")
            if viewport is not None:
                viewport.viewport.cancel_live_mm_playback(restore=coordset)
            return
        self._latest_compchem_job_id = job_id
        if operation == "optimize":
            self._live_mm_energy_job_id = int(job_id)
            self._live_mm_previous_energy = None
        self._compchem_job_backends[job_id] = selected_backend
        self._compchem_job_operations[job_id] = operation
        self._compchem_job_snapshots[job_id] = self._current_compchem_snapshot(canvas)

    def _on_compchem_generate(self) -> None:
        self._start_compchem_job("generate", backend="rdkit", force=False)

    def _on_compchem_optimize(self) -> None:
        self._start_compchem_job("optimize")

    def _cancel_live_mm_presentation(
        self,
        *,
        preserve_latest_snapshot: bool = False,
        status_message: str = "Live MM cancelado por cambio geométrico.",
    ) -> None:
        timer = getattr(self, "_live_mm_timer", None)
        timer_was_active = bool(timer is not None and timer.isActive())
        pending_final = self._live_mm_pending_result is not None
        if timer is not None:
            timer.stop()
        self._live_mm_pending = False
        self._live_mm_previous_energy = None
        self._live_mm_energy_job_id = 0
        self._live_mm_pending_result = None
        job_id = int(getattr(self, "_latest_compchem_job_id", 0) or 0)
        operations = getattr(self, "_compchem_job_operations", {})
        active_job = isinstance(operations, Mapping) and job_id in operations
        controller = getattr(self, "_compchem3d_controller", None)
        viewport = getattr(self, "viewport3d_dock", None)
        playback_active = bool(
            viewport is not None and viewport.viewport.live_mm_playback_enabled
        )
        if not (active_job or playback_active or pending_final or timer_was_active):
            if viewport is not None and viewport.viewport.live_mm_telemetry is not None:
                viewport.viewport.set_live_mm_telemetry(None)
            return
        if active_job:
            if controller is not None:
                controller.cancel_job(job_id)
            self._latest_compchem_job_id = 0
            dock = getattr(self, "compchem_dock", None)
            if dock is not None:
                dock.set_busy(False)
                dock.set_status(status_message)
        elif pending_final:
            self._latest_compchem_job_id = 0
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            return
        latest_snapshot = self._compchem_preview_coordset or canvas.coordinate_set_3d
        restore = latest_snapshot if preserve_latest_snapshot else canvas.coordinate_set_3d
        self._compchem_coordset = canvas.coordinate_set_3d
        self._compchem_preview_coordset = latest_snapshot if preserve_latest_snapshot else None
        if viewport is not None:
            viewport.viewport.cancel_live_mm_playback(restore=restore)
            if viewport.isVisible() and status_message:
                viewport.set_status(status_message)

    def _on_viewport_geometry_edit_started(self) -> None:
        self._viewport_geometry_gesture_active = True
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)

    def _on_live_mm_playback_drained(self) -> None:
        pending = self._live_mm_pending_result
        self._live_mm_pending_result = None
        if not isinstance(pending, tuple) or len(pending) != 5:
            return
        job_id, result, backend, snapshot, coordinates = pending
        if self._shutdown_started or int(job_id) != int(self._latest_compchem_job_id):
            return
        if not self._compchem_snapshot_matches_current(snapshot, self.canvas):
            self._cancel_live_mm_presentation(
                preserve_latest_snapshot=False,
                status_message="Live MM cancelado: cambió el documento antes de publicar el resultado.",
            )
            return
        self._publish_compchem_coordinates(coordinates, result, backend, "optimize")

    def _on_live_mm_toggled(self, enabled: bool) -> None:
        if self._shutdown_started:
            return
        timer = getattr(self, "_live_mm_timer", None)
        if timer is not None:
            timer.stop()
        if enabled:
            if self.canvas.geometry3d_is_stale:
                self.viewport3d_dock.set_status(
                    "La topología 2D cambió; regenere la geometría antes de usar Live MM."
                )
                return
            coordset = self._compchem_preview_coordset or self.canvas.coordinate_set_3d
            if coordset is None:
                self.viewport3d_dock.set_status("Genere o construya primero una geometría 3D.")
                return
            self._live_mm_fixed_atom_ids = ()
            timer.start(100)
            return
        self._cancel_live_mm_presentation(
            preserve_latest_snapshot=False,
            status_message="Live MM detenido.",
        )

    def _start_live_mm_job(self) -> None:
        dock = getattr(self, "viewport3d_dock", None)
        if (
            self._shutdown_started
            or dock is None
            or not dock.live_mm_checkbox.isChecked()
            or self.canvas.geometry3d_is_stale
            or (self._compchem_preview_coordset is None and self.canvas.coordinate_set_3d is None)
        ):
            return
        try:
            forcefield = ForceField(dock.selected_live_forcefield())
        except ValueError:
            dock.set_status("Campo de fuerza Live MM no reconocido.")
            return
        settings = OptimizationSettings(
            forcefield=forcefield,
            max_iters=240,
            steps_per_update=8,
            timeout_s=20.0,
        )
        controller = getattr(self, "_compchem3d_controller", None)
        if controller is None:
            return
        active_job_ids = controller.active_jobs()
        if active_job_ids:
            self._live_mm_pending = True
            self._latest_compchem_job_id = 0
            for job_id in active_job_ids:
                controller.cancel_job(job_id)
            return
        self._live_mm_pending = False
        self._start_compchem_job(
            "optimize",
            backend="rdkit",
            fixed_atom_ids=tuple(self._live_mm_fixed_atom_ids),
            settings=settings,
        )

    def _start_pending_live_mm_if_ready(self) -> None:
        if not self._live_mm_pending:
            return
        controller = getattr(self, "_compchem3d_controller", None)
        if controller is not None and controller.active_jobs():
            return
        self._live_mm_pending = False
        if (
            not self._shutdown_started
            and self.viewport3d_dock.live_mm_checkbox.isChecked()
            and not self.canvas.geometry3d_is_stale
        ):
            self._start_live_mm_job()

    def _on_geometry_handle_started(self, operation: str, atom_ids: object) -> None:
        canvas = getattr(self, "canvas", None)
        if canvas is None or canvas.geometry3d_is_stale:
            self._clear_geometry_handle_state()
            self.viewport3d_dock.set_status("La geometría 3D no está disponible para editar.")
            return
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        coordinates = self._compchem_preview_coordset or canvas.coordinate_set_3d
        if not isinstance(coordinates, CoordinateSet3D):
            self._clear_geometry_handle_state()
            self.viewport3d_dock.set_status("No hay coordenadas 3D editables.")
            return
        try:
            if not isinstance(atom_ids, (tuple, list)):
                raise ValueError("La selección de átomos no es válida.")
            ids = tuple(int(atom_id) for atom_id in atom_ids)
            expected = {"bond_length": 2, "bond_angle": 3, "dihedral": 4}[operation]
            if len(ids) != expected or any(atom_id not in canvas.model.atoms for atom_id in ids):
                raise ValueError("La selección geométrica no coincide con el parámetro elegido.")
            positions = coordinates.normalized_positions()
            if any(atom_id not in positions for atom_id in ids):
                raise ValueError("Faltan coordenadas para los átomos seleccionados.")
        except (KeyError, TypeError, ValueError) as exc:
            self._clear_geometry_handle_state()
            self.viewport3d_dock.set_status(f"Handle geométrico no disponible: {exc}")
            return
        self._geometry_handle_base_canvas = canvas
        self._geometry_handle_base_coordset = coordinates
        self._geometry_handle_operation = operation

    def _on_geometry_handle_preview_requested(
        self,
        operation: str,
        atom_ids: object,
        target_value: float,
    ) -> None:
        from chemuson.geometry3d import editing

        canvas = getattr(self, "canvas", None)
        base_canvas = getattr(self, "_geometry_handle_base_canvas", None)
        original = getattr(self, "_geometry_handle_base_coordset", None)
        if canvas is None or base_canvas is not canvas or not isinstance(original, CoordinateSet3D):
            self.viewport3d_dock.set_status("El documento cambió durante el gesto; edición cancelada.")
            return
        if canvas.geometry3d_is_stale:
            self.viewport3d_dock.set_status("La geometría 3D quedó desactualizada durante el gesto.")
            return
        try:
            if not isinstance(atom_ids, (tuple, list)):
                raise ValueError("La selección de átomos no es válida.")
            ids = tuple(int(atom_id) for atom_id in atom_ids)
            if operation != self._geometry_handle_operation:
                raise ValueError("El parámetro geométrico cambió durante el gesto.")
            if operation == "bond_length" and len(ids) == 2:
                bond = canvas.model.find_bond_between(ids[0], ids[1])
                if bond is None:
                    raise ValueError("Los átomos no comparten un enlace estructural.")
                updated = editing.set_bond_length(
                    canvas.model,
                    original,
                    bond.id,
                    float(target_value),
                    moving_endpoint_id=ids[1],
                )
                measurement = editing.distance(updated, *ids)
                label = f"Longitud: {measurement:.2f} Å"
            elif operation == "bond_angle" and len(ids) == 3:
                updated = editing.set_bond_angle(
                    canvas.model,
                    original,
                    ids,
                    float(target_value),
                    moving_terminal_id=ids[2],
                )
                measurement = editing.angle_degrees(updated, *ids)
                label = f"Ángulo: {measurement:.1f}°"
            elif operation == "dihedral" and len(ids) == 4:
                updated = editing.set_dihedral(
                    canvas.model,
                    original,
                    ids,
                    float(target_value),
                    moving_endpoint_id=ids[2],
                )
                measurement = editing.dihedral_degrees(updated, *ids)
                label = f"Dihedro: {measurement:.1f}°"
            else:
                raise ValueError("Seleccione 2, 3 o 4 átomos según la magnitud.")
            self._compchem_preview_coordset = CoordinateSet3D(
                positions=updated.normalized_positions(),
                source="manual",
                method=f"interactive-geometry:{operation}",
                energy=updated.energy,
                metadata=updated.metadata,
            )
        except (TypeError, ValueError, KeyError, OverflowError) as exc:
            detail = str(exc)
            if detail == "bond_not_bridge":
                message = "Handle rechazado: el enlace pivote forma parte de un ciclo cerrado."
            elif detail.startswith("undefined_"):
                message = f"Handle rechazado: geometría degenerada ({detail})."
            else:
                message = f"Handle geométrico no aplicado: {detail}"
            self.viewport3d_dock.set_status(message)
            return
        self._live_mm_fixed_atom_ids = ()
        self._refresh_viewport3d_scene()
        self.viewport3d_dock.set_status(label)

    def _clear_geometry_handle_state(self) -> None:
        self._geometry_handle_base_canvas = None
        self._geometry_handle_base_coordset = None
        self._geometry_handle_operation = None

    def _on_viewport_geometry_preview(
        self,
        _before: object,
        positions: object,
        selected_atom_ids: object,
    ) -> None:
        if self.canvas.geometry3d_is_stale or not isinstance(positions, Mapping):
            return
        previous = self._compchem_preview_coordset or self.canvas.coordinate_set_3d
        try:
            coordinates = CoordinateSet3D(
                positions=positions,
                source="manual",
                method="interactive-3d-edit",
                metadata=translated_generated_hydrogen_metadata(previous, positions),
            )
        except (TypeError, ValueError):
            return
        self._compchem_preview_coordset = coordinates
        self._live_mm_fixed_atom_ids = tuple(sorted(int(atom_id) for atom_id in selected_atom_ids))
        if self.viewport3d_dock.isVisible():
            self._refresh_viewport3d_scene()
        if self.viewport3d_dock.live_mm_checkbox.isChecked() and not self._viewport_geometry_gesture_active:
            controller = getattr(self, "_compchem3d_controller", None)
            active_job_ids = controller.active_jobs() if controller is not None else []
            if active_job_ids:
                if not self._live_mm_pending:
                    self._live_mm_pending = True
                    self._latest_compchem_job_id = 0
                    for job_id in active_job_ids:
                        controller.cancel_job(job_id)
            elif not self._live_mm_timer.isActive():
                self._live_mm_timer.start(80)

    def _on_viewport_geometry_committed(
        self,
        before_positions: object,
        after_positions: object,
        selected_atom_ids: object,
    ) -> None:
        self._viewport_geometry_gesture_active = False
        canvas = self.canvas
        geometry_operation = self._geometry_handle_operation
        if canvas.geometry3d_is_stale or not isinstance(after_positions, Mapping):
            self._clear_geometry_handle_state()
            return
        if after_positions == before_positions:
            self._clear_geometry_handle_state()
            return
        previous = self._compchem_preview_coordset or canvas.coordinate_set_3d
        try:
            coordinates = CoordinateSet3D(
                positions=after_positions,
                source="manual",
                method="interactive-3d-edit",
                metadata=translated_generated_hydrogen_metadata(previous, after_positions),
            )
        except (TypeError, ValueError) as exc:
            self.viewport3d_dock.set_status(f"No se pudo guardar la edición 3D: {exc}")
            return
        from chemuson.gui.commands import SetGeometry3DCommand

        canvas.undo_stack.push(
            SetGeometry3DCommand(
                canvas,
                coordinates,
                text=(
                    {
                        "bond_length": "Ajustar longitud de enlace 3D",
                        "bond_angle": "Ajustar ángulo 3D",
                        "dihedral": "Ajustar dihedro 3D",
                    }.get(geometry_operation or "", "Mover átomo o fragmento 3D")
                ),
            )
        )
        self._clear_geometry_handle_state()
        self._live_mm_fixed_atom_ids = ()
        if self.viewport3d_dock.live_mm_checkbox.isChecked():
            self._live_mm_timer.start(100)

    def _on_viewport_geometry_cancelled(self) -> None:
        self._viewport_geometry_gesture_active = False
        self._cancel_live_mm_presentation(preserve_latest_snapshot=False)
        self._live_mm_timer.stop()
        self._live_mm_pending = False
        job_id = int(getattr(self, "_latest_compchem_job_id", 0) or 0)
        controller = getattr(self, "_compchem3d_controller", None)
        if job_id and self._compchem_job_operations.get(job_id) == "optimize":
            if controller is not None:
                controller.cancel_job(job_id)
            self._latest_compchem_job_id = 0
        self._compchem_preview_coordset = None
        self._compchem_coordset = self.canvas.coordinate_set_3d
        self._clear_geometry_handle_state()
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.set_busy(False)
            dock.set_status("Arrastre 3D cancelado; se restauró la geometría anterior.")
        if self.viewport3d_dock.isVisible():
            self._refresh_viewport3d_scene()

    def _on_viewport_build_cancelled(self) -> None:
        self._viewport_geometry_gesture_active = False
        self._pending_3d_build_anchor_id = None
        self.viewport3d_dock.set_status("Construcción 3D cancelada.")

    def _on_viewport_atom_element_change(self, atom_id: int, element: str) -> None:
        self._viewport_geometry_gesture_active = False
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            return
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        try:
            normalized_element = str(element).strip().capitalize()
            atom = canvas.model.get_atom(atom_id)
            old_element = atom.element
        except (KeyError, TypeError, ValueError):
            self.viewport3d_dock.set_status("El átomo seleccionado ya no existe.")
            return
        if not normalized_element or normalized_element == atom.element:
            self.viewport3d_dock.set_status("Seleccione un elemento diferente.")
            return

        before_graph = copy.deepcopy(canvas.model)
        candidate_graph = copy.deepcopy(canvas.model)
        try:
            candidate_graph.update_atom_element(atom_id, normalized_element)
            before_issues = before_graph.validate_detailed()
            candidate_issues = candidate_graph.validate_detailed()
        except (KeyError, TypeError, ValueError) as exc:
            self.viewport3d_dock.set_status(f"Cambio de elemento inválido: {exc}")
            return
        for issue_atom_id, issue in candidate_issues.items():
            previous = before_issues.get(issue_atom_id)
            if previous is None or issue.observed_valence > previous.observed_valence + 1.0e-6:
                self.viewport3d_dock.set_status(
                    f"El cambio produciría una valencia incompatible: {issue.message}"
                )
                return

        from chemuson.gui.commands import ChangeAtomCommand

        canvas.undo_stack.push(
            ChangeAtomCommand(canvas.model, canvas, atom_id, normalized_element)
        )
        self.viewport3d_dock.set_status(
            f"Átomo {atom_id}: {old_element} → {normalized_element}; cambio undoable."
        )

    def _on_geometry_constraint_requested(
        self,
        operation: str,
        atom_ids: object,
        target_value: float,
    ) -> None:
        from chemuson.geometry3d import editing
        from chemuson.gui.commands import SetGeometry3DCommand

        canvas = getattr(self, "canvas", None)
        if canvas is not None and canvas.geometry3d_is_stale:
            self.viewport3d_dock.set_status("La geometría 3D está desactualizada.")
            return
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        coordset = self._compchem_preview_coordset or getattr(canvas, "coordinate_set_3d", None)
        if canvas is None or coordset is None:
            self.viewport3d_dock.set_status("No hay coordenadas 3D editables.")
            return
        try:
            ids = tuple(int(atom_id) for atom_id in atom_ids)
            if operation == "bond_length" and len(ids) == 2:
                bond = canvas.model.find_bond_between(ids[0], ids[1])
                if bond is None:
                    raise ValueError("Los átomos no están unidos por un enlace.")
                updated = editing.set_bond_length(
                    canvas.model, coordset, bond.id, float(target_value)
                )
            elif operation == "bond_angle" and len(ids) == 3:
                updated = editing.set_bond_angle(
                    canvas.model, coordset, ids, float(target_value)
                )
            elif operation == "dihedral" and len(ids) == 4:
                updated = editing.set_dihedral(
                    canvas.model, coordset, ids, float(target_value)
                )
            else:
                raise ValueError("Indique 2, 3 o 4 IDs según la magnitud geométrica.")
        except (TypeError, ValueError, KeyError) as exc:
            self.viewport3d_dock.set_status(f"Restricción geométrica no aplicada: {exc}")
            return
        updated_positions = updated.normalized_positions()
        coordinates = CoordinateSet3D(
            positions=updated_positions,
            source="manual",
            method=f"geometry-constraint:{operation}",
            metadata=updated.metadata,
        )
        self.canvas.undo_stack.push(
            SetGeometry3DCommand(
                self.canvas,
                coordinates,
                text="Ajustar geometría 3D",
            )
        )
        self.viewport3d_dock.set_status("Geometría ajustada; use Live MM para relajarla.")
        if self.viewport3d_dock.live_mm_checkbox.isChecked():
            self._live_mm_fixed_atom_ids = ()
            self._live_mm_timer.start(100)

    def _on_viewport_build_anchor_selected(self, atom_id: object) -> None:
        try:
            resolved_id = int(atom_id)
        except (TypeError, ValueError):
            return
        if resolved_id not in self.canvas.model.atoms:
            return
        self._pending_3d_build_anchor_id = resolved_id
        self.viewport3d_dock.set_status(
            f"Ancla {resolved_id} seleccionada; haga clic en el espacio para añadir un átomo."
        )

    def _on_viewport_build_bond_requested(self, request: object) -> None:
        if not isinstance(request, (tuple, list)) or len(request) != 2:
            return
        self._viewport_geometry_gesture_active = False
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        try:
            first_id, second_id = (int(value) for value in request)
        except (TypeError, ValueError, OverflowError):
            self.viewport3d_dock.set_status("El enlace requiere dos átomos documentales.")
            return
        canvas = self.canvas
        if canvas.geometry3d_is_stale:
            self.viewport3d_dock.set_status("Regenere la geometría antes de construir sobre ella.")
            return
        if first_id == second_id or first_id not in canvas.model.atoms or second_id not in canvas.model.atoms:
            self.viewport3d_dock.set_status("Los extremos del enlace ya no están disponibles.")
            return
        existing_bond = canvas.model.find_bond_between(first_id, second_id)
        bond_order, is_aromatic = self.viewport3d_dock.selected_bond_order()
        if existing_bond is not None and (
            existing_bond.order == bond_order
            and existing_bond.is_aromatic == is_aromatic
        ):
            self.viewport3d_dock.set_status(
                "El enlace ya tiene el orden seleccionado."
            )
            return
        before_graph = copy.deepcopy(canvas.model)
        before_issues = before_graph.validate_detailed()
        candidate_graph = copy.deepcopy(canvas.model)
        try:
            if existing_bond is None:
                candidate_graph.add_bond(
                    first_id,
                    second_id,
                    order=bond_order,
                    is_aromatic=is_aromatic,
                )
            else:
                candidate_graph.update_bond(
                    existing_bond.id,
                    order=bond_order,
                    is_aromatic=is_aromatic,
                )
        except (TypeError, ValueError) as exc:
            self.viewport3d_dock.set_status(f"No se pudo crear el enlace: {exc}")
            return
        candidate_issues = candidate_graph.validate_detailed()
        for atom_id in (first_id, second_id):
            issue = candidate_issues.get(atom_id)
            previous = before_issues.get(atom_id)
            if issue is not None and (
                previous is None
                or issue.observed_valence > previous.observed_valence + 1.0e-6
            ):
                self.viewport3d_dock.set_status(
                    f"No se puede crear el enlace: {issue.message}"
                )
                return
        from chemuson.gui.commands import AddBondCommand, ChangeBondCommand

        if existing_bond is None:
            command = AddBondCommand(
                canvas.model,
                canvas,
                first_id,
                second_id,
                order=bond_order,
                is_aromatic=is_aromatic,
            )
        else:
            command = ChangeBondCommand(
                canvas.model,
                canvas,
                existing_bond.id,
                new_order=bond_order,
                new_is_aromatic=is_aromatic,
            )
        previous_index = canvas.undo_stack.index()
        canvas.undo_stack.push(command)
        if canvas.undo_stack.index() == previous_index:
            self.viewport3d_dock.set_status(self._PENDING_STEREO_STATUS)
            return
        action = "añadido" if existing_bond is None else "actualizado"
        self.viewport3d_dock.set_status(
            f"Enlace {first_id}–{second_id} {action}; actualizando geometría 3D."
        )
        if self.viewport3d_dock.live_mm_checkbox.isChecked():
            self._live_mm_fixed_atom_ids = ()
            self._live_mm_timer.start(100)

    _PENDING_STEREO_STATUS = (
        "Edición no aplicada: decide antes la estereoquímica pendiente de la molécula."
    )

    def _on_viewport_derived_hydrogen_edit_requested(self, request: object) -> None:
        if not isinstance(request, (tuple, list)) or len(request) != 3:
            return
        generated_id, raw_parent_id, raw_position = request
        self._viewport_geometry_gesture_active = False
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        try:
            parent_id = int(raw_parent_id)
            position = tuple(float(value) for value in raw_position)
            if len(position) != 3 or not all(math.isfinite(value) for value in position):
                raise ValueError("La posición del hidrógeno no es válida.")
        except (TypeError, ValueError, OverflowError) as exc:
            self.viewport3d_dock.set_status(f"No se pudo promover el H derivado: {exc}")
            return
        canvas = self.canvas
        if canvas.geometry3d_is_stale:
            self.viewport3d_dock.set_status("Regenere la geometría antes de editar el hidrógeno.")
            return
        original = self._compchem_preview_coordset or canvas.coordinate_set_3d
        if original is None or parent_id not in canvas.model.atoms:
            self.viewport3d_dock.set_status("El átomo padre ya no pertenece a la geometría.")
            return
        scene = scene_molecule_from_graph(canvas.model, original)
        hydrogen = next(
            (
                atom
                for atom in scene.atoms
                if atom.id == str(generated_id)
                and atom.generated
                and atom.element == "H"
                and atom.parent_atom_id == parent_id
            ),
            None,
        )
        if hydrogen is None:
            self.viewport3d_dock.set_status("El H derivado ya no está disponible.")
            return
        valence_error = self._three_d_build_valence_error("H", parent_id, 1, False)
        if valence_error is not None:
            self.viewport3d_dock.set_status(
                f"No se puede promover el H derivado: {valence_error}"
            )
            return
        from chemuson.gui.commands import AddAtomCommand, AddBondCommand, SetGeometry3DCommand

        positions = {
            atom_id: point
            for atom_id, point in original.normalized_positions().items()
            if atom_id in canvas.model.atoms
        }
        metadata = dict(original.metadata)
        generated_atoms = metadata.get("generated_atoms", ())
        generated_bonds = metadata.get("generated_bonds", ())
        if isinstance(generated_atoms, list):
            metadata["generated_atoms"] = [
                dict(item)
                for item in generated_atoms
                if isinstance(item, dict) and str(item.get("id")) != str(generated_id)
            ]
        if isinstance(generated_bonds, list):
            metadata["generated_bonds"] = [
                dict(item)
                for item in generated_bonds
                if isinstance(item, dict)
                and str(item.get("a1_id")) != str(generated_id)
                and str(item.get("a2_id")) != str(generated_id)
            ]
        stack = canvas.undo_stack
        previous_index = stack.index()
        stack.beginMacro("Promover hidrógeno 3D")
        try:
            parent = canvas.model.atoms[parent_id]
            parent_position = positions.get(parent_id)
            if parent_position is None:
                raise ValueError("No hay coordenadas 3D para el átomo padre.")
            direction = tuple(position[index] - parent_position[index] for index in range(3))
            xy_length = math.hypot(direction[0], direction[1])
            dx, dy = (
                (direction[0] / xy_length, direction[1] / xy_length)
                if xy_length > 1.0e-8
                else (1.0, 0.0)
            )
            bond_length = float(getattr(canvas.state, "bond_length", 42.0) or 42.0)
            command = AddAtomCommand(
                canvas.model,
                canvas,
                "H",
                float(parent.x) + dx * bond_length,
                float(parent.y) - dy * bond_length,
                is_explicit=True,
                expected_bonds=1,
            )
            stack.push(command)
            hydrogen_id = command.atom_id
            if hydrogen_id is None:
                raise ValueError("ChemUSON no asignó un ID al hidrógeno.")
            stack.push(
                AddBondCommand(canvas.model, canvas, parent_id, hydrogen_id, order=1)
            )
            positions[hydrogen_id] = position
            coordinates = CoordinateSet3D(
                positions=positions,
                source=original.source,
                method=original.method,
                energy=original.energy,
                metadata=metadata,
            )
            stack.push(
                SetGeometry3DCommand(
                    canvas,
                    coordinates,
                    text="Guardar hidrógeno 3D",
                )
            )
        except Exception as exc:
            stack.endMacro()
            if stack.index() > previous_index:
                stack.undo()
            self.viewport3d_dock.set_status(f"No se pudo promover el H derivado: {exc}")
            return
        stack.endMacro()
        if stack.index() == previous_index:
            self.viewport3d_dock.set_status(self._PENDING_STEREO_STATUS)
            return
        self._compchem_preview_coordset = None
        self._compchem_coordset = coordinates
        self._pending_3d_build_anchor_id = None
        self.viewport3d_dock.set_status(
            f"H derivado promovido como átomo {hydrogen_id}; geometría guardada."
        )
        if self.viewport3d_dock.live_mm_checkbox.isChecked():
            self._live_mm_fixed_atom_ids = (hydrogen_id,)
            self._live_mm_timer.start(100)

    def _on_viewport_build_point_requested(self, request: object) -> None:
        if not isinstance(request, (tuple, list)) or len(request) != 2:
            return
        element, point = request
        self._add_3d_atom(str(element), point)

    def _on_viewport_build_chain_extension_requested(self, request: object) -> None:
        if not isinstance(request, (tuple, list)) or len(request) != 2:
            return
        if self._pending_3d_build_anchor_id not in self.canvas.model.atoms:
            self.viewport3d_dock.set_status(
                "Para extender la cadena, seleccione primero un átomo ancla."
            )
            return
        element, point = request
        self._add_3d_atom(
            str(element),
            point,
            bond_order_override=(1, False),
        )

    def _three_d_build_valence_error(
        self,
        element: str,
        parent_id: int | None,
        bond_order: int,
        is_aromatic: bool,
    ) -> str | None:
        """Rechaza sólo los errores de valencia que introduciría el enlace 3D."""
        if parent_id is None:
            return None
        before_graph = copy.deepcopy(self.canvas.model)
        before_issues = before_graph.validate_detailed()
        candidate_graph = copy.deepcopy(self.canvas.model)
        new_atom = candidate_graph.add_atom(
            element,
            0.0,
            0.0,
            is_explicit=True,
        )
        candidate_graph.add_bond(
            parent_id,
            new_atom.id,
            order=bond_order,
            is_aromatic=is_aromatic,
        )
        candidate_issues = candidate_graph.validate_detailed()
        for atom_id, issue in candidate_issues.items():
            previous = before_issues.get(atom_id)
            if previous is None or issue.observed_valence > previous.observed_valence + 1.0e-6:
                return f"Valencia incompatible: {issue.message}"
        return None

    def _add_3d_atom(
        self,
        element: str,
        point: object,
        *,
        bond_order_override: tuple[int, bool] | None = None,
    ) -> None:
        from chemuson.gui.commands import AddAtomCommand, AddBondCommand, SetGeometry3DCommand

        canvas = getattr(self, "canvas", None)
        if canvas is None:
            return
        if canvas.geometry3d_is_stale:
            self.viewport3d_dock.set_status("Regenere la geometría antes de construir sobre ella.")
            return
        try:
            click_point = tuple(float(value) for value in point)
            if len(click_point) != 3 or not all(math.isfinite(value) for value in click_point):
                raise ValueError("La posición 3D no es finita.")
        except (TypeError, ValueError) as exc:
            self.viewport3d_dock.set_status(f"No se pudo crear el átomo: {exc}")
            return
        self._viewport_geometry_gesture_active = False
        self._cancel_live_mm_presentation(preserve_latest_snapshot=True)
        coordset = self._compchem_preview_coordset or canvas.coordinate_set_3d
        positions = coordset.normalized_positions() if coordset is not None else {}
        parent_id = self._pending_3d_build_anchor_id
        parent = canvas.model.atoms.get(parent_id) if parent_id is not None else None
        bond_order, is_aromatic = (
            bond_order_override
            if bond_order_override is not None
            else self.viewport3d_dock.selected_bond_order()
        )
        bond_length_3d = {1: 1.5, 2: 1.34, 3: 1.20}.get(bond_order, 1.40)
        if is_aromatic:
            bond_length_3d = 1.40
        new_position = click_point
        if parent_id is not None:
            parent_position = positions.get(parent_id)
            if parent is None or parent_position is None:
                self._pending_3d_build_anchor_id = None
                self.viewport3d_dock.set_status("El ancla ya no pertenece a esta geometría.")
                return
            vector = tuple(click_point[index] - parent_position[index] for index in range(3))
            length = math.sqrt(sum(value * value for value in vector))
            if length < 1.0e-8:
                vector, length = (1.0, 0.0, 0.0), 1.0
            direction = tuple(value / length for value in vector)
            new_position = tuple(
                parent_position[index] + bond_length_3d * direction[index]
                for index in range(3)
            )
            xy_length = math.hypot(direction[0], direction[1])
            dx, dy = (
                (direction[0] / xy_length, direction[1] / xy_length)
                if xy_length > 1.0e-8
                else (1.0, 0.0)
            )
            bond_length = float(getattr(canvas.state, "bond_length", 42.0) or 42.0)
            x = parent.x + dx * bond_length
            y = parent.y - dy * bond_length
        else:
            center = canvas.mapToScene(canvas.viewport().rect().center())
            bond_length = float(getattr(canvas.state, "bond_length", 42.0) or 42.0)
            x = center.x() + new_position[0] * bond_length
            y = center.y() - new_position[1] * bond_length

        if parent_id is not None:
            valence_error = self._three_d_build_valence_error(
                element,
                parent_id,
                bond_order,
                is_aromatic,
            )
            if valence_error is not None:
                self.viewport3d_dock.set_status(
                    f"No se puede construir el átomo: {valence_error}"
                )
                return

        undo_stack = canvas.undo_stack
        previous_index = undo_stack.index()
        undo_stack.beginMacro("Construir molécula en 3D")
        try:
            atom_command = AddAtomCommand(
                canvas.model,
                canvas,
                element,
                x,
                y,
                is_explicit=True,
                expected_bonds=1 if parent_id is not None else 0,
            )
            undo_stack.push(atom_command)
            new_atom_id = atom_command.atom_id
            if new_atom_id is None:
                raise ValueError("ChemUSON no asignó un ID al átomo.")
            if parent_id is not None:
                undo_stack.push(
                    AddBondCommand(
                        canvas.model,
                        canvas,
                        parent_id,
                        new_atom_id,
                        order=bond_order,
                        is_aromatic=is_aromatic,
                    )
                )
            updated_positions = {
                int(atom_id): tuple(values)
                for atom_id, values in positions.items()
                if isinstance(atom_id, int) and atom_id in canvas.model.atoms
            }
            updated_positions[new_atom_id] = new_position
            coordinates = CoordinateSet3D(
                positions=updated_positions,
                source="manual",
                method="build-3d",
            )
            undo_stack.push(
                SetGeometry3DCommand(
                    canvas,
                    coordinates,
                    text="Guardar átomo 3D",
                )
            )
        except Exception as exc:
            undo_stack.endMacro()
            if undo_stack.index() > previous_index:
                undo_stack.undo()
            self.viewport3d_dock.set_status(f"No se pudo construir el átomo: {exc}")
            return
        undo_stack.endMacro()
        if undo_stack.index() == previous_index:
            self.viewport3d_dock.set_status(self._PENDING_STEREO_STATUS)
            return
        self._pending_3d_build_anchor_id = new_atom_id
        self.viewport3d_dock.set_status(f"Átomo {element} {new_atom_id} añadido en 3D.")
        if self.viewport3d_dock.live_mm_checkbox.isChecked():
            self._live_mm_fixed_atom_ids = ()
            self._live_mm_timer.start(100)

    def _on_compchem_reset(self) -> None:
        if self._shutdown_started:
            return
        self.canvas.set_geometry3d_coordinates(None)
        self._reset_compchem_state("Regenerando conformero 3D...")
        self._start_compchem_job("generate", backend="rdkit", force=True)

    @staticmethod
    def _format_compchem_diagnostic_tooltip(payload: object) -> str:
        if not isinstance(payload, Mapping):
            return ""
        return json.dumps(dict(payload), ensure_ascii=False, sort_keys=True, default=str)

    def _on_compchem_progress(self, job_id: int, event: object) -> None:
        if self._shutdown_started or not self._compchem_job_snapshot_matches(job_id):
            return
        if not isinstance(event, Mapping):
            return
        if self._compchem_job_operations.get(int(job_id)) != "generate":
            return
        stage = str(event.get("stage", "") or "generación")
        message = str(event.get("message", "") or stage.replace("_", " "))
        graph = event.get("graph", {})
        counts = ""
        if isinstance(graph, Mapping):
            atom_count = graph.get("atom_count")
            bond_count = graph.get("bond_count")
            if atom_count is not None and bond_count is not None:
                counts = f" · {int(atom_count)} átomos · {int(bond_count)} enlaces"
        status = f"Generación 3D · {message}{counts}"
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.set_status(status)
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            viewport.set_status(status)

    def _on_compchem_frame_ready(self, job_id: int, frame: object) -> None:
        if self._shutdown_started:
            return
        if not self._compchem_job_snapshot_matches(job_id):
            self._cancel_obsolete_compchem_jobs()
            return
        dock = getattr(self, "compchem_dock", None)
        if dock is not None:
            dock.add_frame(frame)
        coordinates = getattr(frame, "coordinates", None)
        if coordinates is None:
            return
        self._compchem_preview_coordset = coordinates
        viewport = getattr(self, "viewport3d_dock", None)
        operations = getattr(self, "_compchem_job_operations", {})
        operation = operations.get(int(job_id)) if isinstance(operations, Mapping) else None
        if operation == "optimize":
            if int(job_id) != int(self._live_mm_energy_job_id):
                self._live_mm_energy_job_id = int(job_id)
                self._live_mm_previous_energy = None
            raw_energy = getattr(frame, "energy", None)
            try:
                energy = float(raw_energy) if raw_energy is not None else None
                if energy is not None and not math.isfinite(energy):
                    energy = None
            except (TypeError, ValueError, OverflowError):
                energy = None
            previous_energy = self._live_mm_previous_energy
            delta_energy = (
                energy - previous_energy
                if energy is not None and previous_energy is not None
                else None
            )
            if energy is not None:
                self._live_mm_previous_energy = energy
            metadata = coordinates.metadata if isinstance(coordinates.metadata, Mapping) else {}
            constraints_raw = metadata.get("constraints", {})
            constraints = dict(constraints_raw) if isinstance(constraints_raw, Mapping) else {}
            fixed_atom_ids = metadata.get("fixed_atom_ids", ())
            fixed_count_raw = metadata.get(
                "fixed_atom_count",
                len(fixed_atom_ids)
                if isinstance(fixed_atom_ids, (tuple, list))
                else 0,
            )

            def safe_nonnegative_int(value: object) -> int:
                if not isinstance(value, (int, float, str)):
                    return 0
                try:
                    return max(0, int(value))
                except (TypeError, ValueError, OverflowError):
                    return 0

            telemetry = {
                "forcefield": str(metadata.get("forcefield", getattr(frame, "method", "RDKit"))),
                "energy": energy,
                "delta_energy": delta_energy,
                "energy_unit": str(metadata.get("energy_unit", "kcal/mol")),
                "step": safe_nonnegative_int(getattr(frame, "step", 0)),
                "max_steps": safe_nonnegative_int(metadata.get("max_steps", 0)),
                "fixed_atom_count": safe_nonnegative_int(fixed_count_raw),
                "constraints": constraints,
                "visual_interpolating": False,
                "gradient_computed": False,
            }
            if viewport is not None:
                viewport.viewport.set_live_mm_telemetry(telemetry)
                if viewport.isVisible() and viewport.viewport.live_mm_playback_enabled:
                    accepted = viewport.viewport.enqueue_live_mm_frame(frame)
                    if not accepted:
                        telemetry["visual_interpolating"] = False
                        viewport.viewport.set_live_mm_telemetry(telemetry)
                elif viewport.isVisible():
                    self._refresh_viewport3d_scene()
                energy_text = "N/D" if energy is None else f"{energy:.6f} {telemetry['energy_unit']}"
                viewport.set_status(
                    f"Live MM · {telemetry['forcefield']} · paso {telemetry['step']}/{telemetry['max_steps']} · E {energy_text}"
                )
            return
        if viewport is not None and viewport.isVisible():
            self._refresh_viewport3d_scene()

    def _on_compchem_job_finished(self, job_id: int, result: object) -> None:
        backend = self._compchem_job_backends.pop(int(job_id), "rdkit")
        operation = self._compchem_job_operations.pop(int(job_id), None)
        snapshot = self._compchem_job_snapshots.pop(int(job_id), None)
        if self._shutdown_started:
            return
        if snapshot is None or int(job_id) != int(getattr(self, "_latest_compchem_job_id", 0)):
            self._start_pending_live_mm_if_ready()
            return
        if not self._compchem_snapshot_matches_current(snapshot, self.canvas):
            dock = getattr(self, "compchem_dock", None)
            status = (
                "stale_result: se descartó la geometría 3D porque cambió el documento; "
                "el conformero anterior se conserva."
            )
            stale_diagnostics = {
                "error_code": "stale_result",
                "stage": "publication",
                "job_id": int(job_id),
                "expected_document_token": snapshot[0] if isinstance(snapshot, tuple) else None,
                "current_document_token": self.canvas.document_token,
                "discarded": True,
            }
            diagnostic_tooltip = self._format_compchem_diagnostic_tooltip(
                stale_diagnostics
            )
            self._compchem_preview_coordset = None
            self._live_mm_pending_result = None
            self._compchem_coordset = self.canvas.coordinate_set_3d
            retryable = operation == "generate"
            if dock is not None:
                dock.set_busy(False)
                dock.set_status(status)
                dock.status_label.setToolTip(diagnostic_tooltip)
                dock.set_retry_available(retryable)
                dock.set_has_coordinates(self._compchem_coordset is not None)
            viewport = getattr(self, "viewport3d_dock", None)
            if viewport is not None:
                viewport.viewport.cancel_live_mm_playback(restore=self.canvas.coordinate_set_3d)
                viewport.set_status(status, retryable=retryable)
                viewport.status_label.setToolTip(diagnostic_tooltip)
            status_bar = self.statusBar()
            if status_bar is not None:
                status_bar.showMessage(status, 10000)
            self._start_pending_live_mm_if_ready()
            return
        dock = getattr(self, "compchem_dock", None)
        if dock is None:
            return
        dock.set_busy(False)
        coordinates = getattr(result, "coordinates", None)
        if coordinates is None:
            viewport = getattr(self, "viewport3d_dock", None)
            if (
                operation == "optimize"
                and viewport is not None
                and viewport.viewport.geometry_drag_active
            ):
                dock.set_status("Live MM detenido; el arrastre 3D sigue activo.")
                return
            self._live_mm_pending_result = None
            if operation == "optimize" and viewport is not None:
                viewport.viewport.cancel_live_mm_playback(restore=self.canvas.coordinate_set_3d)
            self._compchem_preview_coordset = None
            self._compchem_coordset = self.canvas.coordinate_set_3d
            metadata = getattr(result, "metadata", {}) or {}
            diagnostics = metadata.get("diagnostics", {}) if isinstance(metadata, Mapping) else {}
            diagnostics = diagnostics if isinstance(diagnostics, Mapping) else {}
            error_code = str(diagnostics.get("error_code", "") or "")
            stage = str(diagnostics.get("stage", "") or "")
            message = str(
                getattr(result, "message", "")
                or diagnostics.get("message", "")
                or "Backend no disponible o sin coordenadas."
            )
            details = [part for part in (error_code, f"etapa {stage}" if stage else "", message) if part]
            graph = diagnostics.get("graph", {})
            counts = ""
            if isinstance(graph, Mapping):
                atoms = graph.get("atom_count")
                bonds = graph.get("bond_count")
                if atoms is not None and bonds is not None:
                    counts = f" · {int(atoms)} átomos · {int(bonds)} enlaces"
            failure_status = f"3D no disponible: {' · '.join(details)}{counts}"
            retryable = operation == "generate"
            diagnostic_tooltip = self._format_compchem_diagnostic_tooltip(metadata)
            dock.set_status(failure_status)
            dock.status_label.setToolTip(diagnostic_tooltip)
            dock.set_retry_available(retryable)
            dock.set_has_coordinates(self._compchem_coordset is not None)
            viewport = getattr(self, "viewport3d_dock", None)
            if viewport is not None and viewport.isVisible():
                self._refresh_viewport3d_scene()
            if viewport is not None:
                viewport.set_status(failure_status, retryable=retryable)
                viewport.status_label.setToolTip(diagnostic_tooltip)
            return
        viewport = getattr(self, "viewport3d_dock", None)
        if (
            operation == "optimize"
            and viewport is not None
            and viewport.viewport.geometry_drag_active
        ):
            self._compchem_preview_coordset = coordinates
            dock.set_result_summary(
                result,
                backend=backend,
                cache_state=str((getattr(result, "metadata", {}) or {}).get("cache_state", "miss")),
            )
            if viewport.isVisible():
                self._refresh_viewport3d_scene()
            return
        if (
            operation == "optimize"
            and viewport is not None
            and viewport.isVisible()
            and viewport.viewport.live_mm_playback_enabled
        ):
            self._live_mm_pending_result = (
                int(job_id),
                result,
                backend,
                snapshot,
                coordinates,
            )
            status = "Live MM · reproduciendo interpolación visual; resultado científico pendiente de publicación."
            dock.set_status(status)
            viewport.set_status(status)
            viewport.viewport.finish_live_mm_playback(coordinates)
            return
        self._publish_compchem_coordinates(coordinates, result, backend, operation)

    def _publish_compchem_coordinates(
        self,
        coordinates: CoordinateSet3D,
        result: object,
        backend: str,
        operation: str | None,
    ) -> None:
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None:
            viewport.viewport.cancel_live_mm_playback(clear_telemetry=False)
        self._compchem_preview_coordset = None
        self._compchem_coordset = coordinates
        dock = getattr(self, "compchem_dock", None)
        if dock is None:
            return
        dock.set_retry_available(False)
        from chemuson.gui.commands import SetGeometry3DCommand

        self.canvas.undo_stack.push(
            SetGeometry3DCommand(
                self.canvas,
                coordinates,
                text="Actualizar geometría 3D",
            )
        )
        cache_state = str((getattr(result, "metadata", {}) or {}).get("cache_state", "miss"))
        dock.set_result_summary(result, backend=backend, cache_state=cache_state)
        diagnostic_tooltip = self._format_compchem_diagnostic_tooltip(
            getattr(result, "metadata", {})
        )
        dock.status_label.setToolTip(diagnostic_tooltip)
        dock.set_has_coordinates(True)
        viewport = getattr(self, "viewport3d_dock", None)
        if viewport is not None and viewport.isVisible():
            self._refresh_viewport3d_scene()
        if viewport is not None:
            viewport.set_status(
                "Live MM · resultado final aplicado."
                if operation == "optimize"
                else "Conformero 3D listo."
            )
            viewport.status_label.setToolTip(diagnostic_tooltip)
        if operation == "generate" and viewport is not None and viewport.live_mm_checkbox.isChecked():
            self._live_mm_fixed_atom_ids = ()
            self._live_mm_timer.start(100)

    def _on_compchem_project_to_2d(self) -> None:
        if self._shutdown_started:
            return
        coordset = self._compchem_coordset
        canvas = getattr(self, "canvas", None)
        if coordset is None or canvas is None:
            self.statusBar().showMessage("No hay conformero 3D para proyectar.", 5000)
            return
        if canvas.geometry3d_is_stale:
            self.statusBar().showMessage("La geometría 3D está desactualizada; regenérela.", 6000)
            return
        answer = QMessageBox.question(
            self,
            "Proyectar conformero a 2D",
            "Aplicar la proyección 2D del conformero actual al documento?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if answer != QMessageBox.StandardButton.Yes:
            return
        before = {
            atom_id: (atom.x, atom.y)
            for atom_id, atom in canvas.model.atoms.items()
            if atom_id in coordset.normalized_positions()
        }
        if not before:
            self.statusBar().showMessage("El conformero no coincide con los átomos del documento.", 6000)
            return
        target_len = float(getattr(canvas.state, "bond_length", 42.0) or 42.0)
        center = self._coords_center(before)
        projected = project_conformer_to_2d(coordset, center=center, scale=max(1.0, target_len))
        after = {
            atom.atom_id: (float(atom.x), float(atom.y))
            for atom in projected
            if atom.atom_id in before
        }
        bonds = list(canvas.model.bonds.values())
        after = self._rescale_coords_to_bond_length(after, bonds, target_len)
        after = self._align_coords_to_reference(before, after)
        changed = {
            atom_id: coords
            for atom_id, coords in after.items()
            if atom_id in before and math.hypot(coords[0] - before[atom_id][0], coords[1] - before[atom_id][1]) > 0.5
        }
        if not changed:
            self.statusBar().showMessage("La proyección no cambió coordenadas 2D.", 5000)
            return
        from chemuson.gui.commands import MoveAtomsCommand

        canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, before, changed))
        canvas._update_selection_overlay()
        self.statusBar().showMessage("Proyección 3D aplicada a 2D.", 7000)

    def _on_compchem_export_xyz(self) -> None:
        if self._shutdown_started:
            return
        coordset = self._compchem_coordset
        if coordset is None or self.canvas.geometry3d_is_stale:
            self.statusBar().showMessage("No hay coordenadas 3D para exportar.", 5000)
            return
        filepath, _ = QFileDialog.getSaveFileName(self, "Exportar XYZ", "", "XYZ (*.xyz)")
        if not filepath:
            return
        with open(filepath, "w", encoding="utf-8") as handle:
            handle.write(molgraph_to_xyz(self.canvas.model, coordset))
        self.statusBar().showMessage(f"Exportado XYZ: {filepath}", 7000)

    def _on_compchem_export_input(self, program: str) -> None:
        if self._shutdown_started:
            return
        coordset = self._compchem_coordset
        if coordset is None or self.canvas.geometry3d_is_stale:
            self.statusBar().showMessage("No hay coordenadas 3D para exportar.", 5000)
            return
        program_key = str(program or "").lower()
        suffix = {"orca": "inp", "gaussian": "gjf", "nwchem": "nw"}.get(program_key, "inp")
        filepath, _ = QFileDialog.getSaveFileName(
            self,
            f"Exportar input {program_key.upper()}",
            "",
            f"Input (*.{suffix});;Texto (*.txt)",
        )
        if not filepath:
            return
        charge = self.canvas.model.total_formal_charge()
        if program_key == "gaussian":
            text = export_gaussian_input(self.canvas.model, coordset, charge=charge)
        elif program_key == "nwchem":
            text = export_nwchem_input(self.canvas.model, coordset, charge=charge)
        else:
            text = export_orca_input(self.canvas.model, coordset, charge=charge)
        with open(filepath, "w", encoding="utf-8") as handle:
            handle.write(text)
        self.statusBar().showMessage(f"Exportado input {program_key.upper()}: {filepath}", 7000)

    def _on_undo(self) -> None:
        """Deshace en la pestaña activa."""
        self.canvas.undo_stack.undo()

    def _on_redo(self) -> None:
        """Rehace en la pestaña activa."""
        self.canvas.undo_stack.redo()

    def _on_copy(self) -> None:
        """Copia desde la pestaña activa."""
        self.canvas.copy_to_clipboard()

    def _on_cut(self) -> None:
        """Corta desde la pestaña activa."""
        self.canvas.cut_to_clipboard()

    def _on_paste(self) -> None:
        """Pega en la pestaña activa y deja lo pegado listo para moverse."""
        self.canvas.paste_from_clipboard()
        # Cambiar de pestaña desactiva la herramienta: sin una, no se puede arrastrar.
        if self._current_tool_id == "tool_none" and self.canvas.has_copyable_selection():
            self.toolbar.select_action.trigger()

    def _on_duplicate(self) -> None:
        """Duplica la seleccion en la pestaña activa."""
        self.canvas.duplicate_selection()

    def _on_delete(self) -> None:
        """Elimina la seleccion en la pestaña activa."""
        self.canvas.delete_selection()

    def _on_text_format_changed(
        self,
        family: str,
        size: int,
        bold: bool,
        italic: bool,
        underline: bool,
        sub: bool,
        sup: bool,
        property_name: str,
    ) -> None:
        """Propaga cambios de formato de texto al canvas activo."""
        self._text_format_controller.on_text_format_changed(
            self,
            family,
            size,
            bold,
            italic,
            underline,
            sub,
            sup,
            property_name,
        )

    def _on_text_color_changed(self, color: QColor) -> None:
        """Propaga cambio de color de texto al canvas activo."""
        self._text_format_controller.on_text_color_changed(self, color)

    def _on_text_alignment_changed(self, alignment: Qt.AlignmentFlag) -> None:
        """Propaga cambio de alineación al canvas activo."""
        self._text_format_controller.on_text_alignment_changed(self, alignment)

    def _on_opacity_changed(self, value: int) -> None:
        """Propaga cambio de opacidad al canvas activo."""
        if getattr(self, "_external_text_editor", None) is not None:
            return
        self.canvas.apply_opacity_percent(float(value))

    def _tool_shortcuts_suppressed(self) -> bool:
        """Indica si los atajos de letra simple deben ceder al receptor real.

        Devuelve ``True`` (el dispatcher NO debe consumir la tecla) cuando:

        - existe un diálogo modal activo;
        - el foco está en un widget de entrada convencional
          (``QLineEdit``/``QTextEdit``/``QPlainTextEdit``/``QComboBox``/
          ``QAbstractSpinBox``);
        - el canvas tiene un elemento de texto en edición gráfica
          (``canvas._active_text_edit_item()`` no es ``None``);
        - un :class:`EnergyDiagramItem` está en modo de edición directa.

        El dispatcher simplemente deja de consumir el evento: NO termina la
        edición, NO cambia ``current_tool`` ni el grupo activo del rail. La
        tecla sigue su curso normal hacia el widget/elemento con foco.
        Nunca lanza: ante cualquier error se resuelve hacia ``True`` (es
        más seguro no robar teclas a un posible editor que cambiar de
        herramienta).
        """
        try:
            app = QApplication.instance()
            if app is not None and app.activeModalWidget() is not None:
                return True
            focus = app.focusWidget() if app is not None else None
            if focus is not None and isinstance(
                focus,
                (
                    QLineEdit,
                    QTextEdit,
                    QPlainTextEdit,
                    QComboBox,
                    QAbstractSpinBox,
                ),
            ):
                return True
            canvas = self.canvas
            if canvas._active_text_edit_item() is not None:
                return True
            focus_item = canvas.scene.focusItem()
            if isinstance(focus_item, EnergyDiagramItem) and focus_item.is_editing():
                return True
            return False
        except Exception:  # pragma: no cover - defensa de última línea
            return True

    def _on_tool_changed(self, tool_id: str) -> None:
        """Actualiza herramienta activa en el documento de la pestaña actual."""
        self._current_tool_id = tool_id
        self.canvas.set_current_tool(tool_id)
        self._sync_text_toolbar_visibility()

    def _sync_text_toolbar_visibility(self) -> None:
        """La toolbar de texto solo se muestra en contexto de texto.

        Convergencia visual con el spike aprobado: oculta por defecto; se
        muestra con la herramienta ``tool_text`` activa o con un elemento
        de texto seleccionado. Sus acciones/señales no cambian.
        """
        if not hasattr(self, "text_toolbar"):
            return
        show = bool(
            str(getattr(self, "_current_tool_id", "")).startswith("tool_text")
            or bool(getattr(self, "_text_selection_active", False))
        )
        self.text_toolbar.setVisible(show)

    def _set_text_selection_state(self, active: bool) -> None:
        """Registra si hay un elemento de texto seleccionado (contexto)."""
        self._text_selection_active = bool(active)
        self._sync_text_toolbar_visibility()

    def _apply_toolbar_defaults_to_canvas(self, canvas: ChemusonCanvas) -> None:
        """Aplica selección actual de paletas al canvas indicado."""
        bond_spec = self.toolbar.current_bond_spec()
        canvas.state.active_bond_order = bond_spec.get("order", 1)
        canvas.state.active_bond_style = bond_spec.get("style", canvas.state.active_bond_style)
        canvas.state.active_bond_stereo = bond_spec.get("stereo", canvas.state.active_bond_stereo)
        canvas.state.active_bond_mode = bond_spec.get("mode", "increment")
        canvas.state.active_bond_aromatic = bond_spec.get("aromatic", False)

        ring_spec = self.toolbar.current_ring_spec()
        canvas.state.active_ring_size = ring_spec.get("size", canvas.state.active_ring_size)
        canvas.state.active_ring_aromatic = ring_spec.get("aromatic", False)
        canvas.state.active_ring_template = ring_spec.get("template")
        canvas.state.active_ring_anomeric = ring_spec.get("anomeric")

        canvas.state.default_element = self.toolbar.current_element()
        canvas.state.active_energy_diagram_kind = self.symbols_toolbar.current_energy_diagram_kind()
        canvas.state.active_orbital_kind = self.symbols_toolbar.current_orbital_kind()
        canvas.set_current_tool(self._current_tool_id)

    def _visible_canvas_center_scene_pos(self) -> QPointF:
        """Devuelve el centro visible actual del canvas activo."""
        return self.canvas.mapToScene(self.canvas.viewport().rect().center())

    def _set_external_text_editor(self, editor: QTextEdit | None) -> None:
        """Registra un editor de texto enriquecido temporal para el toolbar superior."""
        self._text_format_controller.set_external_text_editor(self, editor)

    def _on_external_text_copy_available(self, _available: bool) -> None:
        self._text_format_controller.on_external_text_copy_available(self, _available)

    def _remember_external_text_cursor(self) -> None:
        """Guarda anchor/posición del editor temporal para no perder selección al cambiar foco."""
        self._text_format_controller.remember_external_text_cursor(self)

    def _external_text_cursor_for_formatting(self, editor: QTextEdit) -> QTextCursor:
        """Obtiene el cursor adecuado para formatear, priorizando selección."""
        return self._text_format_controller.external_text_cursor_for_formatting(self, editor)

    def _sync_text_toolbar_from_external_editor(self) -> None:
        """Sincroniza el toolbar desde un QTextEdit temporal."""
        self._text_format_controller.sync_text_toolbar_from_external_editor(self)

    def _apply_text_format_to_external_editor(
        self,
        family: str,
        size: int,
        bold: bool,
        italic: bool,
        underline: bool,
        sub: bool,
        sup: bool,
        property_name: str,
    ) -> bool:
        """Aplica cambios del toolbar a un editor temporal si existe."""
        return self._text_format_controller.apply_text_format_to_external_editor(
            self, family, size, bold, italic, underline, sub, sup, property_name
        )

    def _apply_text_color_to_external_editor(self, color: QColor) -> bool:
        return self._text_format_controller.apply_text_color_to_external_editor(self, color)

    def _apply_text_alignment_to_external_editor(self, alignment: Qt.AlignmentFlag) -> bool:
        return self._text_format_controller.apply_text_alignment_to_external_editor(self, alignment)

    def _rich_text_editor_value(self, editor: QTextEdit) -> str:
        """Compatibilidad para el flujo de diálogo enriquecido."""
        return rich_text_editor_value(editor)

    def _open_rich_text_value_dialog(
        self,
        *,
        title: str,
        label: str,
        initial_text: str = "",
    ) -> tuple[str, bool]:
        """Abre un editor enriquecido no modal conectado al toolbar de texto."""
        return open_rich_text_value_dialog(
            self,
            title=title,
            label=label,
            initial_text=initial_text,
            set_external_text_editor=self._set_external_text_editor,
            sync_text_toolbar=self._sync_text_toolbar_from_external_editor,
        )

    def _insert_semantic_preset(self, preset_name: str) -> None:
        self._semantic_diagram_workflow.insert_preset(
            self._semantic_diagram_workflow_context(),
            preset_name,
        )

    def _open_atomic_diagram_dialog(
        self,
        existing_item=None,
    ) -> None:
        self._semantic_diagram_workflow.open_atomic_diagram_dialog(
            self._semantic_diagram_workflow_context(),
            existing_item=existing_item,
        )

    def _open_atomic_species_diagram_dialog(
        self,
        existing_item=None,
    ) -> None:
        self._semantic_diagram_workflow.open_atomic_species_diagram_dialog(
            self._semantic_diagram_workflow_context(),
            existing_item=existing_item,
        )

    def _open_diatomic_mo_diagram_dialog(
        self,
        existing_item=None,
    ) -> None:
        self._semantic_diagram_workflow.open_diatomic_mo_diagram_dialog(
            self._semantic_diagram_workflow_context(),
            existing_item=existing_item,
        )

    def _open_ligand_field_diagram_dialog(
        self,
        existing_item=None,
    ) -> None:
        self._semantic_diagram_workflow.open_ligand_field_diagram_dialog(
            self._semantic_diagram_workflow_context(),
            existing_item=existing_item,
        )

    def _open_elemental_analysis_dialog(self) -> None:
        """Open the interactive elemental analysis tool."""
        existing = getattr(self, "_elemental_analysis_dialog", None)
        if existing is not None and existing.isVisible():
            existing.raise_()
            existing.activateWindow()
            return
        initial_formula = ""
        try:
            counts = self.canvas._analysis_atom_counts(self.canvas.model)
            initial_formula = self.canvas._analysis_formula(counts)
        except Exception:
            initial_formula = ""
        dialog = ElementalAnalysisDialog(initial_formula=initial_formula, parent=self)
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        self._elemental_analysis_dialog = dialog
        dialog.destroyed.connect(lambda *_args: setattr(self, "_elemental_analysis_dialog", None))
        dialog.show()

    def _edit_selected_semantic_diagram(self) -> None:
        self._semantic_diagram_workflow.edit_selected_semantic_diagram(
            self._semantic_diagram_workflow_context()
        )

    def _connect_undo_redo(self) -> None:
        """Conecta acciones globales a la pestaña activa."""
        self.action_undo.triggered.connect(self._on_undo)
        self.action_redo.triggered.connect(self._on_redo)
        self.action_copy.triggered.connect(self._on_copy)
        self.action_cut.triggered.connect(self._on_cut)
        self.action_paste.triggered.connect(self._on_paste)
        self.action_duplicate.triggered.connect(self._on_duplicate)
        self.action_delete.triggered.connect(self._on_delete)
        self.action_edit_electronic_diagram.triggered.connect(self._edit_selected_semantic_diagram)
        self.action_undo.setEnabled(False)
        self.action_redo.setEnabled(False)
        self.action_copy.setEnabled(False)
        self.action_cut.setEnabled(False)
        self.action_paste.setEnabled(
            bool(getattr(self.canvas, "can_paste_from_clipboard", lambda: False)())
        )
        self.action_duplicate.setEnabled(False)
        self.action_delete.setEnabled(False)
        self.action_edit_electronic_diagram.setEnabled(False)
        try:
            QApplication.clipboard().dataChanged.connect(self._sync_clipboard_actions)
        except Exception:
            pass

    def _load_recent_files(self) -> list[str]:
        """Método auxiliar para  load recent files."""
        return self._document_controller.load_recent_files(self._recent_files_context([]))

    def _save_recent_files(self) -> None:
        """Método auxiliar para  save recent files."""
        self._document_controller.save_recent_files(self._recent_files_context())

    def _load_update_preferences(self) -> UpdateSettings:
        """Compatibilidad con el estado centralizado en UpdateController."""
        return self._update_controller.settings

    def _save_update_preferences(self) -> None:
        """Persiste preferencias de actualización en QSettings."""
        self._update_controller.save_preferences()

    def _update_settings_payload(self) -> dict:
        """Devuelve preferencias de update para precargar en diálogo."""
        return self._update_controller.settings_payload()

    @staticmethod
    def _setting_bool(value, default: bool) -> bool:
        """Compatibilidad para normalizar valores de preferencias."""
        return setting_bool(value, default)

    def _load_numbering_preferences(self) -> None:
        """Carga preferencias globales de numeración del usuario."""
        self._view_controller.load_numbering_preferences(self)

    def _load_naming_preferences(self) -> tuple[bool, bool]:
        """Carga preferencias globales de nomenclatura avanzada."""
        preferences = load_naming_preferences(self._settings)
        return preferences.advanced_enabled, preferences.rdkit_isolated

    def _save_naming_preferences(self) -> None:
        """Persiste preferencias globales de nomenclatura avanzada."""
        save_naming_preferences(
            self._settings,
            NamingPreferences(
                advanced_enabled=bool(self._name_advanced_default),
                rdkit_isolated=bool(self._name_rdkit_isolated_default),
            ),
        )

    def _naming_settings_payload(self) -> dict:
        """Payload para precargar preferencias de nomenclatura en diálogo."""
        return {
            "advanced_enabled": bool(self.canvas.name_advanced_enabled),
            "rdkit_isolated": bool(self.canvas.name_rdkit_isolated),
        }

    def _save_numbering_preferences(self) -> None:
        """Guarda preferencias globales de numeración del usuario."""
        self._view_controller.save_numbering_preferences(self)

    def _sync_numbering_actions(self) -> None:
        """Sincroniza acciones de menú de numeración con el estado del canvas."""
        self._view_controller.sync_numbering_actions(self)

    def _maybe_check_updates_startup(self) -> None:
        """Chequea updates en inicio respetando política y frecuencia."""
        if self._shutdown_started:
            return
        self._check_for_updates(force=False, interactive=False)

    def _on_check_updates_now(self) -> None:
        """Lanza chequeo manual de actualizaciones desde el menú Ayuda."""
        if self._shutdown_started:
            return
        self._check_for_updates(force=True, interactive=True)

    def _update_controller_context(self) -> UpdateControllerContext:
        """Dependencias mínimas que UpdateController necesita desde la ventana."""
        return UpdateControllerContext(
            parent=self,
            show_status=lambda message, timeout=0: self.statusBar().showMessage(message, timeout),
            close_window=self.close,
        )

    def _check_for_updates(self, force: bool, interactive: bool) -> None:
        """Ejecuta chequeo de updates delegando en UpdateController."""
        if self._shutdown_started:
            return
        self._update_controller.check_for_updates(
            self._update_controller_context(),
            force=force,
            interactive=interactive,
        )







    def _apply_pending_windows_update_on_exit(self) -> bool:
        """Aplica instalador pendiente usando UpdateController."""
        return self._update_controller.apply_pending_windows_update_on_exit(
            self._update_controller_context()
        )

    def _apply_pending_portable_update_on_exit(self) -> bool:
        """Aplica reemplazo portable pendiente usando UpdateController."""
        return self._update_controller.apply_pending_portable_update_on_exit(
            self._update_controller_context()
        )

    def _add_recent_file(self, filepath: str) -> None:
        """Método auxiliar para  add recent file."""
        self._document_controller.add_recent_file(self._recent_files_context(), filepath)

    def _update_recent_menu(self) -> None:
        """Método auxiliar para  update recent menu.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        if not hasattr(self, "recent_menu"):
            return
        self.recent_menu.clear()
        existing = [p for p in self._recent_files if os.path.exists(p)]
        self._recent_files = existing
        if not existing:
            empty = QAction("Sin recientes", self)
            empty.setEnabled(False)
            self.recent_menu.addAction(empty)
            return
        for path in existing:
            action = QAction(path, self)
            action.triggered.connect(lambda checked=False, p=path: self._open_recent_file(p))
            self.recent_menu.addAction(action)

    def _open_recent_file(self, filepath: str) -> None:
        """Abre una entrada reciente usando el workflow desacoplado."""
        self._file_controller.open_recent_file(self._file_workflow_context(), filepath)
    
    # -------------------------------------------------------------------------
    # File Menu Handlers
    # -------------------------------------------------------------------------
    def _on_file_new(self) -> None:
        """Create a new empty canvas."""
        canvas = self._create_document_tab(make_current=True)
        self._apply_toolbar_defaults_to_canvas(canvas)
        self._set_active_canvas(canvas)
        self._update_total_charge_indicator()
        self.statusBar().showMessage("Nuevo documento creado")
    
    def _on_file_open(self) -> None:
        """Open a molecule file (.cmsn, .mol or .cml)."""
        filepaths, _selected_filter = QFileDialog.getOpenFileNames(
            self,
            "Abrir archivo(s)",
            "",
            "Archivos de ChemUSON (*.cmsn);;Archivos MOL (*.mol);;Archivos CML (*.cml);;Todos los archivos (*.*)"
        )
        for filepath in filepaths:
            self._open_file_path(filepath)

    def _load_file_into_canvas(self, filepath: str, canvas: ChemusonCanvas) -> None:
        """Carga un archivo químico dentro de un canvas específico."""
        self._file_controller.load_file_into_canvas(filepath, canvas)

    @staticmethod
    def _read_autosave_metadata(filepath: str) -> Optional[dict]:
        """Lee metadatos mínimos de un autosave para la tabla de recuperación."""
        return RecoveryController.read_autosave_metadata(filepath)

    @staticmethod
    def _list_autosave_entries(directory: str) -> list[dict]:
        """Lista autosaves válidos de un directorio ordenados por fecha desc."""
        return RecoveryController.list_autosave_entries(directory)

    @staticmethod
    def _archive_autosave(path: str, autosave_dir: str) -> str:
        """Mueve un autosave a la carpeta `old` y devuelve su nueva ruta."""
        return RecoveryController.archive_autosave(path, autosave_dir)

    def _open_autosave_document(
        self,
        autosave_path: str,
        original_path: Optional[str] = None,
    ) -> bool:
        """Abre un autosave como pestaña nueva."""
        return self._recovery_controller.open_autosave_document(self, autosave_path, original_path)

    def _on_open_recovery_center(self) -> None:
        """Abre manualmente el centro de recuperación y archivos recientes."""
        self._recovery_controller.on_open_recovery_center(self)

    def _show_recovery_center(self, show_only_if_pending: bool = False) -> None:
        """Muestra diálogo con pendientes, recientes y recuperados."""
        self._recovery_controller.show_recovery_center(self, show_only_if_pending=show_only_if_pending)

    @staticmethod
    def check_autosaves(window: "ChemusonWindow") -> None:
        """Busca autosaves pendientes y abre el centro de recuperación al iniciar."""
        window._recovery_controller.check_autosaves(window)

    def _open_file_path(self, filepath: str) -> None:
        """Abre un archivo físico usando el workflow desacoplado."""
        self._file_controller.open_file_path(self._file_workflow_context(), filepath)

    def _on_file_save(self) -> None:
        """Guarda el documento activo usando el workflow desacoplado."""
        self._file_controller.save_file(self._file_workflow_context())
    
    def _on_export(self, format: str) -> None:
        """Export the canvas in the specified format."""
        self._export_controller.export(self, format)

    def _on_review_double_bonds(self) -> None:
        """Confirma la geometría E/Z que un documento antiguo no declaraba."""
        from chemuson.gui.stereo_resolution import review_double_bonds

        review_double_bonds(self, self.canvas)

    def _on_export_mol(self) -> None:
        """Exporta el grafo molecular sin guardar/cambiar el documento completo."""
        self._file_controller.export_mol(self._file_workflow_context())

    def _confirm_discard_changes(self, canvas: ChemusonCanvas) -> bool:
        """Confirma descarte del canvas especificado."""
        return self._document_controller.confirm_discard_changes(
            self._document_discard_context(),
            canvas,
        )

    def _file_workflow_context(self) -> FileWorkflowContext:
        """Construye el contrato mínimo requerido por FileController."""
        return FileWorkflowContext(
            parent=self,
            canvas=self.canvas,
            tabs=self.tabs,
            tab_manager=self._tab_manager,
            create_document_tab=self._create_document_tab,
            apply_toolbar_defaults=self._apply_toolbar_defaults_to_canvas,
            set_active_canvas=self._set_active_canvas,
            before_canvas_discard=self._before_canvas_discard,
            add_recent_file=self._add_recent_file,
            refresh_recent_menu=self._update_recent_menu,
            update_total_charge_indicator=self._update_total_charge_indicator,
            show_status=lambda message: self.statusBar().showMessage(message),
        )

    def _recent_files_context(
        self,
        recent_files: Optional[list[str]] = None,
    ) -> RecentFilesContext:
        """Construye el contexto mínimo requerido por DocumentController para recientes."""
        return RecentFilesContext(
            settings=self._settings,
            recent_files=self._recent_files if recent_files is None else recent_files,
            persist_recent_files=self._save_recent_files,
            refresh_recent_menu=self._update_recent_menu,
        )

    def _document_tabs_context(self) -> DocumentTabsContext:
        """Contrato explícito para operaciones de pestañas/rutas."""
        return DocumentTabsContext(
            tab_manager=self._tab_manager,
            current_canvas=self.canvas,
            current_file_path_setter=self._set_current_file_path,
        )

    def _set_current_file_path(self, filepath: Optional[str]) -> None:
        self._current_file_path = filepath

    def _document_discard_context(self) -> DocumentDiscardContext:
        """Construye el contexto mínimo requerido para confirmar descarte."""
        return DocumentDiscardContext(
            parent=self,
            canvas=self.canvas,
            tab_manager=self._tab_manager,
            save_canvas=self._on_file_save,
            activate_canvas=self._set_active_canvas,
        )

    def closeEvent(self, event) -> None:
        """Confirma cierre y coordina la terminación segura de workers Qt."""
        if self._close_approved:
            if self._async_shutdown_complete:
                event.accept()
            else:
                event.ignore()
            return

        canvases = [
            canvas
            for i in range(self.tabs.count())
            if (canvas := self._canvas_from_tab_index(i)) is not None
        ]
        for canvas in canvases:
            if not self._confirm_discard_changes(canvas):
                event.ignore()
                return
        if not self._apply_pending_portable_update_on_exit():
            event.ignore()
            return
        if not self._apply_pending_windows_update_on_exit():
            event.ignore()
            return

        # Do not abandon work until all ordinary close decisions have passed.
        self._close_approved = True
        if self._begin_async_worker_shutdown():
            event.accept()
            return
        self.setEnabled(False)
        event.ignore()

    def _begin_async_worker_shutdown(self) -> bool:
        """Suppress new/late UI work and defer close until owned QThreads stop."""
        if self._shutdown_started:
            return self._async_shutdown_complete
        self._shutdown_started = True

        active_canvas = self._active_canvas_connected
        if active_canvas is not None:
            if not sip.isdeleted(active_canvas):
                self._disconnect_canvas_signals(active_canvas)
            self._active_canvas_connected = None

        properties_timer = getattr(self, "_properties_update_timer", None)
        if properties_timer is not None:
            properties_timer.stop()
        for autosave in getattr(self, "_canvas_autosave_managers", {}).values():
            autosave.stop()

        for controller_name in (
            "_molecular_assistant_controller",
            "_compchem3d_controller",
            "_template_controller",
        ):
            controller = getattr(self, controller_name, None)
            begin_shutdown = getattr(controller, "begin_shutdown", None)
            if callable(begin_shutdown):
                begin_shutdown()

        for canvas in self.findChildren(ChemusonCanvas):
            begin_shutdown = getattr(canvas, "begin_shutdown", None)
            if callable(begin_shutdown):
                begin_shutdown()

        dialogs_by_identity: dict[int, object] = {
            id(dialog): dialog
            for dialog in self.findChildren(MolecularAssistantDialog)
        }
        registries = (
            "_molecular_assistant_dialogs",
            "_molecular_assistant_results",
            "_molecular_assistant_identity_results",
            "_molecular_assistant_transform_jobs",
        )
        for job in getattr(self, "_molecular_assistant_dialogs", {}).values():
            if isinstance(job, tuple) and job:
                dialog = job[0]
                dialogs_by_identity[id(dialog)] = dialog
        job_ids = {
            job_id
            for registry_name in registries
            for job_id in getattr(self, registry_name, {})
        }
        for job_id in job_ids:
            self._cleanup_molecular_assistant_job(job_id)
        for dialog in dialogs_by_identity.values():
            if isinstance(dialog, QDialog) and not sip.isdeleted(dialog):
                dialog.close()
        for registry_name in registries:
            getattr(self, registry_name, {}).clear()

        for job_id, (thread, worker, progress) in tuple(
            getattr(self, "_name2structure_jobs", {}).items()
        ):
            if progress is not None:
                progress.close()
                progress.deleteLater()
                self._name2structure_jobs[job_id] = (thread, worker, None)

        self._async_shutdown_complete = self._track_running_shutdown_threads()
        return self._async_shutdown_complete

    def _track_running_shutdown_threads(self) -> bool:
        """Retain and observe every running QThread below this window."""
        for thread in (*self.findChildren(QThread), *ownerless_threads()):
            if thread in self._shutdown_threads:
                continue
            if not thread.isRunning():
                # Puede haber emitido ``finished`` y seguir destruyendo su worker.
                thread.wait()
                continue
            self._shutdown_threads.add(thread)
            thread.finished.connect(self._on_async_shutdown_thread_finished)
            thread.requestInterruption()
            if not thread.isRunning():
                thread.wait()
                self._shutdown_threads.discard(thread)
        self._async_shutdown_complete = not self._shutdown_threads
        return self._async_shutdown_complete

    def _on_async_shutdown_thread_finished(self) -> None:
        """Wait for final thread exit before allowing QObject owner teardown."""
        thread = self.sender()
        if isinstance(thread, QThread):
            thread.wait()
            self._shutdown_threads.discard(thread)
        if self._track_running_shutdown_threads():
            self.setEnabled(True)
            self.close()

    def changeEvent(self, event) -> None:
        """Método auxiliar para changeEvent.

        Args:
            event: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        if event.type() == QEvent.Type.ActivationChange and self.isActiveWindow():
            self.canvas.restore_text_edit_focus()
        super().changeEvent(event)
    
    # -------------------------------------------------------------------------
    # Edit Menu Handlers
    # -------------------------------------------------------------------------
    def _on_copy_as(self, format: str) -> None:
        """Copia la estructura en el formato solicitado usando FileController."""
        self._file_controller.copy_as(self._file_workflow_context(), format)
    
    def _on_preferences(self) -> None:
        """Open preferences dialog."""
        dialog = PreferencesDialog(
            self.canvas.state,
            self.canvas.drawing_style,
            current_theme=self.current_theme,
            update_settings=self._update_settings_payload(),
            naming_settings=self._naming_settings_payload(),
            parent=self,
        )
        dialog.preferences_changed.connect(self._apply_preferences)
        dialog.exec()

    def _on_style_dialog(self) -> None:
        """Open drawing style dialog."""
        dialog = StyleDialog(
            self.canvas.drawing_style,
            self.canvas.state.bond_length,
            self.canvas.state.label_font_size,
            self.canvas.state.numbering_font_size,
            self,
        )
        if dialog.exec() == QDialog.DialogCode.Accepted:
            result = dialog.selected_dimensions()
            self.canvas.apply_document_dimensions(
                style=result["style"],
                label_font_size=result["label_font_size"],
                numbering_font_size=result["numbering_font_size"],
                scale_existing=result["scale_existing"],
                scale_factor=result["scale_factor"],
            )

    def _apply_preferences(self, prefs: dict) -> None:
        """Aplica preferences.

        Args:
            prefs: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.state.show_implicit_carbons = prefs.get("show_carbons", False)
        self.canvas.state.show_implicit_hydrogens = prefs.get("show_hydrogens", False)
        self.canvas.state.use_aromatic_circles = prefs.get("aromatic_circles", False)
        bond_caps = prefs.get("bond_caps")
        theme = str(prefs.get("theme", self.current_theme)).strip().lower()
        if theme not in ("light", "dark", "system"):
            theme = "light"
        if bond_caps:
            self._apply_bond_caps(bond_caps)
        if theme != self.current_theme:
            self.current_theme = theme
            self._apply_theme()
            save_ui_preferences(
                self._settings,
                UiPreferences(
                    theme=theme,
                    show_menu_bar=self._show_menu_bar,
                    show_main_toolbar=self._show_main_toolbar,
                ),
            )

        self.action_show_carbons.setChecked(self.canvas.state.show_implicit_carbons)
        self.action_show_hydrogens.setChecked(self.canvas.state.show_implicit_hydrogens)
        self.action_aromatic_circles.setChecked(self.canvas.state.use_aromatic_circles)

        self.canvas.refresh_atom_visibility()
        self.canvas.refresh_aromatic_circles()
        self._sync_label_menu_state()

        if bond_caps:
            self.appearance_dock.set_bond_caps(bond_caps)

        self._update_controller.apply_preferences(prefs)
        self._update_settings = self._update_controller.settings

        advanced_enabled = self._setting_bool(
            prefs.get("name_advanced_enabled", self.canvas.name_advanced_enabled),
            self.canvas.name_advanced_enabled,
        )
        rdkit_isolated = self._setting_bool(
            prefs.get("name_rdkit_isolated", self.canvas.name_rdkit_isolated),
            self.canvas.name_rdkit_isolated,
        )
        self.canvas.name_advanced_enabled = bool(advanced_enabled)
        self.canvas.name_rdkit_isolated = bool(rdkit_isolated)
        self._name_advanced_default = bool(advanced_enabled)
        self._name_rdkit_isolated_default = bool(rdkit_isolated)
        self._save_naming_preferences()
        self._update_iupac_name_indicator()

    def _apply_appearance_settings(self, prefs: dict) -> None:
        """Aplica preferencias visuales del documento."""
        self._view_controller.apply_appearance_settings(self, prefs)

    def _apply_bond_caps(self, bond_caps: str) -> None:
        """Compatibilidad para aplicar estilo de terminación de enlace."""
        self._view_controller.apply_bond_caps(self, bond_caps)
    
    # -------------------------------------------------------------------------
    # View Menu Handlers
    # -------------------------------------------------------------------------
    def _on_toggle_numbering(self, checked: bool) -> None:
        self._view_controller.on_toggle_numbering(self, checked)

    def _on_set_numbering_mode(self, mode: str) -> None:
        self._view_controller.on_set_numbering_mode(self, mode)

    def _on_recalculate_numbering(self) -> None:
        self._view_controller.on_recalculate_numbering(self)

    def _on_toggle_numbering_export(self, checked: bool) -> None:
        self._view_controller.on_toggle_numbering_export(self, checked)

    def _on_toggle_carbons(self, checked: bool) -> None:
        self._view_controller.on_toggle_carbons(self, checked)
    
    def _on_toggle_hydrogens(self, checked: bool) -> None:
        self._view_controller.on_toggle_hydrogens(self, checked)
    
    def _on_toggle_aromatic_circles(self, checked: bool) -> None:
        self._view_controller.on_toggle_aromatic_circles(self, checked)

    def _on_toggle_rules(self, checked: bool) -> None:
        self._view_controller.on_toggle_rules(self, checked)

    def _on_toggle_crosshair(self, checked: bool) -> None:
        self._view_controller.on_toggle_crosshair(self, checked)
    
    def _on_zoom_in(self) -> None:
        self._view_controller.on_zoom_in(self)
    
    def _on_zoom_out(self) -> None:
        self._view_controller.on_zoom_out(self)
    
    def _on_zoom_reset(self) -> None:
        self._view_controller.on_zoom_reset(self)

    def _on_rotate_selection(self, angle_deg: float) -> None:
        """Maneja rotate selection.

        Args:
            angle_deg: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.rotate_selection_degrees(angle_deg)

    def _on_flip_horizontal(self) -> None:
        """Maneja flip horizontal.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.flip_selection_horizontal()

    def _on_flip_vertical(self) -> None:
        """Maneja flip vertical.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.flip_selection_vertical()

    def _on_rotate_branch(self, angle_deg: float) -> None:
        """Gira la rama menor del enlace seleccionado con snap químico."""
        self.canvas.rotate_selected_branch_degrees(angle_deg)

    def _on_invert_branch(self) -> None:
        """Invierte 180° la rama menor del enlace seleccionado."""
        self.canvas.invert_selected_branch()

    def _on_auto_arrange_branch(self) -> None:
        """Autoacomoda la rama menor del enlace seleccionado."""
        self.canvas.auto_arrange_selected_branch()

    def _selected_single_atom_id(self) -> Optional[int]:
        """Devuelve el único átomo seleccionado si existe y es válido."""
        atom_ids = [
            atom_id
            for atom_id in self.canvas.state.selected_atoms
            if atom_id in self.canvas.model.atoms
        ]
        if self.canvas.state.selected_bonds or len(atom_ids) != 1:
            return None
        return int(atom_ids[0])

    def _sync_fragment_pivot_actions(self) -> None:
        """Sincroniza acciones del menú de rotación de fragmentos."""
        pivot_atom_id = self.canvas.fragment_pivot_atom_id()
        selected_atom_id = self._selected_single_atom_id()
        has_transform_selection = bool(
            self.canvas.state.selected_atoms or self.canvas.state.selected_bonds
        )

        if selected_atom_id is None:
            self.action_fragment_pivot_set.setText("Definir átomo pivote desde selección")
        else:
            atom = self.canvas.model.get_atom(selected_atom_id)
            self.action_fragment_pivot_set.setText(
                f"Usar átomo {selected_atom_id} ({atom.element}) como pivote"
            )

        if pivot_atom_id is None:
            self.action_fragment_pivot_clear.setText("Limpiar átomo pivote")
            if hasattr(self, "fragment_rotate_menu"):
                self.fragment_rotate_menu.setTitle("Fragmento con pivote")
        else:
            atom = self.canvas.model.get_atom(pivot_atom_id)
            self.action_fragment_pivot_clear.setText(
                f"Limpiar pivote (átomo {pivot_atom_id}, {atom.element})"
            )
            if hasattr(self, "fragment_rotate_menu"):
                self.fragment_rotate_menu.setTitle(
                    f"Fragmento con pivote (átomo {pivot_atom_id})"
                )

        self.action_fragment_pivot_set.setEnabled(selected_atom_id is not None)
        self.action_fragment_pivot_clear.setEnabled(pivot_atom_id is not None)
        can_rotate = pivot_atom_id is not None and has_transform_selection
        self.action_fragment_rotate_minus.setEnabled(can_rotate)
        self.action_fragment_rotate_plus.setEnabled(can_rotate)
        self.action_fragment_invert.setEnabled(can_rotate)

    def _on_set_fragment_pivot(self) -> None:
        """Usa el átomo seleccionado como pivote para rotar fragmentos."""
        atom_id = self._selected_single_atom_id()
        if atom_id is None:
            self.canvas._show_status_message(
                "Selecciona un solo átomo para definir el pivote del fragmento."
            )
            self._sync_fragment_pivot_actions()
            return
        self.canvas.set_fragment_pivot_atom(atom_id)
        self._sync_fragment_pivot_actions()

    def _on_clear_fragment_pivot(self) -> None:
        """Limpia el pivote activo de rotación de fragmentos."""
        self.canvas.set_fragment_pivot_atom(None)
        self._sync_fragment_pivot_actions()

    def _on_rotate_fragment(self, angle_deg: float) -> None:
        """Gira el fragmento seleccionado alrededor del pivote activo."""
        self.canvas.rotate_selected_fragment_around_pivot(angle_deg)
        self._sync_fragment_pivot_actions()

    def _on_invert_fragment(self) -> None:
        """Invierte 180° el fragmento seleccionado alrededor del pivote activo."""
        self._on_rotate_fragment(180.0)

    def _on_bond_thickness_up(self) -> None:
        """Maneja bond thickness up.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.increase_selected_bond_thickness()

    def _on_bond_thickness_down(self) -> None:
        """Maneja bond thickness down.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.decrease_selected_bond_thickness()

    def _on_bond_thickness_reset(self) -> None:
        """Maneja bond thickness reset.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.reset_selected_bond_thickness()

    # -------------------------------------------------------------------------
    # Text Menu Handlers
    # -------------------------------------------------------------------------
    def _sync_label_menu_state(self) -> None:
        self._text_format_controller.sync_label_menu_state(self)

    def _on_label_font(self) -> None:
        self._text_format_controller.on_label_font(self)

    def _on_label_font_size_dialog(self) -> None:
        self._text_format_controller.on_label_font_size_dialog(self)

    def _on_label_bold(self, checked: bool) -> None:
        self._text_format_controller.on_label_bold(self, checked)

    def _on_label_italic(self, checked: bool) -> None:
        self._text_format_controller.on_label_italic(self, checked)

    def _on_label_underline(self, checked: bool) -> None:
        self._text_format_controller.on_label_underline(self, checked)

    def _on_label_font_size(self, delta: float) -> None:
        self._text_format_controller.on_label_font_size(self, delta)

    def _set_canvas_size(self, width: int, height: int) -> None:
        self._view_controller.set_canvas_size(self, width, height)

    def _on_canvas_custom_size(self) -> None:
        self._view_controller.open_canvas_custom_size_dialog(self)

    def _on_label_subscript(self) -> None:
        self._text_format_controller.on_label_subscript(self)

    def _on_label_superscript(self) -> None:
        self._text_format_controller.on_label_superscript(self)

    def _on_label_color_mode(self, use_element_colors: bool) -> None:
        self._text_format_controller.on_label_color_mode(self, use_element_colors)
    
    # -------------------------------------------------------------------------
    # Structure Menu Handlers
    # -------------------------------------------------------------------------
    _coords_center = staticmethod(coords_center)
    _average_bond_length = staticmethod(average_bond_length)
    _rescale_coords_to_bond_length = staticmethod(rescale_coords_to_bond_length)
    _align_coords_to_reference = staticmethod(align_coords_to_reference)
    _project_missing_hydrogen_coords = staticmethod(
        project_missing_hydrogen_coords
    )

    def _on_clean_2d(self) -> None:
        """Maneja clean 2d."""
        self._run_clean_2d(
            step_ratio=0.35,
            fallback_iterations=30,
            status_suffix="(rápida)",
            mode="quick",
        )

    def _on_clean_2d_full(self) -> None:
        """Maneja clean 2d full.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self._run_clean_2d(
            step_ratio=1.0,
            fallback_iterations=200,
            status_suffix="(1 paso)",
            mode="quick",
        )

    def _on_clean_2d_publication(self) -> None:
        """Ejecuta limpieza 2D con pulido más agresivo para publicación."""
        self._run_clean_2d(
            step_ratio=1.0,
            fallback_iterations=260,
            status_suffix="(publicación)",
            mode="publication",
        )

    def _on_clean_2d_propose(self) -> None:
        """Propone una geometría 2D alternativa sin cambiar la química."""
        self._run_clean_2d(
            step_ratio=1.0,
            fallback_iterations=200,
            status_suffix="(alternativa)",
            mode="propose",
        )

    def _on_validate_structure(self) -> None:
        """Ejecuta validación química detallada sobre el documento activo."""
        issues = self._validation_controller.issues_for_canvas(self.canvas)
        errors = sorted(issues)
        try:
            self.canvas._validation_issues = dict(issues)
            self.canvas._validation_error_order = list(errors)
            self.canvas.show_valence_errors(errors, issues=issues)
        except Exception:
            pass
        self._refresh_validation_dock(issues)
        if hasattr(self, "side_panel"):
            self.side_panel.show_page("validation")
        if errors:
            self.statusBar().showMessage(
                f"Validación: {len(errors)} error(es) de valencia. Use F8 para navegar.",
                9000,
            )
        else:
            self.statusBar().showMessage("Validación: sin errores de valencia.", 7000)

    def _on_navigate_validation_issue(self, step: int) -> None:
        """Navega al siguiente/anterior diagnóstico de valencia."""
        issue = self.canvas.navigate_validation_issue(step)
        issues = self.canvas.current_validation_issues()
        self._refresh_validation_dock(issues)
        atom_id = getattr(issue, "atom_id", None)
        if atom_id is not None and hasattr(self, "validation_dock"):
            self.validation_dock.select_atom(int(atom_id))
            if hasattr(self, "side_panel"):
                self.side_panel.show_page("validation")

    def _on_set_polymer_repeat_label(self) -> None:
        """Asigna etiqueta n/x/etc. a los corchetes seleccionados."""
        brackets = self.canvas._selected_bracket_items()
        if not brackets:
            QMessageBox.information(
                self,
                "Repetición de polímero",
                "Selecciona uno o más corchetes antes de definir la repetición.",
            )
            return
        current = brackets[0].repeat_label() if hasattr(brackets[0], "repeat_label") else "n"
        label, ok = QInputDialog.getText(
            self,
            "Repetición de polímero",
            "Etiqueta de repetición (por ejemplo n, x, m):",
            text=current or "n",
        )
        if not ok:
            return
        from chemuson.gui.commands import ChangeBracketRepeatLabelCommand

        self.canvas.undo_stack.push(ChangeBracketRepeatLabelCommand(self.canvas, brackets, label))
        self.statusBar().showMessage("Repetición de polímero actualizada.", 5000)

    def _on_set_r_group_substituents(self) -> None:
        """Asigna una lista semántica de sustituyentes a átomos R/Rn."""
        from chemuson.markush import sanitize_r_group_substituents
        from chemuson.gui.commands import ChangeRGroupSubstituentsCommand

        atom_ids = [
            atom_id
            for atom_id in sorted(getattr(self.canvas.state, "selected_atoms", set()))
            if atom_id in self.canvas.model.atoms
            and str(self.canvas.model.atoms[atom_id].element).startswith("R")
        ]
        if not atom_ids:
            QMessageBox.information(
                self,
                "Sustituyentes R",
                "Selecciona uno o más átomos R/R1/R2 antes de definir sustituyentes.",
            )
            return
        current = ", ".join(getattr(self.canvas.model.atoms[atom_ids[0]], "r_group_substituents", ()) or ())
        text, ok = QInputDialog.getText(
            self,
            "Sustituyentes R",
            "Sustituyentes permitidos separados por coma (ej. Me, Et, Ph):",
            text=current,
        )
        if not ok:
            return
        values = sanitize_r_group_substituents(text)
        self.canvas.undo_stack.push(ChangeRGroupSubstituentsCommand(self.canvas.model, atom_ids, values))
        self.statusBar().showMessage("Sustituyentes R actualizados.", 5000)

    def _run_clean_2d(
        self,
        step_ratio: float,
        fallback_iterations: int,
        status_suffix: str,
        mode: str = "quick",
    ) -> None:
        """Clean 2D coordinates using RDKit or fallback."""
        self._clean2d_controller.run_clean_2d(
            self,
            step_ratio,
            fallback_iterations,
            status_suffix,
            mode=mode,
        )

    def _insert_template(self, label: str, graph) -> None:
        """Método auxiliar para  insert template.

        Args:
            label: Descripción del parámetro.
            graph: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.begin_template_insert_mode(graph, label)
        self.statusBar().showMessage(
            f"Plantilla '{label}' lista. Haz clic para colocar; clic sobre átomo para conectar."
        )

    def _refresh_template_views(self) -> None:
        """Sincroniza menú y dock con la biblioteca de plantillas.

        Fase 7: también resincroniza el registro de la paleta de comandos
        (``_refresh_command_registry_templates``), de modo que la paleta nunca
        presente plantillas eliminadas ni omita plantillas nuevas aunque esté
        abierta cuando cambia la biblioteca. El menú (``templates_menu``) sigue
        siendo la fuente de verdad; no se toca ``TemplateLibrary`` ni química.
        """
        self._template_browser.refresh_template_views(self._template_browser_context())
        self._refresh_command_registry_templates()

    def _refresh_templates_menu(self) -> None:
        """Construye menú dinámico de plantillas por categoría."""
        self._template_browser.refresh_templates_menu(self._template_browser_context())

    def _start_template_insert_by_id(self, template_id: str, *, place_now: bool = False) -> None:
        """Carga plantilla desde biblioteca e inicia inserción."""
        self._template_controller.start_template_insert_by_id(
            self._template_controller_context(),
            template_id,
            place_now=place_now,
        )

    def _on_template_selected_from_gallery(self, payload: dict) -> None:
        """Maneja selección de plantilla desde el dock lateral."""
        template_id = str(payload.get("id", "")).strip()
        if not template_id:
            return
        self._start_template_insert_by_id(template_id)

    def _prompt_template_destination(self) -> Optional[tuple[str, str]]:
        """Solicita nombre y categoría para guardar plantilla."""
        return self._template_controller.prompt_template_destination(
            self._template_controller_context()
        )

    def _on_save_template(self) -> None:
        """Guarda selección (o molécula completa) como plantilla reusable."""
        self._template_controller.on_save_template(self._template_controller_context())

    def _on_new_template_category(self) -> None:
        """Crea categoría personalizada de plantillas."""
        self._template_controller.on_new_template_category(self._template_controller_context())

    def _on_rename_template_category(self, old_name: str) -> None:
        """Renombra una categoría existente."""
        self._template_controller.on_rename_template_category(
            self._template_controller_context(),
            old_name,
        )

    def _on_delete_template_category(self, name: str) -> None:
        """Elimina una categoría y conserva sus plantillas en categoría de respaldo."""
        self._template_controller.on_delete_template_category(
            self._template_controller_context(),
            name,
        )

    def _on_rename_template(self, template_id: str) -> None:
        """Renombra plantilla individual."""
        self._template_controller.on_rename_template(
            self._template_controller_context(),
            template_id,
        )

    def _on_delete_template(self, template_id: str) -> None:
        """Elimina plantilla de la biblioteca."""
        self._template_controller.on_delete_template(
            self._template_controller_context(),
            template_id,
        )

    def _on_import_template_library(self) -> None:
        """Importa bibliotecas de plantillas desde JSON."""
        self._template_controller.on_import_template_library(
            self._template_controller_context()
        )

    def _on_export_template_library(self) -> None:
        """Exporta biblioteca de plantillas a JSON."""
        self._template_controller.on_export_template_library(
            self._template_controller_context()
        )

    def _insert_template_from_file(self, filepath: str) -> None:
        """Carga e inserta una plantilla legada en formato MOL."""
        self._template_browser.insert_template_from_file(
            self._template_browser_context(),
            filepath,
        )

    def _on_insert_linear_chain(self) -> None:
        """Maneja insert linear chain."""
        self._template_controller.on_insert_linear_chain(
            self._template_controller_context()
        )

    def _on_import_smiles(self) -> None:
        """Import a molecule from a SMILES string."""
        self._template_controller.on_import_smiles(self._template_controller_context())

    def _on_ai_molecular_assistant(self) -> None:
        """Abre el flujo modeless para generar una molécula nueva."""
        self._open_molecular_assistant_dialog()

    def _on_ai_molecular_transform(self) -> None:
        """Abre una transformación IA sólo para una molécula completa seleccionada."""
        if self._shutdown_started:
            return
        transform_context = self._capture_selected_molecule_for_ai_transform()
        if transform_context is None:
            self.statusBar().showMessage(
                "Selecciona todos los átomos de una sola molécula conectada para transformarla.",
                7000,
            )
            return
        self._open_molecular_assistant_dialog(transform_context)

    @staticmethod
    def _assistant_graph_signature(graph: MolGraph) -> tuple:
        """Capture every Atom/Bond dataclass field for stale-source validation."""
        atoms = tuple(
            (
                atom_id,
                tuple(getattr(atom, item.name) for item in fields(atom)),
            )
            for atom_id, atom in sorted(graph.atoms.items())
        )
        bonds = tuple(
            (
                bond_id,
                tuple(getattr(bond, item.name) for item in fields(bond)),
            )
            for bond_id, bond in sorted(graph.bonds.items())
        )
        return atoms, bonds

    @staticmethod
    def _build_assistant_component_graph(
        canvas: ChemusonCanvas,
        atom_ids: set[int],
    ) -> MolGraph:
        """Deep-copy a component without selection-copy metadata omissions."""
        graph = MolGraph()
        graph.atoms = {
            atom_id: copy.deepcopy(atom)
            for atom_id, atom in canvas.model.atoms.items()
            if atom_id in atom_ids
        }
        graph.bonds = {
            bond_id: copy.deepcopy(bond)
            for bond_id, bond in canvas.model.bonds.items()
            if bond.a1_id in atom_ids and bond.a2_id in atom_ids
        }
        graph._next_atom_id = max(atom_ids, default=0) + 1
        graph._next_bond_id = max(graph.bonds, default=0) + 1
        return graph

    def _capture_selected_molecule_for_ai_transform(
        self,
    ) -> _MolecularAssistantTransformContext | None:
        canvas = self.canvas
        selected_atom_ids = set(canvas.state.selected_atoms)
        if (
            not selected_atom_ids
            or not selected_atom_ids.issubset(canvas.model.atoms)
        ):
            return None
        component_atom_ids = canvas._connected_component_atom_ids(
            min(selected_atom_ids)
        )
        if component_atom_ids != selected_atom_ids:
            return None
        for bond_id in canvas.state.selected_bonds:
            bond = canvas.model.bonds.get(bond_id)
            if (
                bond is None
                or bond.a1_id not in selected_atom_ids
                or bond.a2_id not in selected_atom_ids
            ):
                return None

        source_graph = self._build_assistant_component_graph(canvas, selected_atom_ids)
        if not source_graph.atoms:
            return None
        xs = [atom.x for atom in source_graph.atoms.values()]
        ys = [atom.y for atom in source_graph.atoms.values()]
        return _MolecularAssistantTransformContext(
            canvas=canvas,
            atom_ids=frozenset(selected_atom_ids),
            source_graph=source_graph,
            source_signature=self._assistant_graph_signature(source_graph),
            target_center=QPointF(
                (min(xs) + max(xs)) / 2.0,
                (min(ys) + max(ys)) / 2.0,
            ),
        )

    def _is_current_ai_transform_source(
        self,
        context: _MolecularAssistantTransformContext,
    ) -> bool:
        canvas = context.canvas
        if self.canvas is not canvas or self.tabs.indexOf(canvas) < 0:
            return False
        atom_ids = set(context.atom_ids)
        if not atom_ids or not atom_ids.issubset(canvas.model.atoms):
            return False
        if set(canvas.state.selected_atoms) != atom_ids:
            return False
        if canvas._connected_component_atom_ids(min(atom_ids)) != atom_ids:
            return False
        for bond_id in canvas.state.selected_bonds:
            bond = canvas.model.bonds.get(bond_id)
            if (
                bond is None
                or bond.a1_id not in atom_ids
                or bond.a2_id not in atom_ids
            ):
                return False
        current_graph = self._build_assistant_component_graph(canvas, atom_ids)
        return (
            self._assistant_graph_signature(current_graph) == context.source_signature
        )

    def _open_molecular_assistant_dialog(
        self,
        transform_context: _MolecularAssistantTransformContext | None = None,
    ) -> None:
        if self._shutdown_started:
            return
        profiles = self._molecular_assistant_controller.provider_profiles
        profile_preferences = {
            profile.profile_id: {
                "base_url": saved.base_url,
                "model": saved.model,
                "timeout_s": saved.timeout_s,
                "supports_json_output": saved.supports_json_output,
                "max_tokens": saved.max_tokens,
            }
            for profile in profiles
            for saved in (
                load_ai_provider_preferences(
                    self._settings,
                    profile.profile_id,
                    default_base_url=profile.default_base_url,
                ),
            )
        }
        assistant_preferences = load_molecular_assistant_preferences(self._settings)
        dialog = MolecularAssistantDialog(
            self,
            profiles=profiles,
            transform_mode=transform_context is not None,
            profile_preferences=profile_preferences,
            resolution_method=(
                "ai" if transform_context is not None else assistant_preferences.resolution_method
            ),
            allow_external_reference=assistant_preferences.allow_external_reference,
        )

        def start_requested_generation(
            description: str,
            provider_id: str,
            base_url: str,
            model: str,
            api_key: str,
            json_output: bool,
            timeout_s: int,
            max_tokens: int,
        ) -> None:
            self._start_molecular_assistant_job(
                dialog,
                description,
                provider_id,
                base_url,
                model,
                api_key,
                json_output,
                timeout_s,
                max_tokens,
                transform_context=transform_context,
                resolution_method=dialog.resolution_method,
                allow_external_reference=dialog.allow_external_reference,
            )

        dialog.generation_requested.connect(start_requested_generation)
        dialog.insert_requested.connect(
            lambda d=dialog: self._insert_molecular_assistant_result(d)
        )
        dialog.insert_variant_requested.connect(
            lambda d=dialog: self._insert_molecular_assistant_result(
                d,
                as_variant=True,
            )
        )
        dialog.use_ai_proposal_requested.connect(
            lambda d=dialog: self._insert_molecular_assistant_result(d, candidate="ai")
        )
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    def _register_molecular_assistant_dialog_job(
        self,
        dialog: MolecularAssistantDialog,
        job_id: int,
        target_canvas: ChemusonCanvas,
        *,
        transform_context: _MolecularAssistantTransformContext | None = None,
    ) -> None:
        """Associate one dialog job and bind lifetime cleanup to its stable ID."""
        job_id = int(job_id)
        dialog.set_job_id(job_id)
        self._molecular_assistant_dialogs[job_id] = (dialog, target_canvas)
        if transform_context is not None:
            self._molecular_assistant_transform_jobs[job_id] = transform_context
        dialog.finished.connect(
            lambda _result, stable_job_id=job_id: self._on_molecular_assistant_dialog_finished(
                stable_job_id
            )
        )
        dialog.destroyed.connect(
            lambda *_args, stable_job_id=job_id: self._cleanup_molecular_assistant_job(
                stable_job_id
            )
        )

    def _start_molecular_assistant_job(
        self,
        dialog: MolecularAssistantDialog,
        description: str,
        provider_id: str,
        base_url: str,
        model: str,
        api_key: str,
        supports_json_output: bool,
        timeout_s: int = 60,
        max_tokens: int = 4096,
        *,
        transform_context: _MolecularAssistantTransformContext | None = None,
        resolution_method: str | None = None,
        allow_external_reference: bool | None = None,
        identity_enabled: bool | None = None,
        identity_allow_network: bool | None = None,
    ) -> None:
        """Start a provider request without blocking the GUI event loop."""
        if self._shutdown_started:
            return
        source_graph = (
            transform_context.source_graph if transform_context is not None else None
        )
        if resolution_method is None:
            resolution_method = "ai" if identity_enabled is False else "ai_reference"
        if allow_external_reference is None:
            allow_external_reference = identity_allow_network is True
        if transform_context is not None:
            resolution_method = "ai"
            allow_external_reference = False
        job_id = self._molecular_assistant_controller.start_job(
            description,
            base_url=base_url,
            model=model,
            api_key=api_key,
            supports_json_output=supports_json_output,
            provider_id=provider_id,
            timeout_s=timeout_s,
            max_tokens=max_tokens,
            source_graph=source_graph,
            resolution_method=resolution_method,
            allow_external_reference=allow_external_reference,
        )
        if job_id is None:
            dialog.show_configuration_error()
            return
        try:
            if resolution_method != "reference":
                save_ai_provider_preferences(
                    self._settings,
                    AIProviderPreferences(
                        profile_id=provider_id,
                        base_url=base_url,
                        model=model,
                        timeout_s=timeout_s,
                        supports_json_output=supports_json_output,
                        max_tokens=max_tokens,
                    ),
                )
            if transform_context is None:
                save_molecular_assistant_preferences(
                    self._settings,
                    MolecularAssistantPreferences(
                        resolution_method=resolution_method,
                        allow_external_reference=allow_external_reference,
                    ),
                )
            self._settings.sync()
        except (TypeError, ValueError):
            pass
        target_canvas = (
            transform_context.canvas if transform_context is not None else self.canvas
        )
        self._register_molecular_assistant_dialog_job(
            dialog,
            job_id,
            target_canvas,
            transform_context=transform_context,
        )
        dialog.clear_api_key()
        dialog.set_pending()
        self.statusBar().showMessage(
            "Resolviendo referencia química…" if resolution_method == "reference"
            else "Generando y validando estructura…",
            5000,
        )

    def _on_molecular_assistant_source_smiles_ready(
        self,
        job_id: int,
        source_smiles: str,
    ) -> None:
        job_id = int(job_id)
        if job_id not in self._molecular_assistant_dialogs:
            return
        context = self._molecular_assistant_transform_jobs.get(job_id)
        if context is not None:
            context.source_smiles = source_smiles

    def _on_molecular_assistant_identity_ready(
        self,
        job_id: int,
        identity: object,
    ) -> None:
        job_id = int(job_id)
        if job_id in self._molecular_assistant_dialogs:
            self._molecular_assistant_identity_results[job_id] = identity

    def _on_molecular_assistant_job_finished(self, job_id: int, result: object) -> None:
        """Present validated AI/reference candidates without mutating the canvas."""
        if self._shutdown_started:
            return
        job_id = int(job_id)
        job = self._molecular_assistant_dialogs.get(job_id)
        if job is None:
            return
        dialog, _target_canvas = job
        if sip.isdeleted(dialog):
            self._cleanup_molecular_assistant_job(job_id)
            return
        ai_result = getattr(result, "ai_result", None)
        if ai_result is None and hasattr(result, "proposed_smiles"):
            ai_result = result
        identity = self._molecular_assistant_identity_results.get(job_id)
        if identity is None:
            identity = getattr(result, "identity", None)
        status = getattr(result, "status", None)
        status_value = getattr(status, "value", str(status or "provider_error"))
        graph = getattr(result, "graph", None)
        reason_code = str(getattr(result, "reason_code", None) or "provider_error")
        if (
            status_value != "success"
            or graph is None
            or getattr(result, "validation_passed", None) is not True
        ):
            diagnostic = ai_result or result
            reference_candidate = getattr(result, "reference_result", None)
            reference_failure = (
                getattr(reference_candidate, "message", None)
                if reference_candidate is not None
                and getattr(reference_candidate, "graph", None) is None
                else None
            )
            dialog.show_failure(
                status_value,
                reason_code,
                structured_output_requested=bool(
                    getattr(diagnostic, "structured_output_requested", False)
                ),
                structured_output_native=getattr(diagnostic, "structured_output_native", None),
                structured_output_fallback_used=bool(
                    getattr(diagnostic, "structured_output_fallback_used", False)
                ),
                format_repair_used=bool(getattr(diagnostic, "format_repair_used", False)),
                format_repair_succeeded=getattr(diagnostic, "format_repair_succeeded", None),
                finish_reason=getattr(diagnostic, "finish_reason", None),
                completion_tokens=getattr(diagnostic, "completion_tokens", None),
                reasoning_tokens=getattr(diagnostic, "reasoning_tokens", None),
                reference_failure=reference_failure,
            )
            self.statusBar().showMessage(
                "No se obtuvo una estructura validada; revisa el detalle de la ventana.",
                7000,
            )
            self._cleanup_molecular_assistant_job(job_id)
            return
        transform_context = self._molecular_assistant_transform_jobs.get(job_id)
        source_smiles = None
        if transform_context is not None:
            source_smiles = transform_context.source_smiles
            if not source_smiles:
                dialog.show_failure("validation_error", "source_structure_unavailable")
                self._cleanup_molecular_assistant_job(job_id)
                return
        self._molecular_assistant_results[job_id] = result
        identity_status = getattr(identity, "status", "unverified")
        identity_status = getattr(identity_status, "value", str(identity_status))
        reference = getattr(result, "reference_result", None)
        reference_source = getattr(reference, "source", None)
        reference_name = (
            getattr(reference, "resolved_name", None)
            or getattr(reference, "query", None)
        )
        reference_smiles = getattr(reference, "smiles", None)
        reference_identifier = getattr(identity, "reference_identifier", None)
        if not reference_identifier and reference is not None and reference.graph is not None:
            reference_identifier = f"{reference_source}:{reference_name}"
        origin = getattr(result, "origin", None)
        origin = getattr(origin, "value", str(origin or "ai"))
        ai_smiles = getattr(ai_result, "proposed_smiles", None)
        is_reference_origin = origin == "reference"
        primary_smiles = (
            reference_smiles if is_reference_origin else ai_smiles
        ) or str(getattr(result, "proposed_smiles", "") or "")
        diagnostic = ai_result or result
        dialog.show_preview(
            provider_id=str(getattr(result, "provider_id", "unknown")),
            model_id=getattr(result, "model_id", None),
            smiles=primary_smiles,
            ai_smiles=ai_smiles,
            reference_smiles=(
                reference_smiles if identity_status == "mismatch" else None
            ),
            reference_source=reference_source,
            reference_resolved_name=reference_name,
            reference_from_cache=bool(getattr(reference, "from_cache", False)),
            structure_origin=origin,
            ai_failure_reason=getattr(result, "ai_failure_reason", None),
            source_smiles=source_smiles,
            identity_status=identity_status,
            identity_reason_code=getattr(identity, "reason_code", None),
            structured_output_requested=bool(
                getattr(diagnostic, "structured_output_requested", False)
            ),
            structured_output_native=getattr(diagnostic, "structured_output_native", None),
            structured_output_fallback_used=bool(
                getattr(diagnostic, "structured_output_fallback_used", False)
            ),
            format_repair_used=bool(getattr(diagnostic, "format_repair_used", False)),
            format_repair_succeeded=getattr(diagnostic, "format_repair_succeeded", None),
            requested_name=getattr(identity, "requested_name", None),
            reference_identifier=reference_identifier,
            completion_tokens=getattr(diagnostic, "completion_tokens", None),
            reasoning_tokens=getattr(diagnostic, "reasoning_tokens", None),
            ai_provider_id=getattr(ai_result, "provider_id", None),
            ai_model_id=getattr(ai_result, "model_id", None),
        )
        status_message = (
            "Transformación validada; revisa antes de reemplazar."
            if transform_context is not None
            else "Estructura validada; revisa la procedencia antes de insertar."
        )
        self.statusBar().showMessage(status_message, 7000)

    def _insert_molecular_assistant_result(
        self,
        dialog: MolecularAssistantDialog,
        *,
        as_variant: bool = False,
        candidate: str | None = None,
    ) -> None:
        """Insert the explicitly selected AI/reference candidate through normal undo."""
        if self._shutdown_started:
            return
        job_id = dialog.job_id
        if job_id is None:
            return
        job = self._molecular_assistant_dialogs.get(job_id)
        result = self._molecular_assistant_results.get(job_id)
        if job is None or result is None:
            return
        _request_dialog, target_canvas = job
        try:
            target_index = self.tabs.indexOf(target_canvas)
        except RuntimeError:
            target_index = -1
        if target_index < 0:
            dialog.show_insert_notice(
                "El documento original ya no está disponible; no se insertó la propuesta."
            )
            return
        if self.canvas is not target_canvas:
            dialog.show_insert_notice(
                "Activa el documento donde iniciaste la solicitud y confirma la operación de nuevo."
            )
            return
        if candidate is None:
            candidate = getattr(dialog, "_insert_candidate", None)
        if candidate is None:
            candidate = getattr(result, "default_candidate", "ai")
        graph_for_candidate = getattr(result, "graph_for_candidate", None)
        graph = (
            graph_for_candidate(candidate)
            if callable(graph_for_candidate)
            else getattr(result, "graph", None)
        )
        if graph is None:
            return
        transform_context = self._molecular_assistant_transform_jobs.get(job_id)
        if transform_context is not None:
            if not self._is_current_ai_transform_source(transform_context):
                dialog.show_insert_notice(
                    "La selección o la molécula original cambió; no se aplicaron cambios."
                )
                return
        identity = self._molecular_assistant_identity_results.get(job_id)
        identity_status = getattr(identity, "status", "unverified")
        identity_status = getattr(identity_status, "value", str(identity_status))
        if (
            candidate == "ai"
            and identity_status == "mismatch"
            and not self._confirm_molecular_identity_override(
                getattr(identity, "requested_name", None),
                getattr(identity, "reference_identifier", None),
            )
        ):
            dialog.show_insert_notice(
                "No se insertó: la identidad difiere de la referencia y no confirmaste el override."
            )
            return
        if transform_context is not None and as_variant:
            inserted_atom_ids = target_canvas._insert_molecular_variant(
                set(transform_context.atom_ids),
                graph,
            )
            if not inserted_atom_ids:
                dialog.show_insert_notice(
                    "No se pudo insertar la variante; la molécula original permanece intacta."
                )
                return
            dialog.accept()
            self.statusBar().showMessage(
                "Variante insertada; la molécula original se conservó. Puedes deshacer.",
                7000,
            )
            return
        if transform_context is not None:
            inserted_atom_ids = target_canvas._replace_molecular_component(
                set(transform_context.atom_ids),
                graph,
                transform_context.target_center,
            )
            if not inserted_atom_ids:
                dialog.show_insert_notice(
                    "No se pudo reemplazar la molécula; no se aplicaron cambios."
                )
                return
            dialog.accept()
            self.statusBar().showMessage(
                "Molécula transformada; puedes deshacer la operación.", 7000
            )
            return
        target_canvas._insert_molgraph(graph, select_inserted=True)
        origin_for_candidate = getattr(result, "origin_for_candidate", None)
        selected_origin = (
            origin_for_candidate(candidate)
            if callable(origin_for_candidate)
            else None
        )
        selected_origin = getattr(selected_origin, "value", str(selected_origin or "ai"))
        dialog.accept()
        reference = getattr(result, "reference_result", None)
        source_labels = {"pubchem": "PubChem", "offline-common": "local"}
        source_label = source_labels.get(getattr(reference, "source", ""), "química")
        resolved_name = str(
            getattr(reference, "resolved_name", "") or getattr(reference, "query", "") or ""
        )
        safe_name = "".join(
            char for char in resolved_name
            if char.isalnum() or char in " -.,()[]'"
        )[:96].strip()
        if candidate == "reference":
            subject = f" «{safe_name}»" if safe_name else ""
            message = f"Referencia {source_label}{subject} insertada; puedes deshacerla."
        elif selected_origin == "ai_mismatch_reference":
            message = f"Propuesta IA insertada con override explícito frente a {source_label}."
        elif selected_origin == "ai_verified_by_reference":
            message = f"Propuesta IA verificada con {source_label} e insertada; puedes deshacerla."
        else:
            message = "Estructura de IA insertada; puedes deshacerla."
        self.statusBar().showMessage(message, 7000)

    def _confirm_molecular_identity_override(
        self,
        requested_name: str | None,
        reference_identifier: str | None,
    ) -> bool:
        name = requested_name or "la molécula solicitada"
        reference = f"\nReferencia: {reference_identifier}" if reference_identifier else ""
        choice = QMessageBox.warning(
            self,
            "La identidad molecular no coincide",
            "La estructura propuesta es químicamente interpretable, pero no coincide "
            f"con la referencia disponible para {name}.{reference}\n\n"
            "¿Insertar de todos modos?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        return choice == QMessageBox.StandardButton.Yes

    def _cleanup_molecular_assistant_job(self, job_id: int) -> None:
        """Abandon and remove one assistant job without dereferencing its dialog."""
        job_id = int(job_id)
        registry_names = (
            "_molecular_assistant_dialogs",
            "_molecular_assistant_results",
            "_molecular_assistant_identity_results",
            "_molecular_assistant_transform_jobs",
        )
        registries = [
            getattr(self, name, None)
            for name in registry_names
        ]
        if not any(isinstance(registry, dict) and job_id in registry for registry in registries):
            return
        controller = getattr(self, "_molecular_assistant_controller", None)
        if controller is not None and not sip.isdeleted(controller):
            controller.abandon_job(job_id)
        for registry in registries:
            if isinstance(registry, dict):
                registry.pop(job_id, None)

    def _on_molecular_assistant_dialog_finished(self, job_id: int) -> None:
        """Clean up the completed dialog association using only its stable ID."""
        self._cleanup_molecular_assistant_job(job_id)

    def _on_name_to_structure(self) -> None:
        """Convierte nombre común/sistemático a estructura en worker."""
        if self._shutdown_started:
            return
        name, ok = QInputDialog.getText(
            self,
            "Nombre a estructura",
            "Nombre común o sistemático (recomendado en inglés):",
        )
        if not ok or not name.strip():
            return
        self._start_name_to_structure_job(name.strip())

    def _start_name_to_structure_job(self, query: str) -> int | None:
        """Inicia resolución Name->Structure no bloqueante."""
        if self._shutdown_started:
            return None
        job_id = int(getattr(self, "_next_name2structure_job_id", 1))
        self._next_name2structure_job_id = job_id + 1
        thread = QThread(self)
        worker = _NameToStructureWorker(job_id, query)
        worker.moveToThread(thread)
        retain_until_stopped(thread, self)
        progress = QProgressDialog(f"Resolviendo '{query}'...", "Cancelar", 0, 0, self)
        progress.setWindowTitle("Nombre a estructura")
        progress.setWindowModality(Qt.WindowModality.NonModal)
        progress.canceled.connect(lambda job_id=job_id: self._cancel_name_to_structure_job(job_id))
        progress.canceled.connect(thread.requestInterruption)
        thread.started.connect(worker.run)
        worker.finished.connect(self._on_name_to_structure_result)
        worker.finished.connect(thread.quit)
        worker.finished.connect(worker.deleteLater)
        thread.finished.connect(thread.deleteLater)
        self._name2structure_jobs[job_id] = (thread, worker, progress)
        progress.show()
        thread.start()
        self.statusBar().showMessage(f"Buscando estructura para '{query}'...", 5000)
        return job_id

    def _cancel_name_to_structure_job(self, job_id: int) -> None:
        """Marca una consulta Name->Structure como cancelada por el usuario."""
        self._cancelled_name2structure_jobs.add(int(job_id))

    def _on_name_to_structure_result(self, job_id: int, result: object, error: str) -> None:
        """Procesa resultado de Name->Structure y confirma inserción."""
        job = getattr(self, "_name2structure_jobs", {}).pop(int(job_id), None)
        if job is not None:
            _thread, _worker, progress = job
            if progress is not None and not self._shutdown_started:
                progress.close()
                progress.deleteLater()
        if self._shutdown_started:
            return
        if int(job_id) in getattr(self, "_cancelled_name2structure_jobs", set()):
            self._cancelled_name2structure_jobs.discard(int(job_id))
            self.statusBar().showMessage("Búsqueda Name→Structure cancelada.", 5000)
            return
        if error:
            QMessageBox.critical(
                self,
                "Error",
                f"No se pudo resolver el nombre:\n{error}",
            )
            return
        if result is None:
            QMessageBox.warning(self, "Nombre a estructura", "No se recibió resultado del conector.")
            return
        if not result.ok or result.graph is None:
            QMessageBox.warning(
                self,
                "Nombre a estructura",
                f"No se encontró estructura para '{result.query}'.\nFuente: {result.source}\nDetalle: {result.message}",
            )
            return
        if not self._confirm_name_to_structure_result(result):
            self.statusBar().showMessage("Inserción Name→Structure cancelada.", 5000)
            return
        self.canvas._insert_molgraph(result.graph, select_inserted=True)
        try:
            self.canvas.ensureVisible(self.canvas.scene.selectedItems()[0])
        except Exception:
            pass
        self.canvas._last_name_to_structure = self._name_to_structure_metadata(result)
        provenance = "cache" if result.from_cache else result.source
        label = result.resolved_name or result.query
        self.statusBar().showMessage(
            f"Estructura insertada desde {provenance}: {label} (confianza {result.confidence:.2f})",
            9000,
        )

    def _confirm_name_to_structure_result(self, result: object) -> bool:
        """Muestra procedencia/confianza antes de insertar la estructura."""
        provenance = "cache" if getattr(result, "from_cache", False) else getattr(result, "source", "")
        resolved = getattr(result, "resolved_name", "") or getattr(result, "query", "")
        text = (
            f"Consulta: {getattr(result, 'query', '')}\n"
            f"Nombre resuelto: {resolved}\n"
            f"Fuente: {provenance}\n"
            f"Confianza: {float(getattr(result, 'confidence', 0.0)):.2f}\n"
            f"SMILES: {getattr(result, 'smiles', '') or 'N/D'}\n\n"
            "¿Insertar esta estructura?"
        )
        choice = QMessageBox.question(
            self,
            "Confirmar Nombre a estructura",
            text,
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.Yes,
        )
        return choice == QMessageBox.StandardButton.Yes

    @staticmethod
    def _name_to_structure_metadata(result: object) -> dict[str, object]:
        """Metadata trazable de la última inserción Name->Structure."""
        return {
            "query": getattr(result, "query", ""),
            "resolved_name": getattr(result, "resolved_name", ""),
            "source": getattr(result, "source", ""),
            "from_cache": bool(getattr(result, "from_cache", False)),
            "confidence": float(getattr(result, "confidence", 0.0) or 0.0),
            "smiles": getattr(result, "smiles", ""),
        }

    def _on_export_smiles(self) -> None:
        """Export the current molecule as SMILES."""
        self._template_controller.on_export_smiles(self._template_controller_context())

    def _template_controller_context(self) -> TemplateControllerContext:
        """Construye el contexto mínimo requerido por TemplateController."""
        return TemplateControllerContext(
            parent=self,
            canvas=self.canvas,
            template_library=self.template_library,
            show_status=self.statusBar().showMessage,
            refresh_template_views=self._refresh_template_views,
            insert_template=self._insert_template,
        )

    def _template_browser_context(self) -> TemplateBrowserContext:
        """Dependencias de presentación/migración de plantillas."""
        return TemplateBrowserContext(
            parent=self,
            template_library=self.template_library,
            templates_menu=self.templates_menu,
            templates_dock=self.templates_dock,
            action_save_template=self.action_save_template,
            action_template_new_category=self.action_template_new_category,
            action_template_import_library=self.action_template_import_library,
            action_template_export_library=self.action_template_export_library,
            preview_cache=self._template_icon_cache,
            show_status=self.statusBar().showMessage,
            start_template_insert_by_id=self._start_template_insert_by_id,
            insert_template=self._insert_template,
            default_category_user=DEFAULT_CATEGORY_USER,
        )

    def _semantic_diagram_workflow_context(self) -> SemanticDiagramWorkflowContext:
        """Dependencias mínimas para editar/insertar diagramas semánticos."""
        return SemanticDiagramWorkflowContext(
            parent=self,
            canvas=self.canvas,
            visible_center=self._visible_canvas_center_scene_pos,
        )

    # -------------------------------------------------------------------------
    # Help Menu Handlers
    # -------------------------------------------------------------------------
    def _on_quick_start(self) -> None:
        """Show quick start dialog."""
        dialog = QuickStartDialog(self)
        dialog.exec()
    
    def _on_about(self) -> None:
        """Show about dialog."""
        version = get_app_version()
        QMessageBox.about(
            self,
            "Acerca de ChemUSON",
            "<h2>ChemUSON</h2>"
            "<p>Editor Molecular Libre</p>"
            f"<p>Versión {version}</p>"
            "<p>ChemUSON es un editor molecular libre y de código abierto para "
            "crear, editar, visualizar y analizar estructuras químicas, diagramas "
            "y anotaciones científicas.</p>"
        )
    
    # -------------------------------------------------------------------------
    # Toolbar Handlers
    # -------------------------------------------------------------------------
    def _handle_bond_palette(self, bond_spec: dict) -> None:
        """Método auxiliar para  handle bond palette.

        Args:
            bond_spec: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.set_active_bond(bond_spec)
        self._update_status("tool_bond")

    def _handle_ring_palette(self, ring_spec: dict) -> None:
        """Método auxiliar para  handle ring palette.

        Args:
            ring_spec: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.set_active_ring(ring_spec)
        self._update_status("tool_ring")

    def _handle_element_palette(self, element: str) -> None:
        """Método auxiliar para  handle element palette.

        Args:
            element: Descripción del parámetro.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        self.canvas.set_active_element(element)
        self._update_status("tool_atom")

    def _show_periodic_table(self) -> None:
        """Método auxiliar para  show periodic table.

        Returns:
            Resultado de la operación o None.

        Side Effects:
            Puede modificar el estado interno o la interfaz.
        """
        dialog = PeriodicTableDialog(self)
        dialog.element_selected.connect(self.toolbar.select_element)
        dialog.exec()
    
    def _update_status(self, tool_id: str) -> None:
        """Actualiza la barra de estado con la herramienta activa."""
        name = self._ui_builder.tool_status_label(self, tool_id)
        self.statusBar().showMessage(f"Herramienta: {name}")

    def _on_selection_changed(self, num_atoms: int, num_bonds: int, num_text: int, details: dict):
        """Handle selection change to update UI components."""
        self._set_text_selection_state(
            num_text == 1 and details.get("type") == "text"
        )
        self.inspector_dock.update_selection(num_atoms, num_bonds, num_text, details)
        self._update_total_charge_indicator()
        self._sync_fragment_pivot_actions()
        self._sync_clipboard_actions()
        self._sync_semantic_diagram_actions()
        if getattr(self, "_external_text_editor", None) is not None:
            return
        self.text_toolbar.set_opacity_percent(self.canvas.current_opacity_percent())
        
        # Sync Text Toolbar if a single text item is selected
        if num_text == 1 and details.get("type") == "text":
            font = details.get("font")
            settings = {
                "color": details.get("color"),
                "sub": details.get("sub"),
                "sup": details.get("sup")
            }
            self.text_toolbar.set_state(font, settings)

    def _sync_clipboard_actions(self) -> None:
        """Sincroniza Copiar/Pegar con la selección y el portapapeles activos."""
        if not hasattr(self, "action_copy") or not hasattr(self, "action_paste"):
            return
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            self.action_copy.setEnabled(False)
            self.action_paste.setEnabled(False)
            return
        self.action_copy.setEnabled(bool(canvas.has_copyable_selection()))
        self.action_cut.setEnabled(bool(canvas.has_copyable_selection()))
        self.action_paste.setEnabled(bool(canvas.can_paste_from_clipboard()))
        self.action_duplicate.setEnabled(bool(canvas.has_copyable_selection()))
        self.action_delete.setEnabled(bool(canvas.has_copyable_selection()))

    def _sync_semantic_diagram_actions(self) -> None:
        """Sincroniza la edición completa de diagramas semánticos con la selección."""
        if not hasattr(self, "action_edit_electronic_diagram"):
            return
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            self.action_edit_electronic_diagram.setEnabled(False)
            return
        self.action_edit_electronic_diagram.setEnabled(
            canvas.selected_semantic_diagram_item() is not None
        )

    def _update_total_charge_indicator(self) -> None:
        self._view_controller.update_total_charge_indicator(self)
