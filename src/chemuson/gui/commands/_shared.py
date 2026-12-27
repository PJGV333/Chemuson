"""Comandos de edición con soporte de deshacer/rehacer (QUndoCommand).

Este módulo centraliza operaciones de modificación del modelo/GUI
para integrarlas con la pila de undo/redo de Qt.
"""

from __future__ import annotations

from contextlib import contextmanager

from copy import deepcopy
from dataclasses import replace
from typing import Callable, Optional

from PyQt6.QtCore import QPointF
from PyQt6.QtGui import QUndoStack

from chemuson.core.model import BondStereo, BondStyle, MolGraph, bond_is_structural
from chemuson.gui.geom import angle_deg, angle_distance_deg, endpoint_from_angle_len

_IMPLICIT_ELEMENTS = {"C"}
_ANCHOR_UNSET = object()
_DONOR_UNSET = object()
_FLEX_CURVE_UNSET = object()
_SPHERE_STYLE_UNSET = object()
_BOND_LENGTH_UNSET = object()
_BOND_STROKE_UNSET = object()
_LABEL_SCALE_UNSET = object()
_OPACITY_UNSET = object()


def _default_is_explicit(element: str) -> bool:
    """Determina si un elemento debe mostrarse explícitamente por defecto."""
    return element not in _IMPLICIT_ELEMENTS


def _atom_degree(model: MolGraph, atom_id: int) -> int:
    """Calcula el grado estructural (sin enlaces intermoleculares) de un átomo."""
    degree_getter = getattr(model, "atom_degree", None)
    if callable(degree_getter):
        try:
            return int(degree_getter(atom_id))
        except Exception:
            pass
    return sum(
        1
        for bond in model.bonds.values()
        if bond_is_structural(bond) and (bond.a1_id == atom_id or bond.a2_id == atom_id)
    )


def _is_hidden_carbon_placeholder(model: MolGraph, atom_id: int) -> bool:
    """Indica si el átomo es un carbono implícito auto-generado sin semántica propia."""
    checker = getattr(model, "is_hidden_carbon_placeholder", None)
    if callable(checker):
        return bool(checker(atom_id))
    atom = model.atoms.get(atom_id)
    if atom is None:
        return False
    return atom.element == "C" and not atom.is_explicit


def _neighbor_angles_deg(model: MolGraph, atom_id: int) -> list[float]:
    """Devuelve los ángulos hacia los vecinos de un átomo."""
    anchor = model.get_atom(atom_id)
    origin = QPointF(anchor.x, anchor.y)
    angles: list[float] = []
    for bond in model.bonds.values():
        if not bond_is_structural(bond):
            continue
        if bond.a1_id == atom_id:
            other = model.get_atom(bond.a2_id)
        elif bond.a2_id == atom_id:
            other = model.get_atom(bond.a1_id)
        else:
            continue
        angles.append(angle_deg(origin, QPointF(other.x, other.y)))
    return angles


def _select_hydrogen_angles(existing_angles_deg: list[float], count: int) -> list[float]:
    """Selecciona ángulos base para colocar hidrógenos implícitos."""
    base_angles = [0.0, 120.0, 240.0]
    if count <= 0:
        return []
    if not existing_angles_deg:
        return base_angles[:count]

    def min_distance(angle: float) -> float:
        """Calcula la distancia mínima a los ángulos existentes."""
        return min(angle_distance_deg(angle, existing) for existing in existing_angles_deg)

    ordered = sorted(base_angles, key=min_distance, reverse=True)
    return ordered[:count]


def _bond_length_from_view(view) -> float:
    """Obtiene la longitud de enlace configurada desde la vista."""
    return getattr(getattr(view, "state", None), "bond_length", 40.0)


def _resolve_atom_label_spec(view, label: str) -> dict:
    """Normaliza etiquetas de UI a la especificación química persistente."""
    resolver = getattr(view, "resolve_atom_label_spec", None)
    if callable(resolver):
        try:
            spec = resolver(label)
            if isinstance(spec, dict):
                return spec
        except Exception:
            pass
    return {
        "element": label,
        "group_h_cap": None,
        "explicit_h": None,
        "no_implicit": False,
    }


def _validate_view_structure(view) -> None:
    """Dispara la validación visual si la vista la soporta."""
    requester = getattr(view, "request_structure_validation", None)
    if callable(requester):
        requester()
        return
    validator = getattr(view, "validate_structure", None)
    if callable(validator):
        validator()


def _remove_hydrogen_specs(model: MolGraph, view, specs: list[tuple[int, float, float, int]]) -> None:
    """Elimina hidrógenos y enlaces descritos por `specs` del modelo y la vista."""
    for _atom_id, _x, _y, bond_id in specs:
        if bond_id in model.bonds:
            model.remove_bond(bond_id)
            view.remove_bond_item(bond_id)
    for atom_id, _x, _y, _bond_id in specs:
        if atom_id in model.atoms:
            model.remove_atom(atom_id)
            view.remove_atom_item(atom_id)


def _readd_hydrogen_specs(
    model: MolGraph,
    view,
    anchor_id: int,
    specs: list[tuple[int, float, float, int]],
) -> None:
    """Recrea hidrógenos y enlaces a partir de `specs`."""
    for atom_id, x, y, _bond_id in specs:
        atom = model.add_atom("H", x, y, atom_id=atom_id, is_explicit=True)
        view.add_atom_item(atom)
    for atom_id, _x, _y, bond_id in specs:
        bond = model.add_bond(anchor_id, atom_id, bond_id=bond_id, style=BondStyle.PLAIN)
        view.add_bond_item(bond)


def _create_hydrogen_specs(
    model: MolGraph,
    view,
    anchor_id: int,
    angles_deg: list[float],
    bond_length: float,
) -> list[tuple[int, float, float, int]]:
    """Crea hidrógenos explícitos alrededor de un átomo ancla.

    Returns:
        Lista de especificaciones `(atom_id, x, y, bond_id)` creadas.
    """
    anchor = model.get_atom(anchor_id)
    origin = QPointF(anchor.x, anchor.y)
    specs: list[tuple[int, float, float, int]] = []
    for angle_deg_value in angles_deg:
        pos = endpoint_from_angle_len(origin, angle_deg_value, bond_length)
        atom = model.add_atom("H", pos.x(), pos.y(), is_explicit=True)
        view.add_atom_item(atom)
        bond = model.add_bond(anchor_id, atom.id, style=BondStyle.PLAIN)
        view.add_bond_item(bond)
        specs.append((atom.id, pos.x(), pos.y(), bond.id))
    return specs


def _collect_attached_hydrogens(
    model: MolGraph,
    atom_id: int,
) -> tuple[list, list]:
    """Recolecta hidrógenos unidos a un átomo para poder restaurarlos."""
    removed_atoms = []
    removed_bonds = []
    for bond in model.bonds.values():
        if bond.a1_id == atom_id:
            other_id = bond.a2_id
        elif bond.a2_id == atom_id:
            other_id = bond.a1_id
        else:
            continue
        other = model.atoms.get(other_id)
        if other is None or other.element != "H":
            continue
        if _atom_degree(model, other_id) != 1:
            continue
        removed_atoms.append(replace(other))
        removed_bonds.append(replace(bond))
    return removed_atoms, removed_bonds


class StereoSyncJournal:
    """Captura/restaura descriptores y limita el recálculo al dibujo cambiado.

    - `capture()`/`restore(state)`: snapshots exactos de `stereo_cip` y
      `stereo_ez` de todos los átomos/enlaces para que undo/redo/setIndex
      restauran los descriptores previos sin recalcular.
    - `begin()`/`sync()`: firmas por componente antes y después del comando;
      sólo se recalculan las componentes cuya estereoquímica cambió y que no
      estén protegidas (contradicciones pendientes de resolución). Un centro
      que pierde su última cuña propia pierde también su CIP; si está
      protegido, lo conserva y se avisa por `withheld_callback`.
    - `unverified` (el lienzo): guarda las moléculas cuyo recálculo falló. Se
      reintentan con la siguiente edición, en la misma derivación.
    """

    def __init__(
        self,
        model,
        protected_provider: Optional[Callable[[], set]] = None,
        withheld_callback: Optional[Callable[[set], None]] = None,
        unverified=None,
    ) -> None:
        self._model = model
        self._protected_provider = protected_provider
        self._withheld_callback = withheld_callback
        self._unverified = unverified
        self.clear()

    def capture(self):
        state = []
        for atom in self._model.atoms.values():
            state.append(("a", int(atom.id), getattr(atom, "stereo_cip", None)))
        for bond in self._model.bonds.values():
            state.append(("b", int(bond.id), getattr(bond, "stereo_ez", None)))
        return state

    def restore(self, state) -> None:
        for kind, entity_id, value in state:
            if kind == "a":
                atom = self._model.atoms.get(entity_id)
                if atom is not None:
                    atom.stereo_cip = value
            else:
                bond = self._model.bonds.get(entity_id)
                if bond is not None:
                    bond.stereo_ez = value

    def begin(self) -> None:
        from chemuson.chemio.stereo_sync import atoms_with_own_wedge

        self._before_signatures = self._signatures()
        self._before_owners = {
            atom_id
            for atom_id in atoms_with_own_wedge(self._model)
            if atom_id in self._model.atoms and self._model.atoms[atom_id].stereo_cip
        }
        # La protección se evalúa antes de editar: quitar la cuña puede hacer
        # indetectable la contradicción que protegía a la componente.
        self._before_protected = self._protected_atoms() if self._before_signatures else set()

    def _protected_atoms(self) -> set:
        if self._protected_provider is None:
            return set()
        try:
            return {atom_id for component in self._protected_provider() for atom_id in component}
        except Exception:
            return set()

    def _release_centers(self, owners: set, before_protected: set) -> None:
        """Aplica la pérdida de la última cuña propia de un centro."""
        from chemuson.chemio.stereo_sync import atoms_with_own_wedge

        released = {
            atom_id
            for atom_id in owners - atoms_with_own_wedge(self._model)
            if atom_id in self._model.atoms and self._model.atoms[atom_id].stereo_cip
        }
        if not released:
            return
        withheld = released & (before_protected | self._protected_atoms())
        for atom_id in released - withheld:
            self._model.atoms[atom_id].stereo_cip = None
        if withheld and self._withheld_callback is not None:
            self._withheld_callback(withheld)

    def sync(self) -> None:
        from chemuson.chemio.stereo_sync import (
            has_stereo_annotations,
            refresh_components,
        )

        before = self._before_signatures
        owners = self._before_owners
        protected = self._before_protected
        self.clear()
        self._release_centers(owners, protected)
        waiting = [] if self._unverified is None else self._unverified.unverified_stereo_components()
        if not has_stereo_annotations(self._model):
            if waiting:
                self._unverified.set_unverified_stereo([], "")
            return
        after = self._signatures()
        changed = {
            component
            for component, signature in after.items()
            if before.get(component) != signature
        }
        if not changed and not waiting:
            return
        protected = protected | self._protected_atoms()
        targets = [
            component for component in changed | set(waiting) if not component & protected
        ]
        if not targets:
            return
        errors = refresh_components(self._model, targets)["errors"]
        if self._unverified is not None and (errors or waiting):
            # El dibujo cambió y sus descriptores siguen siendo los de antes.
            self._unverified.set_unverified_stereo(targets if errors else [], "".join(errors[:1]))

    def clear(self) -> None:
        self._before_signatures: dict = {}
        self._before_owners: set = set()
        self._before_protected: set = set()

    def _signatures(self) -> dict:
        from chemuson.chemio.stereo_sync import (
            annotated_components,
            component_signature,
        )

        return {
            component: component_signature(self._model, component)
            for component in annotated_components(self._model)
        }


class StereoSyncUndoStack(QUndoStack):
    """Pila de undo/redo con journal exacto de descriptores estereoquímicos.

    Mantiene un snapshot de descriptores por índice de pila
    (`_snapshots[k]` = estado cuando `index() == k`):

    - `push`: trunca la rama rehacible, captura el estado previo, ejecuta el
      comando, recalcula sólo las componentes cambiadas no protegidas y
      captura el estado posterior. Dentro de un macro los comandos internos no
      alteran índice: el snapshot se captura una vez en `endMacro`.
    - Antes de abandonar un índice (`push`, `beginMacro`, `undo`, `redo`,
      `setIndex`) se actualiza su snapshot: los descriptores y pendientes pueden
      haber cambiado fuera de un comando.
    - `undo`/`redo`/`setIndex`: restauran el snapshot del índice resultante
      (restauración exacta, NO recálculo). `setIndex` requiere override
      explícito porque Qt lo resuelve en C++ sin pasar por los overrides
      Python de `undo`/`redo`.
    - `pending_guard` (el lienzo): si la edición mezcla una molécula pendiente
      de decisión con dibujo actual, se revierte y se retira del historial;
      si no, los pendientes se ajustan antes de capturar el snapshot.
    - `clear`: reinicia el journal.

    Los comandos con `skip_stereo_sync` (p. ej.
    RecalculateStereoDescriptorsCommand) no recalculan, pero su snapshot se
    captura: gestionan sus descriptores explícitamente y undo/redo los
    restauran exactamente.
    """

    def __init__(
        self,
        parent=None,
        journal: Optional[StereoSyncJournal] = None,
        *,
        document_state_provider: Optional[Callable[[], object]] = None,
        document_state_restorer: Optional[Callable[[object], None]] = None,
        pending_guard=None,
    ) -> None:
        super().__init__(parent)
        self._pending_guard = pending_guard
        self._pending_before = None
        self._journal = journal
        self._document_state_provider = document_state_provider
        self._document_state_restorer = document_state_restorer
        self._snapshots: list = []
        self._macro_depth = 0

    def set_stereo_sync_callback(self, callback) -> None:
        """Compatibilidad: ya no se usa; el journal se inyecta al construir."""

    def beginMacro(self, text) -> None:
        self._macro_depth += 1
        if self._macro_depth == 1 and self._journal is not None:
            # El estado previo al macro debe capturarse ahora: los push
            # internos no mueven el índice y no capturan snapshots.
            self._begin_edit()
        super().beginMacro(text)

    def endMacro(self) -> None:
        super().endMacro()
        self._macro_depth -= 1
        if self._macro_depth == 0 and self._journal is not None:
            if not self._finish_edit():
                return
            while len(self._snapshots) < self.index() + 1:
                self._snapshots.append(self._capture())

    def push(self, command) -> None:
        skip = getattr(command, "skip_stereo_sync", False)
        if self._macro_depth > 0:
            # Los comandos internos de un macro no mueven el índice: el
            # snapshot se captura una sola vez al cerrar el macro.
            super().push(command)
            return
        self._begin_edit(track=not skip)
        keeps_configuration = getattr(command, "keeps_stereo_configuration", False)
        super().push(command)
        if self._journal is not None and not skip:
            if not self._finish_edit(keeps_configuration=keeps_configuration):
                return
        self._append_snapshot()

    def _finish_edit(self, *, keeps_configuration: bool = False) -> bool:
        """Sincroniza la estereoquímica tras editar; False si se revirtió."""
        guard, before = self._pending_guard, self._pending_before
        self._pending_before = None
        if guard is not None and before is not None:
            conflict = guard.stereo_edit_conflict(
                before, keeps_configuration=keeps_configuration
            )
            if conflict:
                self._journal.clear()
                super().undo()
                # Qt no ejecuta un comando obsoleto: sólo lo retira de la pila,
                # así que no se podrá rehacer.
                self.command(self.index()).setObsolete(True)
                super().redo()
                self._restore_at(self.index())
                guard.request_stereo_decision(conflict)
                return False
        try:
            self._journal.sync()
        except Exception:
            # La sincronización estereoquímica nunca rompe la edición.
            pass
        if guard is not None:
            guard.settle_stereo_pending()
        return True

    def _begin_edit(self, *, track: bool = True) -> None:
        """Trunca la rama rehacible y fija el estado previo a la edición."""
        del self._snapshots[self.index() + 1:]
        self.capture_current()
        if self._journal is not None and track:
            try:
                self._journal.begin()
            except Exception:
                self._journal.clear()
            if self._pending_guard is not None:
                self._pending_before = self._pending_guard.stereo_pending_state()

    @contextmanager
    def _validation_batch(self):
        """Valida una vez por operación, aunque deshaga cientos de comandos."""
        canvas = self.parent()
        if not hasattr(canvas, "begin_validation_batch"):
            yield
            return
        canvas.begin_validation_batch()
        try:
            yield
        finally:
            canvas.end_validation_batch()

    def undo(self) -> None:
        self.capture_current()
        # QUndoStack.undo() es void en PyQt6: se restaura por índice.
        with self._validation_batch():
            super().undo()
        self._restore_at(self.index())

    def redo(self) -> None:
        self.capture_current()
        with self._validation_batch():
            super().redo()
        self._restore_at(self.index())

    def setIndex(self, index: int) -> None:
        self.capture_current()
        with self._validation_batch():
            super().setIndex(index)
        self._restore_at(self.index())

    def clear(self) -> None:
        super().clear()
        self._snapshots.clear()
        if self._journal is not None:
            self._journal.clear()

    def _capture(self):
        if self._journal is None:
            return None
        try:
            journal_state = self._journal.capture()
            if self._document_state_provider is None:
                return journal_state
            document_state = self._document_state_provider()
            return {
                "journal": journal_state,
                "document": deepcopy(document_state),
            }
        except Exception:
            return None

    def capture_current(self) -> None:
        """Actualiza el snapshot del índice actual con el estado del documento.

        Los descriptores y los pendientes pueden cambiar fuera de un comando
        (resoluciones heredadas, metadatos asignados directamente); este método
        evita dejar ese cambio fuera del historial.
        """
        if self._journal is None or self._macro_depth > 1:
            return
        snapshot = self._capture()
        if snapshot is None and self.index() < len(self._snapshots):
            return
        if self.index() < len(self._snapshots):
            self._snapshots[self.index()] = snapshot
        else:
            self._snapshots.append(snapshot)

    def _append_snapshot(self) -> None:
        if self._journal is None:
            return
        self._snapshots.append(self._capture())

    def _restore_at(self, index: int) -> None:
        if self._journal is None:
            return
        if 0 <= index < len(self._snapshots):
            state = self._snapshots[index]
            if state is None:
                return
            try:
                if isinstance(state, dict) and "journal" in state:
                    self._journal.restore(state["journal"])
                    if self._document_state_restorer is not None:
                        self._document_state_restorer(state.get("document"))
                else:
                    # Compatibilidad con snapshots anteriores sólo de CIP/E/Z.
                    self._journal.restore(state)
            except Exception:
                pass


__all__ = [name for name in globals() if not name.startswith("__")]


def flip_directional_stereo(style, stereo):
    """Intercambia WEDGE↔HASHED y UP↔DOWN para un giro 180° fuera del plano.

    WAVY/EITHER y los estilos sin dirección (PLAIN, BOLD, FLEX, …) no cambian.
    Devuelve `(new_style, new_stereo)` conservando los enums originales cuando
    no hay nada que intercambiar.
    """
    style_value = getattr(style, "value", style)
    stereo_value = getattr(stereo, "value", stereo)
    if style_value == "wedge":
        new_style = BondStyle.HASHED
    elif style_value == "hashed":
        new_style = BondStyle.WEDGE
    else:
        new_style = style
    if stereo_value == "up":
        new_stereo = BondStereo.DOWN
    elif stereo_value == "down":
        new_stereo = BondStereo.UP
    else:
        new_stereo = stereo
    return new_style, new_stereo
