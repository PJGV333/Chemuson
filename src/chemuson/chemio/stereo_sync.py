"""Sincronización central de descriptores estereoquímicos con el dibujo.

Tras una edición que afecta la estereoquímica, el dibujo (coordenadas + cuñas/
rayado) manda: los descriptores serializables existentes (`Atom.stereo_cip`,
`Bond.stereo_ez`) se recalculan desde la representación visual. Las reglas
completas están documentadas en
`openspec/changes/fix-stereo-consistency-followup/design.md`:

- Átomo con `stereo_cip` y etiqueta derivada del dibujo → se sobrescribe.
- Átomo con `stereo_cip`, cuña/rayado propio (extremo estrecho) y sin etiqueta
  derivada (dejó de ser centro de estereoquímica) → se limpia.
- Átomo que pierde su última cuña/rayado propio en una edición → se limpia (lo
  aplica `StereoSyncJournal`, que conoce el estado anterior).
- Átomo con `stereo_cip` que ya estaba sin cuña propia, incluido el extremo ancho de la cuña de
  un vecino → se conserva el descriptor guardado (el dibujo no puede
  contradecirlo; no se pierde en silencio).
- Enlace con `stereo_ez`: se sobrescribe con el E/Z derivado; si el dibujo ya no
  lo determina, se limpia.
- Átomos/enlaces sin anotación previa no se tocan: un dibujo hecho a mano nunca
  gana ni pierde descriptores por este mecanismo.

La derivación usa RDKit en proceso cuando `CHEMUSON_ENABLE_DIRECT_RDKIT=1` y el
worker aislado en caso contrario; si el grafo no tiene anotaciones no se toca
RDKit (fast path).
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, Iterable, List, Tuple

from chemuson.core.model import BondStyle, BondStereo, MolGraph

_DIRECTIONAL_STYLES = frozenset({BondStyle.WEDGE, BondStyle.HASHED})
_DIRECTIONAL_STEREOS = frozenset({BondStereo.UP, BondStereo.DOWN})


def _style_of(bond) -> object:
    return getattr(bond, "style", BondStyle.PLAIN)


def _stereo_of(bond) -> object:
    return getattr(bond, "stereo", BondStereo.NONE)


def has_stereo_annotations(graph: MolGraph) -> bool:
    """Indica si el grafo contiene algún descriptor CIP/E/Z serializable."""
    for atom in graph.atoms.values():
        if str(getattr(atom, "stereo_cip", None) or "").strip():
            return True
    for bond in graph.bonds.values():
        if str(getattr(bond, "stereo_ez", None) or "").strip():
            return True
    return False


def atom_has_directional_bond(graph: MolGraph, atom_id: int) -> bool:
    """¿Es el átomo el extremo estrecho (`a1_id`) de una cuña/rayado visible?

    El extremo ancho no queda definido por esa cuña, aunque sea estereocentro.
    """
    return any(
        atom_id == bond.a1_id and _bond_is_directional(bond) for bond in graph.bonds.values()
    )


def _bond_is_directional(bond) -> bool:
    style = _style_of(bond)
    stereo = _stereo_of(bond)
    return (
        style in _DIRECTIONAL_STYLES
        or getattr(style, "value", style) in {"wedge", "hashed"}
        or stereo in _DIRECTIONAL_STEREOS
        or getattr(stereo, "value", stereo) in {"up", "down"}
    )


def atoms_with_own_wedge(graph: MolGraph) -> set[int]:
    """Átomos en el extremo estrecho de alguna cuña/rayado visible."""
    return {int(bond.a1_id) for bond in graph.bonds.values() if _bond_is_directional(bond)}


def _probe_without_descriptors(graph: MolGraph) -> MolGraph:
    """Copia del grafo sin anotaciones, para derivar la estereoquímica del dibujo."""
    probe = deepcopy(graph)
    for atom in probe.atoms.values():
        atom.stereo_cip = None
    for bond in probe.bonds.values():
        bond.stereo_ez = None
    return probe


def _derive_in_process(probe: MolGraph) -> Tuple[Dict[int, str], Dict[int, int], str]:
    """Deriva CIP y rangos CIP desde el dibujo con RDKit en el proceso principal."""
    from chemuson.chemio import rdkit_io

    if not rdkit_io._rdkit_available():
        return {}, {}, "rdkit_unavailable_in_process"
    try:
        mol, id_map = rdkit_io.molgraph_to_rdkit_with_map(probe)
        # El helper calcula valencias, rangos y R/S con rdCIPLabeler; si no
        # hay rangos, los demás descriptores siguen siendo derivables.
        try:
            rdkit_io._assign_cip_labels(rdkit_io.Chem, mol)
        except Exception:
            pass
    except Exception as exc:
        return {}, {}, f"drawing_derivation_failed:{exc}"
    reverse = {rd_idx: atom_id for atom_id, rd_idx in id_map.items()}
    cip: Dict[int, str] = {}
    ranks: Dict[int, int] = {}
    for rd_atom in mol.GetAtoms():
        atom_id = reverse.get(rd_atom.GetIdx())
        if atom_id is None:
            continue
        if rd_atom.HasProp("_CIPCode"):
            label = str(rd_atom.GetProp("_CIPCode")).strip().upper()
            if label in {"R", "S"}:
                cip[atom_id] = label
        if rd_atom.HasProp("_CIPRank"):
            try:
                ranks[atom_id] = int(rd_atom.GetProp("_CIPRank"))
            except (TypeError, ValueError):
                pass
    return cip, ranks, ""


def _derive_isolated(probe: MolGraph) -> Tuple[Dict[int, str], Dict[int, int], str]:
    """Deriva CIP y rangos CIP desde el dibujo mediante el worker RDKit aislado."""
    from chemuson.chemio.rdkit_safe import drawing_stereo_metadata_isolated

    try:
        metadata, error = drawing_stereo_metadata_isolated(probe, timeout_s=8.0)
    except Exception as exc:
        return {}, {}, f"drawing_stereo_extract_failed:{exc}"
    if not metadata:
        return {}, {}, f"drawing_stereo_extract_failed:{error or 'empty_response'}"
    atom_ids = sorted(probe.atoms)
    cip: Dict[int, str] = {}
    for entry in metadata.get("chiral_centers", []) or []:
        if not isinstance(entry, (list, tuple)) or len(entry) < 2:
            continue
        try:
            atom_index = int(entry[0])
        except (TypeError, ValueError):
            continue
        label = str(entry[1]).strip().upper()
        if 0 <= atom_index < len(atom_ids) and label in {"R", "S"}:
            cip[int(atom_ids[atom_index])] = label
    ranks: Dict[int, int] = {}
    for entry in metadata.get("cip_ranks", []) or []:
        if not isinstance(entry, (list, tuple)) or len(entry) < 2:
            continue
        try:
            atom_index = int(entry[0])
            rank = int(entry[1])
        except (TypeError, ValueError):
            continue
        if 0 <= atom_index < len(atom_ids):
            ranks[int(atom_ids[atom_index])] = rank
    return cip, ranks, ""


def _adjacency(graph: MolGraph) -> Dict[int, list[int]]:
    adjacency: Dict[int, list[int]] = {atom_id: [] for atom_id in graph.atoms}
    for bond in graph.bonds.values():
        if bond.a1_id in adjacency:
            adjacency[bond.a1_id].append(bond.a2_id)
        if bond.a2_id in adjacency:
            adjacency[bond.a2_id].append(bond.a1_id)
    return adjacency


def _side_sign(axis: Tuple[float, float], vec: Tuple[float, float]) -> int:
    """Signo del producto cruzado 2D (lado del eje del doble enlace)."""
    cross = axis[0] * vec[1] - axis[1] * vec[0]
    if cross > 1e-9:
        return 1
    if cross < -1e-9:
        return -1
    return 0


def derive_ez_from_geometry(
    graph: MolGraph, ranks: Dict[int, int]
) -> Dict[int, str]:
    """Deriva E/Z de los dobles enlaces desde la geometría del dibujo.

    Reglas: en cada extremo del doble enlace se toman los sustituyentes pesados
    dibujados; con un solo sustituyente, el H implícito ocupa el lado opuesto y
    el sustituyente pesado gana prioridad; con dos o más se comparan por rango
    CIP (`ranks`). Extremos sin sustituyentes (=CH2), empates de rango o
    geometría colineal hacen el enlace no derivable (no aparece en el resultado).
    Las coordenadas se leen con la convención química (+Y arriba), invirtiendo la Y
    de pantalla igual que la frontera ChemIO.
    """
    derived: Dict[int, str] = {}
    adjacency = _adjacency(graph)
    for bond in graph.bonds.values():
        if int(getattr(bond, "order", 1) or 1) != 2:
            continue
        a1 = graph.atoms.get(bond.a1_id)
        a2 = graph.atoms.get(bond.a2_id)
        if a1 is None or a2 is None:
            continue
        p1 = (float(a1.x), -float(a1.y))
        p2 = (float(a2.x), -float(a2.y))
        axis = (p2[0] - p1[0], p2[1] - p1[1])
        high_sides: list[int] = []
        derivable = True
        for end_id, other_id in ((bond.a1_id, bond.a2_id), (bond.a2_id, bond.a1_id)):
            end = graph.atoms.get(end_id)
            if end is None:
                derivable = False
                break
            p_end = p1 if end_id == bond.a1_id else p2
            neighbors = [
                graph.atoms.get(nid)
                for nid in adjacency.get(end_id, [])
                if nid != other_id
            ]
            neighbors = [n for n in neighbors if n is not None]
            if not neighbors:
                # =CH2 terminal: sin E/Z determinable.
                derivable = False
                break
            if len(neighbors) == 1:
                only = neighbors[0]
                vec = (float(only.x) - p_end[0], -(float(only.y)) - p_end[1])
                side = _side_sign(axis, vec)
                if side == 0:
                    derivable = False
                    break
                # El H implícito queda del lado opuesto; el sustituyente pesa.
                high_sides.append(side)
                continue
            candidates = []
            for neighbor in neighbors:
                vec = (float(neighbor.x) - p_end[0], -(float(neighbor.y)) - p_end[1])
                side = _side_sign(axis, vec)
                if side == 0:
                    derivable = False
                    break
                rank = ranks.get(int(neighbor.id))
                candidates.append((rank, side))
            if not derivable:
                break
            if any(rank is None for rank, _ in candidates):
                derivable = False
                break
            candidates.sort(key=lambda item: item[0], reverse=True)
            if len(candidates) > 1 and candidates[0][0] == candidates[1][0]:
                derivable = False
                break
            high_sides.append(candidates[0][1])
        if not derivable or len(high_sides) != 2:
            continue
        derived[int(bond.id)] = "E" if high_sides[0] != high_sides[1] else "Z"
    return derived


def derive_drawing_descriptors(
    graph: MolGraph,
) -> Tuple[Dict[int, str], Dict[int, str], str]:
    """Deriva `(cip_por_atomo, ez_por_enlace, error)` desde el dibujo del grafo.

    El CIP se deriva con RDKit desde las cuñas del dibujo; el E/Z se deriva
    geométricamente (lados del eje + prioridad CIP) para que la semántica sea
    idéntica en la ruta directa y en el worker aislado. No modifica el grafo.
    Devuelve diccionarios vacíos con `error` cuando la derivación falla; el
    llamador NO debe aplicar nada en ese caso.
    """
    probe = _probe_without_descriptors(graph)
    from chemuson.chemio import rdkit_io

    if rdkit_io._rdkit_available():
        cip, ranks, error = _derive_in_process(probe)
    else:
        cip, ranks, error = _derive_isolated(probe)
    if error:
        return {}, {}, error
    return cip, derive_ez_from_geometry(graph, ranks), ""


STEREO_CONVENTION_KEY = "stereo_convention"
STEREO_PENDING_KEY = "stereo_pending"
STEREO_PENDING_CONTRADICTIONS_KEY = "stereo_pending_contradictions"
# Las coordenadas del canvas son Qt (+Y hacia abajo). Este valor describe la
# convención completa (coordenadas y cuñas), no una versión del archivo CMSN.
CURRENT_STEREO_CONVENTION = "chemuson_qt_y_down_v1"


def connected_components(graph: MolGraph, seeds=None) -> List[frozenset]:
    """Componentes conectadas que contienen los semillas indicadas."""
    adjacency = _adjacency(graph)
    if seeds is None:
        seeds = set(graph.atoms)
    seen: set[int] = set()
    components: List[frozenset] = []
    for start in sorted(int(item) for item in seeds):
        if start not in graph.atoms or start in seen:
            continue
        component: set[int] = set()
        stack = [start]
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            component.add(node)
            stack.extend(adjacency.get(node, []))
        components.append(frozenset(component))
    return components


def directional_stereo_components(graph: MolGraph) -> List[frozenset]:
    """Componentes con cuñas/rayados visibles, ordenadas por su primer átomo."""
    seeds: set[int] = set()
    for bond in graph.bonds.values():
        style = getattr(getattr(bond, "style", None), "value", getattr(bond, "style", None))
        stereo = getattr(getattr(bond, "stereo", None), "value", getattr(bond, "stereo", None))
        if style in {"wedge", "hashed"} or stereo in {"up", "down"}:
            seeds.update((int(bond.a1_id), int(bond.a2_id)))
    return connected_components(graph, seeds)


def _filter_derived_for_component(graph, component, cip, ez, error):
    atom_ids = {int(item) for item in component}
    bond_ids = {
        int(bond.id)
        for bond in graph.bonds.values()
        if int(bond.a1_id) in atom_ids and int(bond.a2_id) in atom_ids
    }
    return {
        "cip": {str(key): value for key, value in sorted(cip.items()) if int(key) in atom_ids},
        "ez": {str(key): value for key, value in sorted(ez.items()) if int(key) in bond_ids},
        "error": error or None,
    }


def legacy_convention_reviews(graph: MolGraph) -> List[Dict[str, Any]]:
    """Revisiones necesarias cuando falta la convención de coordenadas.

    No se infiere el origen manual/SMILES/MOL: cada componente recibe dos
    opciones calculables (dibujo actual y Y reflejada) y el usuario decide.
    Los datos serializables guardan identificadores y resúmenes R/S/E/Z; las
    coordenadas reflejadas se recalculan al aplicar la elección.
    """
    reviews: List[Dict[str, Any]] = []
    for component in directional_stereo_components(graph):
        atom_ids = sorted(int(item) for item in component)
        current_cip, current_ez, current_error = derive_drawing_descriptors(graph)
        reflected = deepcopy(graph)
        if atom_ids:
            centroid_y = sum(float(reflected.atoms[item].y) for item in atom_ids) / len(atom_ids)
            for item in atom_ids:
                reflected.atoms[item].y = 2.0 * centroid_y - float(reflected.atoms[item].y)
        reflected_cip, reflected_ez, reflected_error = derive_drawing_descriptors(reflected)
        reviews.append({
            "kind": "legacy_convention",
            "id": f"component:{atom_ids[0] if atom_ids else 0}",
            "component": atom_ids,
            "reason": "missing_stereo_convention",
            "current": _filter_derived_for_component(graph, component, current_cip, current_ez, current_error),
            "reflected": _filter_derived_for_component(reflected, component, reflected_cip, reflected_ez, reflected_error),
        })
    return reviews


def reflected_component_positions(graph: MolGraph, component) -> Dict[int, tuple[float, float]]:
    """Posiciones con Y reflejada alrededor del centroide del componente."""
    atom_ids = sorted(int(item) for item in component if int(item) in graph.atoms)
    if not atom_ids:
        return {}
    centroid_y = sum(float(graph.atoms[item].y) for item in atom_ids) / len(atom_ids)
    return {
        item: (float(graph.atoms[item].x), 2.0 * centroid_y - float(graph.atoms[item].y))
        for item in atom_ids
    }


def apply_derived_component_descriptors(
    graph: MolGraph,
    component,
    cip: Dict[int, str],
    ez: Dict[int, str],
    *,
    released: Iterable[int] = (),
) -> None:
    """Aplica descriptores derivados a una componente sin tocar otros campos.

    Un centro sin cuña visible conserva un CIP guardado (el dibujo no puede
    contradecirlo); un centro direccional que ya no se deriva lo limpia, igual
    que los de `released` (el usuario quitó su cuña). E/Z se deriva
    geométricamente y se guarda sólo cuando es inequívoco.
    """
    released_ids = {int(item) for item in released}
    atom_ids = {int(item) for item in component}
    for atom in graph.atoms.values():
        if int(atom.id) not in atom_ids:
            continue
        derived = cip.get(int(atom.id))
        if derived:
            atom.stereo_cip = derived
        elif int(atom.id) in released_ids or atom_has_directional_bond(graph, int(atom.id)):
            atom.stereo_cip = None
    bond_ids = {
        int(bond.id)
        for bond in graph.bonds.values()
        if int(bond.a1_id) in atom_ids and int(bond.a2_id) in atom_ids
    }
    for bond in graph.bonds.values():
        if int(bond.id) not in bond_ids:
            continue
        derived = ez.get(int(bond.id))
        if derived:
            bond.stereo_ez = derived
        elif str(getattr(bond, "stereo_ez", None) or "").strip():
            bond.stereo_ez = None


def annotated_components(graph: MolGraph) -> List[frozenset]:
    """Componentes conectadas que contienen al menos un descriptor anotado."""
    adjacency = _adjacency(graph)
    annotated: set[int] = set()
    annotated_bond_atoms: set[int] = set()
    for atom in graph.atoms.values():
        if str(getattr(atom, "stereo_cip", None) or "").strip():
            annotated.add(int(atom.id))
    for bond in graph.bonds.values():
        if str(getattr(bond, "stereo_ez", None) or "").strip():
            annotated_bond_atoms.add(int(bond.a1_id))
            annotated_bond_atoms.add(int(bond.a2_id))
    seeds = annotated | annotated_bond_atoms
    if not seeds:
        return []
    seen: set[int] = set()
    components: List[frozenset] = []
    for start in sorted(seeds):
        if start in seen:
            continue
        component: set[int] = set()
        stack = [start]
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            component.add(node)
            stack.extend(adjacency.get(node, []))
        components.append(frozenset(component))
    return components


def component_signature(graph: MolGraph, component: frozenset) -> tuple:
    """Firma barata (sin RDKit) del estado estereoquímico de un componente.

    Cubre átomo (elemento, posición redondeada, isótopo, carga, CIP) y enlace
    (extremos, orden, estilo, estereo dibujado, E/Z) para detectar
    estereoquímica cambiada entre dos estados sin lanzar derivación.
    """
    atom_part = tuple(
        (
            graph.atoms[atom_id].element,
            round(float(graph.atoms[atom_id].x), 3),
            round(float(graph.atoms[atom_id].y), 3),
            getattr(graph.atoms[atom_id], "isotope", None),
            getattr(graph.atoms[atom_id], "charge", 0),
            getattr(graph.atoms[atom_id], "stereo_cip", None),
        )
        for atom_id in sorted(component)
        if atom_id in graph.atoms
    )
    bond_part = tuple(
        sorted(
            (
                bond.a1_id,
                bond.a2_id,
                int(getattr(bond, "order", 1) or 1),
                getattr(getattr(bond, "style", None), "value", getattr(bond, "style", None)),
                getattr(getattr(bond, "stereo", None), "value", getattr(bond, "stereo", None)),
                getattr(bond, "stereo_ez", None),
            )
            for bond in graph.bonds.values()
            if bond.a1_id in component and bond.a2_id in component
        )
    )
    return (atom_part, bond_part)


def refresh_components(
    graph: MolGraph,
    components: Iterable[frozenset],
    *,
    released: Iterable[int] = (),
) -> Dict[str, Any]:
    """Recalcula CIP/E/Z limitados a las componentes dadas (una derivación).

    Mismas reglas que :func:`refresh_stereo_descriptors`; si la derivación
    falla no se modifica el grafo. Los centros de `released` perdieron su cuña:
    sin etiqueta derivada, su CIP guardado se limpia.
    """
    released_ids = {int(item) for item in released}
    report: Dict[str, Any] = {
        "cip_updated": [],
        "cip_cleared": [],
        "cip_kept_undirected": [],
        "ez_updated": [],
        "ez_cleared": [],
        "errors": [],
    }
    targets: set[int] = set()
    for component in components:
        targets.update(int(atom_id) for atom_id in component)
    if not targets:
        return report
    if not any(
        str(getattr(graph.atoms[a], "stereo_cip", None) or "").strip()
        for a in targets if a in graph.atoms
    ) and not any(
        str(getattr(bond, "stereo_ez", None) or "").strip()
        for bond in graph.bonds.values()
        if bond.a1_id in targets or bond.a2_id in targets
    ):
        return report
    cip, ez, error = derive_drawing_descriptors(graph)
    if error:
        report["errors"].append(error)
        return report

    for atom in sorted(graph.atoms.values(), key=lambda item: item.id):
        if int(atom.id) not in targets:
            continue
        saved = str(getattr(atom, "stereo_cip", None) or "").strip().upper()
        if not saved:
            continue
        derived = cip.get(int(atom.id))
        if derived and derived != saved:
            atom.stereo_cip = derived
            report["cip_updated"].append({"atom_id": int(atom.id), "old": saved, "new": derived})
        elif derived == saved:
            continue
        elif int(atom.id) in released_ids or atom_has_directional_bond(graph, int(atom.id)):
            atom.stereo_cip = None
            report["cip_cleared"].append(int(atom.id))
        else:
            # Sin cuña visible el dibujo no puede contradecir el descriptor:
            # se conserva (no pérdida silenciosa; ver design.md).
            report["cip_kept_undirected"].append(int(atom.id))

    for bond in sorted(graph.bonds.values(), key=lambda item: item.id):
        if int(bond.a1_id) not in targets and int(bond.a2_id) not in targets:
            continue
        saved = str(getattr(bond, "stereo_ez", None) or "").strip().upper()
        if not saved:
            continue
        derived = ez.get(int(bond.id))
        if derived and derived != saved:
            bond.stereo_ez = derived
            report["ez_updated"].append({"bond_id": int(bond.id), "old": saved, "new": derived})
        elif derived == saved:
            continue
        else:
            bond.stereo_ez = None
            report["ez_cleared"].append(int(bond.id))
    return report


def refresh_stereo_descriptors(graph: MolGraph) -> Dict[str, Any]:
    """Recalcula los descriptores CIP/E/Z existentes desde el dibujo.

    Devuelve un reporte con los cambios aplicados (`cip_updated`,
    `cip_cleared`, `cip_kept_undirected`, `ez_updated`, `ez_cleared`) y los
    errores de derivación. Si la derivación falla no se modifica el grafo.
    """
    if not has_stereo_annotations(graph):
        return {
            "cip_updated": [],
            "cip_cleared": [],
            "cip_kept_undirected": [],
            "ez_updated": [],
            "ez_cleared": [],
            "errors": [],
        }
    return refresh_components(graph, annotated_components(graph))


def affected_components(
    graph: MolGraph, contradictions: List[Dict[str, Any]]
) -> List[frozenset]:
    """Componentes conectadas que contienen los átomos/enlaces en contradicción."""
    targets: set[int] = set()
    for entry in contradictions:
        kind = entry.get("kind")
        entry_id = entry.get("id")
        if entry_id is None:
            continue
        if kind == "cip" and int(entry_id) in graph.atoms:
            targets.add(int(entry_id))
        elif kind == "ez":
            bond = graph.bonds.get(int(entry_id))
            if bond is not None:
                targets.add(int(bond.a1_id))
                targets.add(int(bond.a2_id))
    if not targets:
        return []
    adjacency = _adjacency(graph)
    seen: set[int] = set()
    components: List[frozenset] = []
    for start in sorted(targets):
        if start in seen:
            continue
        component: set[int] = set()
        stack = [start]
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            component.add(node)
            stack.extend(adjacency.get(node, []))
        components.append(frozenset(component))
    return components


def active_pending_contradictions(
    graph: MolGraph,
    pending: Iterable[Dict[str, Any]],
    detected: List[Dict[str, Any]] | None = None,
) -> List[Dict[str, Any]]:
    """Contradicciones pendientes que siguen sin resolver.

    Quitar la cuña de un centro pendiente deja el dibujo sin R/S, así que
    `contradictions_on_load` ya no lo detecta. Eso no resuelve la decisión: la
    entrada sigue activa, con `drawn=None` y `wedge_removed=True`.
    """
    pending = list(pending)
    if not pending:
        return []
    if detected is None:
        detected = contradictions_on_load(graph)
    keys = {(entry.get("kind"), entry.get("id")) for entry in detected}
    owners = atoms_with_own_wedge(graph)
    active: List[Dict[str, Any]] = []
    for entry in pending:
        if (entry.get("kind"), entry.get("id")) in keys:
            active.append(entry)
            continue
        if entry.get("kind") != "cip" or entry.get("id") is None:
            continue
        atom = graph.atoms.get(int(entry["id"]))
        saved = str(getattr(atom, "stereo_cip", None) or "").strip().upper()
        if saved and int(entry["id"]) not in owners:
            active.append({**entry, "saved": saved, "drawn": None, "wedge_removed": True})
    return active


def contradictions_on_load(graph: MolGraph) -> List[Dict[str, Any]]:
    """Compara los descriptores guardados con los derivados del dibujo al abrir.

    Devuelve una lista de contradicciones `{kind, id, saved, drawn}` sin
    modificar el grafo ni el archivo. Solo informa sobre átomos/enlaces que ya
    tienen descriptor guardado; un dibujo hecho a mano sin CIP no genera nada.
    """
    contradictions: List[Dict[str, Any]] = []
    if not has_stereo_annotations(graph):
        return contradictions
    cip, ez, error = derive_drawing_descriptors(graph)
    if error:
        return [
            {
                "kind": "derivation_error",
                "id": None,
                "saved": None,
                "drawn": None,
                "error": error,
            }
        ]
    for atom in sorted(graph.atoms.values(), key=lambda item: item.id):
        saved = str(getattr(atom, "stereo_cip", None) or "").strip().upper()
        if not saved:
            continue
        derived = cip.get(int(atom.id))
        if derived == saved:
            continue
        if derived is None and not atom_has_directional_bond(graph, int(atom.id)):
            # Descriptor sin cuña: el dibujo no lo contradice (se conserva).
            continue
        contradictions.append(
            {"kind": "cip", "id": int(atom.id), "saved": saved, "drawn": derived}
        )
    for bond in sorted(graph.bonds.values(), key=lambda item: item.id):
        saved = str(getattr(bond, "stereo_ez", None) or "").strip().upper()
        if not saved:
            continue
        derived = ez.get(int(bond.id))
        if derived == saved:
            continue
        contradictions.append(
            {"kind": "ez", "id": int(bond.id), "saved": saved, "drawn": derived}
        )
    return contradictions
