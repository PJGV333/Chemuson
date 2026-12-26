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


def _store_details(details: Dict[str, Any], raw: Dict[str, Any], atom_of: Dict[int, int]) -> None:
    """Traduce `drawing_details` de índices RDKit a IDs del grafo."""
    if not raw:
        return
    for key in ("unspecified_centers", "unlabeled_centers"):
        details[key] = {atom_of[index] for index in raw[key] if index in atom_of}
    details["unspecified_bonds"] = [
        tuple(atom_of[index] for index in pair)
        for pair in raw["unspecified_bonds"]
        if all(index in atom_of for index in pair)
    ]
    details["fragments"] = [
        ({atom_of[index] for index in indices if index in atom_of}, smiles)
        for indices, smiles in raw["fragments"]
    ]


def _derive_in_process(probe: MolGraph, details: Dict[str, Any]) -> Tuple[Dict[int, str], Dict[int, int], str]:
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
    try:
        from chemuson.chemio._rdkit_worker import drawing_details

        _store_details(details, drawing_details(rdkit_io.Chem, mol), reverse)
    except Exception:
        pass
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


def _derive_isolated(probe: MolGraph, details: Dict[str, Any]) -> Tuple[Dict[int, str], Dict[int, int], str]:
    """Deriva CIP y rangos CIP desde el dibujo mediante el worker RDKit aislado."""
    from chemuson.chemio.rdkit_safe import drawing_stereo_metadata_isolated

    try:
        metadata, error = drawing_stereo_metadata_isolated(probe, timeout_s=8.0)
    except Exception as exc:
        return {}, {}, f"drawing_stereo_extract_failed:{exc}"
    if not metadata:
        return {}, {}, f"drawing_stereo_extract_failed:{error or 'empty_response'}"
    atom_ids = sorted(probe.atoms)
    _store_details(details, metadata.get("details") or {}, dict(enumerate(atom_ids)))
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


# En anillos menores la geometría está obligada y E/Z no se especifica.
_MIN_EZ_RING = 8


def _smallest_ring_through(adjacency: Dict[int, list[int]], bond) -> int:
    """Tamaño del menor anillo que contiene el enlace; 0 si no es de anillo."""
    distance = {bond.a1_id: 0}
    frontier = [bond.a1_id]
    while frontier:
        following = []
        for node in frontier:
            for neighbor in adjacency.get(node, []):
                if {node, neighbor} == {bond.a1_id, bond.a2_id} or neighbor in distance:
                    continue
                distance[neighbor] = distance[node] + 1
                if neighbor == bond.a2_id:
                    return distance[neighbor] + 1
                following.append(neighbor)
        frontier = following
    return 0


def double_bond_can_have_ez(
    graph: MolGraph, bond, adjacency: Dict[int, list[int]] | None = None
) -> bool:
    """¿Puede este doble enlace tener configuración E/Z?

    Excluye anillos de menos de ocho miembros (también los aromáticos en forma
    de Kekulé), enlaces acumulados y extremos no trigonales (S, o más de dos
    sustituyentes): ahí la geometría dibujada no es una configuración.
    """
    adjacency = _adjacency(graph) if adjacency is None else adjacency
    for end_id, other_id in ((bond.a1_id, bond.a2_id), (bond.a2_id, bond.a1_id)):
        end = graph.atoms.get(end_id)
        if end is None or end.element == "S":
            return False
        if len([item for item in adjacency[end_id] if item != other_id]) > 2:
            return False
        if any(
            other.id != bond.id
            and end_id in (other.a1_id, other.a2_id)
            and int(getattr(other, "order", 1) or 1) > 1
            for other in graph.bonds.values()
        ):
            return False
    ring = _smallest_ring_through(adjacency, bond)
    return ring == 0 or ring >= _MIN_EZ_RING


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
        if not double_bond_can_have_ez(graph, bond, adjacency):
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
    details: Dict[str, Any] | None = None,
) -> Tuple[Dict[int, str], Dict[int, str], str]:
    """Deriva `(cip_por_atomo, ez_por_enlace, error)` desde el dibujo del grafo.

    El CIP se deriva con RDKit desde las cuñas del dibujo; el E/Z se deriva
    geométricamente (lados del eje + prioridad CIP) para que la semántica sea
    idéntica en la ruta directa y en el worker aislado. No modifica el grafo.
    Devuelve diccionarios vacíos con `error` cuando la derivación falla; el
    llamador NO debe aplicar nada en ese caso. `details`, si se pasa, recibe lo
    que devuelve `_rdkit_worker.drawing_details` con los IDs del grafo.
    """
    probe = _probe_without_descriptors(graph)
    from chemuson.chemio import rdkit_io

    derive = _derive_in_process if rdkit_io._rdkit_available() else _derive_isolated
    try:
        cip, ranks, error = derive(probe, {} if details is None else details)
    except Exception as exc:
        # Un fallo técnico se informa como tal; no debe impedir abrir el archivo.
        return {}, {}, f"drawing_stereo_extract_failed:{type(exc).__name__}"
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


def _same_compound(component, *alternatives) -> bool:
    """¿Son ambos dibujos el mismo compuesto? Sólo si se pudo comprobar."""
    atom_ids = {int(item) for item in component}
    smiles = {
        text
        for details in alternatives
        for atoms, text in details.get("fragments", [])
        if atoms == atom_ids
    }
    compared = sum(
        atoms == atom_ids for details in alternatives for atoms, _text in details.get("fragments", [])
    )
    return compared == len(alternatives) and len(smiles) == 1 and "" not in smiles


def _filter_derived_for_component(graph, component, cip, ez, error, details=None):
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
        "unspecified": sorted((details or {}).get("unspecified_centers", set()) & atom_ids),
        "unlabeled": sorted((details or {}).get("unlabeled_centers", set()) & atom_ids),
        "unspecified_ez": sorted(
            int(bond.id)
            for bond in (
                graph.find_bond_between(*pair)
                for pair in (details or {}).get("unspecified_bonds", [])
            )
            if bond is not None
            and int(bond.id) in bond_ids
            and int(bond.id) not in ez
            and double_bond_can_have_ez(graph, bond)
        ),
    }


def _with_review_options(graph: MolGraph, reviews: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Completa cada revisión con lo que indican el dibujo actual y el reflejado."""
    if not reviews:
        return []
    current_details: Dict[str, Any] = {}
    current = derive_drawing_descriptors(graph, details=current_details)
    result: List[Dict[str, Any]] = []
    for review in reviews:
        component = review["component"]
        if review_is_inseparable(graph, component):
            reflected_option = {"cip": {}, "ez": {}, "error": INSEPARABLE_REVIEW_ERROR}
            reflected_details: Dict[str, Any] = {}
        else:
            reflected = deepcopy(graph)
            for atom_id, (_x, y) in reflected_component_positions(graph, component).items():
                reflected.atoms[atom_id].y = y
            reflected_details = {}
            reflected_option = _filter_derived_for_component(
                reflected,
                component,
                *derive_drawing_descriptors(reflected, details=reflected_details),
                reflected_details,
            )
        result.append({
            **review,
            "current": _filter_derived_for_component(
                graph, component, *current, current_details
            ),
            "reflected": reflected_option,
            "same_compound": _same_compound(component, current_details, reflected_details),
        })
    return result


def _convention_review(graph: MolGraph, component, wedge_atoms) -> Dict[str, Any]:
    atom_ids = sorted(int(item) for item in component)
    return {
        "kind": "legacy_convention",
        "id": f"component:{atom_ids[0]}",
        "component": atom_ids,
        "reason": "missing_stereo_convention",
        # Centros con cuña heredada: si la pierden, la decisión sigue abierta.
        "wedge_atoms": sorted(int(item) for item in wedge_atoms),
    }


def legacy_convention_reviews(graph: MolGraph) -> List[Dict[str, Any]]:
    """Revisiones necesarias cuando falta la convención de coordenadas.

    No se infiere el origen manual/SMILES/MOL: cada componente recibe dos
    opciones calculables (dibujo actual y Y reflejada) y el usuario decide.
    Los datos serializables guardan identificadores y resúmenes R/S/E/Z; las
    coordenadas reflejadas se recalculan al aplicar la elección.

    Sólo sirve para archivos sin marcador ni lista de pendientes; con lista se
    usa :func:`refresh_convention_reviews`.
    """
    owners = atoms_with_own_wedge(graph)
    return _with_review_options(graph, [
        _convention_review(graph, component, owners & component)
        for component in directional_stereo_components(graph)
    ])


def refresh_convention_reviews(graph: MolGraph, reviews) -> List[Dict[str, Any]]:
    """Revisiones pendientes al día, listas para mostrarse al usuario."""
    return _with_review_options(graph, reconcile_convention_reviews(graph, reviews))


INSEPARABLE_REVIEW_ERROR = (
    "la molécula está unida a átomos con estereoquímica ya definida; "
    "sepárala antes de reflejarla"
)


def review_is_inseparable(graph: MolGraph, component) -> bool:
    """¿Reflejar `component` deformaría átomos enlazados que no están pendientes?"""
    atom_ids = {int(item) for item in component}
    return any(item - atom_ids for item in connected_components(graph, atom_ids))


def _has_defined_stereo(graph: MolGraph, atom_ids) -> bool:
    return any(
        _bond_is_directional(bond) and (bond.a1_id in atom_ids or bond.a2_id in atom_ids)
        for bond in graph.bonds.values()
    ) or any(getattr(graph.atoms[item], "stereo_cip", None) for item in atom_ids)


def reconcile_convention_reviews(graph: MolGraph, reviews) -> List[Dict[str, Any]]:
    """Ajusta las revisiones pendientes a las moléculas que existen ahora.

    - Átomos borrados: salen de la revisión; si no queda nada, desaparece.
    - Molécula dividida: sigue pendiente cada fragmento con cuñas o con un
      centro que las tenía; el resto no es ambiguo.
    - Molécula ampliada por una versión intermedia: los átomos añadidos sin
      estereoquímica se reflejan con ella; si la tienen, quedan fuera y la
      revisión no es separable (:func:`review_is_inseparable`).
    """
    owners = atoms_with_own_wedge(graph)
    listed_everywhere = {
        int(item) for review in reviews for item in review.get("component", []) or []
    }
    assigned: set[int] = set()
    result: List[Dict[str, Any]] = []
    for review in reviews:
        listed = {
            int(item) for item in review.get("component", []) or []
            if int(item) in graph.atoms
        } - assigned
        if not listed:
            continue
        saved_centers = review.get("wedge_atoms")
        if saved_centers is None:
            # Archivo de una versión que no guardaba los centros. Sin cuñas no
            # se puede saber cuáles fueron: la decisión se conserva entera.
            centers = (owners & listed) or listed
        else:
            centers = {int(item) for item in saved_centers} & listed
        for connected in connected_components(graph, listed):
            part = set(connected & listed)
            outside = connected - listed
            if (
                outside
                and not outside & listed_everywhere
                and not _has_defined_stereo(graph, outside)
            ):
                part |= outside
            part_centers = (centers | owners) & part
            if not part_centers:
                continue
            assigned |= part
            updated = _convention_review(graph, part, part_centers)
            if updated["component"] == sorted(review.get("component", [])):
                updated = {**review, **updated}
            result.append(updated)
    result.sort(key=lambda item: item["component"][0])
    return result


def _entry_atoms(graph: MolGraph, entry: Dict[str, Any]) -> set[int]:
    """Átomos a los que se refiere una contradicción pendiente."""
    if entry.get("kind") == "derivation_error":
        atoms = entry.get("atoms")
        if atoms is None:
            # Versiones intermedias: el error se refería a todo el documento.
            atoms = graph.atoms
        return {int(item) for item in atoms if int(item) in graph.atoms}
    if entry.get("id") is None:
        return set()
    if entry.get("kind") == "ez":
        bond = graph.bonds.get(int(entry["id"]))
        return set() if bond is None else {int(bond.a1_id), int(bond.a2_id)}
    return {int(entry["id"])} & set(graph.atoms)


def pending_atoms(graph: MolGraph, reviews, contradictions) -> set[int]:
    """Átomos de todas las moléculas con alguna decisión estereoquímica abierta."""
    atoms = {
        int(item) for review in reviews for item in review.get("component", []) or []
        if int(item) in graph.atoms
    }
    entries: set[int] = set()
    for entry in contradictions:
        entries |= _entry_atoms(graph, entry)
    for component in connected_components(graph, entries):
        atoms |= component
    return atoms


def contradictions_in_atoms(graph: MolGraph, entries, atom_ids) -> List[Dict[str, Any]]:
    """Contradicciones que afectan a `atom_ids`; las demás no son de la lista."""
    atom_ids = set(atom_ids)
    result: List[Dict[str, Any]] = []
    for entry in entries:
        touched = _entry_atoms(graph, entry) & atom_ids
        if not touched:
            continue
        if entry.get("kind") == "derivation_error":
            entry = {**entry, "atoms": sorted(touched)}
        result.append(entry)
    return result


def reconcile_contradictions(graph: MolGraph, entries) -> List[Dict[str, Any]]:
    """Quita las contradicciones de átomos o enlaces que ya no existen."""
    return [entry for entry in entries if _entry_atoms(graph, entry)]


def drawn_wedges(graph: MolGraph, atom_ids) -> set[tuple]:
    """Cuñas y rayados dibujados dentro de `atom_ids`, con su dirección."""
    return {
        (int(bond.a1_id), int(bond.a2_id),
         getattr(bond.style, "value", bond.style), getattr(bond.stereo, "value", bond.stereo))
        for bond in graph.bonds.values()
        if _bond_is_directional(bond) and bond.a1_id in atom_ids and bond.a2_id in atom_ids
    }


def pending_for_copy(graph: MolGraph, reviews, contradictions, atom_ids, bonds) -> Dict[str, Any]:
    """Decisiones pendientes que viajan con una copia de `atom_ids` y `bonds`."""
    atom_ids = {int(item) for item in atom_ids}
    pairs = {frozenset((int(bond.a1_id), int(bond.a2_id))) for bond in bonds}
    copied_owners = {int(bond.a1_id) for bond in bonds if _bond_is_directional(bond)}
    # Un centro que deja su cuña fuera de la copia no tiene nada que decidir.
    without_wedge = atoms_with_own_wedge(graph) - copied_owners
    copied_reviews = []
    for review in reviews:
        component = {int(item) for item in review.get("component", [])} & atom_ids
        centers = {int(item) for item in review.get("wedge_atoms", [])} & component
        centers = (centers - without_wedge) | (copied_owners & component)
        if centers:
            copied_reviews.append(
                {"component": sorted(component), "wedge_atoms": sorted(centers)}
            )
    copied_entries = []
    for entry in contradictions:
        atoms = _entry_atoms(graph, entry)
        if entry.get("kind") == "derivation_error":
            atoms &= atom_ids
        elif entry.get("kind") == "ez" and frozenset(atoms) not in pairs:
            continue
        if atoms and atoms <= atom_ids:
            copied_entries.append({**entry, "atoms": sorted(atoms)})
    return {"reviews": copied_reviews, "contradictions": copied_entries}


def pending_from_copy(
    graph: MolGraph, copied: Dict[str, Any], id_map: Dict[int, int]
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Traduce :func:`pending_for_copy` a los IDs de la copia pegada."""
    reviews = []
    for review in copied.get("reviews", []) or []:
        component = [id_map[int(a)] for a in review["component"] if int(a) in id_map]
        centers = [id_map[int(a)] for a in review["wedge_atoms"] if int(a) in id_map]
        if component and centers:
            reviews.append(_convention_review(graph, component, centers))
    entries = []
    for entry in copied.get("contradictions", []) or []:
        atoms = [id_map[int(a)] for a in entry["atoms"] if int(a) in id_map]
        if len(atoms) != len(entry["atoms"]):
            continue
        entry = {key: value for key, value in entry.items() if key != "atoms"}
        if entry.get("kind") == "cip":
            entry["id"] = atoms[0]
        elif entry.get("kind") == "ez":
            bond = graph.find_bond_between(*atoms)
            if bond is None:
                continue
            entry["id"] = int(bond.id)
        elif entry.get("kind") == "derivation_error":
            entry["atoms"] = sorted(atoms)
        else:
            continue
        entries.append(entry)
    return reviews, entries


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
    if any(entry.get("kind") == "derivation_error" for entry in detected):
        # No se pudo comprobar: un fallo técnico no resuelve nada.
        return reconcile_contradictions(graph, pending)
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


def current_contradictions(
    graph: MolGraph, pending: Iterable[Dict[str, Any]] = ()
) -> List[Dict[str, Any]]:
    """Todas las contradicciones vigentes: las del dibujo y las pendientes.

    Mira el documento entero. La lista de revisiones históricas decide por qué
    moléculas falta conocer el origen, no cuáles pueden ser contradictorias.
    Si la derivación falla, el resultado incluye `derivation_error`; una lista
    vacía significa siempre que se comprobó y no hay contradicciones.
    """
    detected = contradictions_on_load(graph)
    known = {(entry.get("kind"), entry.get("id")) for entry in detected}
    return detected + [
        entry
        for entry in active_pending_contradictions(graph, pending, detected)
        if (entry.get("kind"), entry.get("id")) not in known
    ]


def contradictions_by_molecule(graph: MolGraph, entries) -> List[List[Dict[str, Any]]]:
    """Agrupa las contradicciones por molécula; cada una se decide aparte."""
    entries = list(entries)
    groups = [[entry for entry in entries if entry.get("kind") == "derivation_error"]]
    located = [entry for entry in entries if entry.get("kind") != "derivation_error"]
    for component in affected_components(graph, located):
        groups.append([entry for entry in located if _entry_atoms(graph, entry) <= component])
    return [group for group in groups if group]


def reflection_fixes_cip(graph: MolGraph, component) -> bool:
    """¿Reflejar la molécula hace coincidir todos sus R/S guardados?

    Si sólo algunos centros están en contradicción, reflejar arregla unos y
    estropea otros. E/Z no cambia nunca al reflejar.
    """
    reflected = deepcopy(graph)
    for atom_id, (_x, y) in reflected_component_positions(graph, component).items():
        reflected.atoms[atom_id].y = y
    return not any(
        entry.get("kind") in {"cip", "derivation_error"}
        for entry in contradictions_in_atoms(
            reflected, contradictions_on_load(reflected), component
        )
    )


def contradictions_on_load(graph: MolGraph) -> List[Dict[str, Any]]:
    """Compara los descriptores guardados con los derivados del dibujo al abrir.

    Devuelve una lista de contradicciones `{kind, id, saved, drawn}` sin
    modificar el grafo ni el archivo. Solo informa sobre átomos/enlaces que ya
    tienen descriptor guardado; un dibujo hecho a mano sin CIP no genera nada.
    """
    contradictions: List[Dict[str, Any]] = []
    if not has_stereo_annotations(graph):
        return contradictions
    try:
        cip, ez, error = derive_drawing_descriptors(graph)
    except Exception as exc:
        cip, ez, error = {}, {}, f"drawing_derivation_failed:{exc}"
    if error:
        return [
            {
                "kind": "derivation_error",
                "id": None,
                "saved": None,
                "drawn": None,
                "error": error,
                # El fallo sólo deja pendientes las moléculas que tenía delante.
                "atoms": sorted(
                    atom_id
                    for component in annotated_components(graph)
                    for atom_id in component
                ),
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
        if derived is None and not double_bond_can_have_ez(graph, bond):
            # Versiones intermedias anotaban E/Z en dobles enlaces de anillo:
            # no significa nada y no puede contradecir al dibujo.
            continue
        contradictions.append(
            {"kind": "ez", "id": int(bond.id), "saved": saved, "drawn": derived}
        )
    return contradictions
