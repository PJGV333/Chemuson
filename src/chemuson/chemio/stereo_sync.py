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
- Doble enlace sin `stereo_ez`: nunca lo gana, aunque sus coordenadas parezcan E
  o Z. Si lo trazó el usuario (`Bond.ez_from_drawing`), su geometría se lee del
  dibujo al exportar.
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
    details["fragments"] = [
        ({atom_of[index] for index in indices if index in atom_of}, smiles)
        for indices, smiles in raw["fragments"]
    ]


def _store_double_bonds(
    graph: MolGraph, raw, atom_of: Dict[int, int], details: Dict[str, Any]
) -> Dict[int, str]:
    """E/Z por ID de enlace; deja en `details` cuáles admiten E/Z.

    `ez_applicable` son los dobles enlaces estereogénicos y `unspecified_bonds`
    los que además no tienen geometría definida en el dibujo. Un doble enlace
    ausente de ambos no puede ser E ni Z (sustituyentes equivalentes, anillo
    pequeño, enlace acumulado).
    """
    ez: Dict[int, str] = {}
    applicable: set[int] = set()
    for begin, end, label in raw:
        if begin not in atom_of or end not in atom_of:
            continue
        bond = graph.find_bond_between(atom_of[begin], atom_of[end])
        if bond is None:
            continue
        applicable.add(int(bond.id))
        if label in {"E", "Z"}:
            ez[int(bond.id)] = label
    details["ez_applicable"] = applicable
    details["unspecified_bonds"] = applicable - set(ez)
    return ez


def _derive_in_process(
    probe: MolGraph, details: Dict[str, Any]
) -> Tuple[Dict[int, str], Dict[int, str], str]:
    """Deriva CIP y E/Z desde el dibujo con RDKit en el proceso principal."""
    from chemuson.chemio import rdkit_io
    from chemuson.chemio._rdkit_worker import drawing_details, drawn_double_bond_descriptors

    try:
        mol, id_map = rdkit_io.molgraph_to_rdkit_with_map(probe)
        rdkit_io._assign_cip_labels(rdkit_io.Chem, mol)
        double_bonds = drawn_double_bond_descriptors(rdkit_io.Chem, mol)
    except Exception as exc:
        return {}, {}, f"drawing_derivation_failed:{exc}"
    reverse = {rd_idx: atom_id for atom_id, rd_idx in id_map.items()}
    try:
        _store_details(details, drawing_details(rdkit_io.Chem, mol), reverse)
    except Exception:
        pass
    cip: Dict[int, str] = {}
    for rd_atom in mol.GetAtoms():
        atom_id = reverse.get(rd_atom.GetIdx())
        if atom_id is not None and rd_atom.HasProp("_CIPCode"):
            label = str(rd_atom.GetProp("_CIPCode")).strip().upper()
            if label in {"R", "S"}:
                cip[atom_id] = label
    return cip, _store_double_bonds(probe, double_bonds, reverse, details), ""


def _derive_isolated(
    probe: MolGraph, details: Dict[str, Any]
) -> Tuple[Dict[int, str], Dict[int, str], str]:
    """Deriva CIP y E/Z desde el dibujo mediante el worker RDKit aislado."""
    from chemuson.chemio.rdkit_safe import drawing_stereo_metadata_isolated

    try:
        metadata, error = drawing_stereo_metadata_isolated(probe, timeout_s=8.0)
    except Exception as exc:
        return {}, {}, f"drawing_stereo_extract_failed:{exc}"
    if not metadata:
        return {}, {}, f"drawing_stereo_extract_failed:{error or 'empty_response'}"
    atom_ids = sorted(probe.atoms)
    atom_of = dict(enumerate(atom_ids))
    _store_details(details, metadata.get("details") or {}, atom_of)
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
    return cip, _store_double_bonds(probe, metadata.get("double_bonds") or [], atom_of, details), ""


def _adjacency(graph: MolGraph) -> Dict[int, list[int]]:
    adjacency: Dict[int, list[int]] = {atom_id: [] for atom_id in graph.atoms}
    for bond in graph.bonds.values():
        if bond.a1_id in adjacency:
            adjacency[bond.a1_id].append(bond.a2_id)
        if bond.a2_id in adjacency:
            adjacency[bond.a2_id].append(bond.a1_id)
    return adjacency


def declares_ez(bond) -> bool:
    """¿Afirma el documento una geometría para este doble enlace?

    Con E/Z guardado o trazado por el usuario. En los demás, las coordenadas
    pueden venir de un generador: que parezcan E o Z no prueba nada.
    """
    return bool(
        str(getattr(bond, "stereo_ez", None) or "").strip()
        or getattr(bond, "ez_from_drawing", False)
    )


def derive_drawing_descriptors(
    graph: MolGraph,
    details: Dict[str, Any] | None = None,
) -> Tuple[Dict[int, str], Dict[int, str], str]:
    """Deriva `(cip_por_atomo, ez_por_enlace, error)` desde el dibujo del grafo.

    `ez_por_enlace` es lo que muestran las coordenadas de los dobles enlaces
    que admiten E/Z, esté o no declarado (:func:`declares_ez`). La percepción
    es la misma en la ruta directa y en el worker aislado. No modifica el grafo.
    Devuelve diccionarios vacíos con `error` cuando la derivación falla; el
    llamador NO debe aplicar nada en ese caso. `details`, si se pasa, recibe lo
    que devuelve `_rdkit_worker.drawing_details` con los IDs del grafo y lo que
    describe :func:`_store_double_bonds`.
    """
    probe = _probe_without_descriptors(graph)
    from chemuson.chemio import rdkit_io

    derive = _derive_in_process if rdkit_io._rdkit_available() else _derive_isolated
    try:
        cip, ez, error = derive(probe, {} if details is None else details)
    except Exception as exc:
        # Un fallo técnico se informa como tal; no debe impedir abrir el archivo.
        return {}, {}, f"drawing_stereo_extract_failed:{type(exc).__name__}"
    if error:
        return {}, {}, error
    return cip, ez, ""


STEREO_CONVENTION_KEY = "stereo_convention"
STEREO_PENDING_KEY = "stereo_pending"
STEREO_PENDING_CONTRADICTIONS_KEY = "stereo_pending_contradictions"
# Las coordenadas del canvas son Qt (+Y hacia abajo). Este valor describe la
# convención completa (coordenadas y cuñas), no una versión del archivo CMSN.
CURRENT_STEREO_CONVENTION = "chemuson_qt_y_down_v1"
# Independiente de la anterior: el documento distingue la geometría E/Z declarada
# de la que sólo resulta del dibujo. Sin esta marca, un doble enlace liso y sin
# declarar pudo dibujarse a propósito.
EZ_CONVENTION_KEY = "stereo_ez_convention"
CURRENT_EZ_CONVENTION = "chemuson_ez_declared_v1"
EZ_PENDING_KEY = "stereo_pending_ez"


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


def component_graph(graph: MolGraph, component) -> MolGraph:
    """Copia de una sola molécula, con los mismos IDs."""
    probe = deepcopy(graph)
    component = {int(item) for item in component}
    for atom_id in list(probe.atoms):
        if int(atom_id) not in component:
            probe.remove_atom(atom_id)
    return probe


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
        "ez": {
            str(key): value
            for key, value in sorted(ez.items())
            if int(key) in bond_ids and declares_ez(graph.bonds[int(key)])
        },
        "error": error or None,
        "unspecified": sorted((details or {}).get("unspecified_centers", set()) & atom_ids),
        "unlabeled": sorted((details or {}).get("unlabeled_centers", set()) & atom_ids),
        # También los que sólo parecen E o Z por sus coordenadas.
        "unspecified_ez": sorted(
            bond_id
            for bond_id in (details or {}).get("ez_applicable", set()) & bond_ids
            if bond_id not in ez or not declares_ez(graph.bonds[bond_id])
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


def release_cut_descriptors(source: MolGraph, part: MolGraph, contradictory=()) -> None:
    """Quita de un recorte los R/S y E/Z que ya no describen lo recortado.

    Un descriptor depende de todos los sustituyentes. Si alguno queda fuera
    manda el dibujo: las cuñas incluidas y la geometría del doble enlace. Un
    centro cuya cuña quedó fuera no tiene configuración conocida.
    """
    cut = {
        int(atom_id)
        for bond in source.bonds.values() if bond.id not in part.bonds
        for atom_id in (bond.a1_id, bond.a2_id) if atom_id in part.atoms
    }
    for atom_id in cut - atoms_with_own_wedge(part):
        part.atoms[atom_id].stereo_cip = None
    for bond in part.bonds.values():
        if bond.stereo_ez and {bond.a1_id, bond.a2_id} & cut and bond.id not in contradictory:
            part.update_bond(bond.id, ez_from_drawing=True)
            if bond.ez_from_drawing:
                bond.stereo_ez = None


def undeclared_double_bonds(graph: MolGraph, bond_ids=None) -> List[int]:
    """Dobles enlaces lisos que no declaran geometría, por ID.

    Los importados sin especificar y los marcados como desconocidos llevan otro
    trazo, así que no aparecen. No usa RDKit: puede incluir enlaces que no
    admiten E/Z.
    """
    return sorted(
        int(bond.id)
        for bond in graph.bonds.values()
        if (bond_ids is None or int(bond.id) in bond_ids)
        and bond.order == 2
        and not bond.is_aromatic
        and _style_of(bond) == BondStyle.PLAIN
        and _stereo_of(bond) == BondStereo.NONE
        and not declares_ez(bond)
    )


def ez_review(graph: MolGraph, bond_ids=None) -> Dict[str, Any]:
    """Dobles enlaces cuya geometría E/Z conviene confirmar.

    Devuelve `bonds` (IDs), `observed` (`{id: "E"|"Z"}`) y `error`. Sin
    `bond_ids` busca en todo el documento y sólo cuenta los que muestran una
    geometría definida; con él, repasa esos pendientes. Si no se pudo comprobar
    una molécula, sus candidatos se conservan sin geometría observada.
    """
    candidates = undeclared_double_bonds(graph, bond_ids)
    result: Dict[str, Any] = {"bonds": [], "observed": {}, "error": ""}
    if not candidates:
        return result
    atoms = {a for i in candidates for a in (graph.bonds[i].a1_id, graph.bonds[i].a2_id)}
    details: Dict[str, Any] = {}
    _cip, observed, error = derive_drawing_descriptors(graph, details)
    molecules = connected_components(graph, atoms)
    if not error:
        checked = [(candidates, observed, details, "")]
    else:
        # Una molécula que RDKit no admite no debe impedir comprobar las demás.
        checked = []
        for molecule in molecules:
            own = [i for i in candidates if graph.bonds[i].a1_id in molecule]
            details = {}
            if len(molecules) > 1 or len(molecule) < len(graph.atoms):
                _cip, observed, error = derive_drawing_descriptors(
                    component_graph(graph, molecule), details
                )
            checked.append((own, observed, details, error))
    for own, observed, details, error in checked:
        if error:
            result["error"] = error
            result["bonds"] += own
            continue
        allowed = observed if bond_ids is None else details.get("ez_applicable", ())
        result["bonds"] += [i for i in own if i in allowed]
        result["observed"].update({i: observed[i] for i in own if i in observed})
    result["bonds"].sort()
    return result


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
    que los de `released` (el usuario quitó su cuña). E/Z sólo se
    actualiza donde ya estaba guardado: resolver un documento no inventa una
    geometría que nadie había especificado.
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
        if str(getattr(bond, "stereo_ez", None) or "").strip():
            bond.stereo_ez = ez.get(int(bond.id))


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


def unverified_entry(atom_ids, error: str) -> Dict[str, Any]:
    """Pendiente de una edición cuyo recálculo falló.

    Los descriptores guardados describen el dibujo anterior: no se borran, pero
    tampoco pueden darse por comprobados. No es una pregunta para el usuario:
    se vuelve a calcular en cuanto RDKit responde.
    """
    return {
        "kind": "derivation_error",
        "id": None,
        "saved": None,
        "drawn": None,
        "error": str(error),
        "atoms": sorted(int(item) for item in atom_ids),
        "after_edit": True,
    }


def split_unverified(entries) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Separa `(ediciones sin comprobar, decisiones del usuario)`."""
    unverified: List[Dict[str, Any]] = []
    decisions: List[Dict[str, Any]] = []
    for entry in entries:
        (unverified if entry.get("after_edit") else decisions).append(entry)
    return unverified, decisions


def unverified_components(graph: MolGraph, entries) -> List[frozenset]:
    """Moléculas cuyos descriptores no se pudieron recalcular tras editar."""
    atoms: set[int] = set()
    for entry in split_unverified(entries)[0]:
        atoms |= _entry_atoms(graph, entry)
    return connected_components(graph, atoms)


def recover_unverified(graph: MolGraph, entries) -> List[Dict[str, Any]]:
    """Reintenta el recálculo pendiente y devuelve lo que siga sin resolver.

    Las moléculas con una decisión abierta del usuario no se tocan.
    """
    unverified, decisions = split_unverified(entries)
    if not unverified:
        return decisions
    # Otro fallo de comprobación no es una decisión: no impide reintentar.
    blocked = pending_atoms(
        graph, [], [entry for entry in decisions if entry.get("kind") != "derivation_error"]
    )
    components = [
        item for item in unverified_components(graph, unverified) if not item & blocked
    ]
    if components and refresh_components(graph, components)["errors"]:
        return decisions + reconcile_contradictions(graph, unverified)
    return decisions


def without_unverified_descriptors(graph: MolGraph, entries) -> MolGraph:
    """Copia sin los descriptores que nadie ha podido comprobar."""
    components = unverified_components(graph, entries)
    if not components:
        return graph
    atoms = set().union(*components)
    clean = deepcopy(graph)
    for atom_id in atoms:
        clean.atoms[atom_id].stereo_cip = None
    for bond in clean.bonds.values():
        if bond.a1_id in atoms:
            bond.stereo_ez = None
    return clean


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
        if entry.get("after_edit") or (entry.get("kind"), entry.get("id")) not in known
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
    details: Dict[str, Any] = {}
    try:
        cip, ez, error = derive_drawing_descriptors(graph, details=details)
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
        if derived is None and int(bond.id) not in details.get("ez_applicable", {int(bond.id)}):
            # Versiones intermedias anotaban E/Z donde no es posible (anillos,
            # =CHF con el H explícito): no puede contradecir al dibujo.
            continue
        contradictions.append(
            {"kind": "ez", "id": int(bond.id), "saved": saved, "drawn": derived}
        )
    return contradictions
