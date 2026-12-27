"""Ejecución aislada de tareas RDKit propensas a fallos nativos."""

from __future__ import annotations

import json
import os
import queue
import subprocess
import sys
import tempfile
import threading
import time
from functools import lru_cache
from pathlib import Path
from typing import Any

from chemuson.chemio import rdkit_helper


def run_rdkit_stereo_extract(
    smiles_or_molblock: str,
    fmt: str = "smiles",
    timeout_s: float = 8.0,
) -> dict[str, Any]:
    """Extrae estereoquímica en subproceso a partir de SMILES o molblock."""
    request = {
        "mode": "text",
        "format": str(fmt),
        "value": str(smiles_or_molblock or ""),
    }
    return _run_worker(request, timeout_s=timeout_s)


def text_to_molblock(
    value: str,
    fmt: str = "smiles",
    timeout_s: float = 8.0,
) -> dict[str, Any]:
    """Convierte SMILES/molblock a molblock mediante worker RDKit aislado."""
    request = {
        "mode": "to_molblock",
        "format": str(fmt),
        "value": str(value or ""),
    }
    return _run_worker(request, timeout_s=timeout_s)


def rdkit_worker_diagnostics(timeout_s: float = 5.0) -> dict[str, Any]:
    """Devuelve diagnóstico del worker RDKit sin importar RDKit en el proceso padre."""
    return _run_worker({"mode": "diagnostics"}, timeout_s=timeout_s)


def smiles_depict_candidates_isolated(
    smiles: str,
    *,
    target_bond_length: float = 40.0,
    timeout_s: float = 15.0,
) -> tuple[list[dict[str, object]], str | None]:
    """Genera candidatos de depiction SMILES mediante worker RDKit aislado."""
    request = {
        "mode": "smiles_depict_candidates",
        "smiles": str(smiles or ""),
        "target_bond_length": float(target_bond_length or 40.0),
    }
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        diagnostics = {
            key: response.get(key)
            for key in ("error", "detail", "python_executable", "worker_path", "worker_file", "returncode", "stderr", "stdout")
            if response.get(key) not in {None, ""}
        }
        return [], "; ".join(f"{key}={value}" for key, value in diagnostics.items()) or "worker_error"
    candidates = response.get("candidates", [])
    if not isinstance(candidates, list):
        return [], "invalid_candidates"
    return [candidate for candidate in candidates if isinstance(candidate, dict)], None


def _apply_stereo_metadata_to_graph(graph, metadata: Any) -> None:
    """Transfiere descriptores RDKit por índice CTAB al grafo ChemIO."""
    if not isinstance(metadata, dict):
        return
    atoms = [graph.atoms[atom_id] for atom_id in sorted(graph.atoms)]
    for entry in metadata.get("chiral_centers", []):
        if not isinstance(entry, dict):
            continue
        atom_idx = int(entry.get("atom_idx", -1))
        if 0 <= atom_idx < len(atoms):
            cip = str(entry.get("cip", "") or "").strip().upper()
            if cip in {"R", "S"}:
                atoms[atom_idx].stereo_cip = cip

    for entry in metadata.get("stereo_bonds", []):
        if not isinstance(entry, dict):
            continue
        a1_idx = int(entry.get("begin_atom_idx", -1))
        a2_idx = int(entry.get("end_atom_idx", -1))
        if not (0 <= a1_idx < len(atoms) and 0 <= a2_idx < len(atoms)):
            continue
        pair = {int(atoms[a1_idx].id), int(atoms[a2_idx].id)}
        descriptor = str(entry.get("stereo", "") or "").strip().upper()
        if descriptor not in {"E", "Z"}:
            continue
        for bond in graph.bonds.values():
            if {int(bond.a1_id), int(bond.a2_id)} == pair and int(bond.order) == 2:
                bond.stereo_ez = descriptor
                break


def smiles_to_molgraph_isolated(
    smiles: str,
    timeout_s: float = 8.0,
):
    """Convierte SMILES a `MolGraph` usando RDKit aislado + parser local."""
    response = text_to_molblock(smiles, fmt="smiles", timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    molblock = str(response.get("molblock", "") or "")
    if not molblock.strip():
        return None, "empty_molblock"
    try:
        # Import local para evitar ciclos en carga de módulo.
        from chemuson.chemio.rdkit_io import _molfile_to_molgraph_with_stereo_metadata

        metadata = response.get("metadata")
        graph = _molfile_to_molgraph_with_stereo_metadata(
            molblock,
            stereo_metadata=metadata if isinstance(metadata, dict) else {},
        )
        return graph, None
    except Exception as exc:
        return None, str(exc)


def molgraph_to_molblock_isolated(
    graph,
    timeout_s: float = 8.0,
) -> tuple[str | None, str | None]:
    """Serializa un grafo ChemIO a MOL mediante el worker RDKit aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_to_molblock",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    raw_molblock = str(response.get("molblock", "") or "")
    if not raw_molblock.strip():
        return None, "empty_molblock"
    # Preservar la primera línea en blanco del encabezado V2000 (título vacío).
    return raw_molblock.rstrip("\r\n"), None


def drawing_stereo_metadata_isolated(
    graph,
    timeout_s: float = 8.0,
) -> tuple[dict[str, Any] | None, str | None]:
    """Deriva centros CIP y E/Z del dibujo de un grafo en una sola llamada al worker.

    El payload viaja con `flip_y=True` para que la percepción coincida con la
    orientación química estándar. Devuelve `(metadata, error)`; `metadata` lleva
    `chiral_centers` (índices RDKit del mol del worker, en el orden de
    `sorted(graph.atoms)` por id) y `double_bond_descriptors`.
    """
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_stereo_extract",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    return {
        "chiral_centers": response.get("chiral_centers", []),
        "double_bond_descriptors": response.get("double_bond_descriptors", []),
        "double_bonds": response.get("double_bonds", []),
        "details": response.get("details", {}),
    }, None


def cml_stereo(graph, standard: dict[str, Any] | None = None, timeout_s: float = 8.0) -> dict[str, Any]:
    """Estereoquímica entre el grafo y CML estándar, en directo o aislado.

    Sin `standard`, describe el grafo con `atomParity` y `bondStereo`. Con él,
    interpreta esas indicaciones y las devuelve junto a lo que muestra el dibujo.
    """
    mode = "cml_stereo" if standard is None else "cml_stereo_read"
    request = _graph_request_payload(graph, [], mode, flip_y=True)
    if standard is not None:
        request.update(standard)
        for atom in request["atoms"]:
            atom["stereo_cip"] = None
        for bond in request["bonds"]:
            bond["stereo_ez"], bond["ez_from_drawing"] = None, False
    return _run_stereo_mode(request, timeout_s)


def compare_stereo(graph, format_name: str, target, timeout_s: float = 8.0) -> dict[str, Any]:
    """Compara la estereoquímica del grafo con la de un texto ya generado.

    `target` es el texto, o el grafo que otro lector obtendría de un CML.
    """
    request = _graph_request_payload(graph, [], "compare_stereo", flip_y=True)
    request["format"] = format_name
    request["target"] = (
        target if isinstance(target, str)
        else _graph_request_payload(target, [], "compare_stereo", flip_y=True)
    )
    return _run_stereo_mode(request, timeout_s)


def _run_stereo_mode(request: dict[str, Any], timeout_s: float) -> dict[str, Any]:
    """Ejecuta el modo en este proceso si RDKit está cargado; si no, aislado."""
    from chemuson.chemio import _rdkit_worker, rdkit_io

    if not rdkit_io._rdkit_available():
        return _run_worker(request, timeout_s=timeout_s)
    handler = {
        "cml_stereo": _rdkit_worker._handle_cml_stereo_mode,
        "cml_stereo_read": _rdkit_worker._handle_cml_stereo_read_mode,
        "compare_stereo": _rdkit_worker._handle_compare_stereo_mode,
    }[request["mode"]]
    try:
        return handler(rdkit_io.Chem, request)
    except Exception as exc:
        return {"ok": False, "error": f"{request['mode']}_failed", "detail": str(exc)}


def molgraph_to_smiles_isolated(
    graph,
    timeout_s: float = 5.0,
) -> tuple[str | None, str | None]:
    """Convierte un `MolGraph` a SMILES usando RDKit en un proceso aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_to_smiles",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    smiles = str(response.get("smiles", "") or "").strip()
    if not smiles:
        return None, "empty_smiles"
    return smiles, None


@lru_cache(maxsize=256)
def _smiles_validation_error(smiles: str, timeout_s: float) -> str:
    response = _run_worker({"mode": "validate_smiles", "value": smiles}, timeout_s=timeout_s)
    if response.get("ok"):
        return ""
    error = str(response.get("error", "worker_error"))
    if not error.startswith("invalid_smiles"):
        # Fallo de infraestructura: no se memoriza.
        raise RuntimeError(error)
    return error


def smiles_validation_error_isolated(smiles: str, timeout_s: float = 5.0) -> str | None:
    """Error si RDKit no puede leer `smiles`; `None` si es legible.

    Tampoco hay veredicto cuando RDKit no está disponible: el escritor interno
    existe precisamente para ese caso y su salida se devuelve sin validar.
    """
    try:
        return _smiles_validation_error(str(smiles), float(timeout_s)) or None
    except RuntimeError:
        return None


def molgraph_to_inchi_isolated(
    graph,
    timeout_s: float = 5.0,
) -> tuple[str | None, str | None]:
    """Convierte un `MolGraph` a InChI usando RDKit en un proceso aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_to_inchi",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    inchi = str(response.get("inchi", "") or "").strip()
    if not inchi:
        return None, "empty_inchi"
    return inchi, None


def molecular_descriptors_isolated(
    graph,
    timeout_s: float = 5.0,
) -> tuple[dict[str, Any] | None, str | None]:
    """Calcula descriptores RDKit en un worker aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_descriptors",
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, _worker_error_text(response)
    descriptors = response.get("descriptors", {})
    if not isinstance(descriptors, dict):
        return None, "invalid_descriptors"
    return descriptors, None


def conformer_3d_isolated(
    graph,
    timeout_s: float = 8.0,
) -> tuple[dict[int, tuple[float, float, float]] | None, dict[str, Any], str | None]:
    """Genera conformación 3D RDKit en un worker aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_conformer3d",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, {}, str(response.get("error", "worker_error"))
    positions, error = _positions3d_from_response(response)
    if error:
        return None, {}, error
    if not positions:
        return None, {}, "empty_positions"
    metadata = _metadata_with_frames(response)
    return positions, metadata, None


def conformer_3d_stream_isolated(
    graph,
    *,
    forcefield: str = "MMFF94",
    max_iters: int = 200,
    seed: int = 0xC0FFEE,
    timeout_s: float = 20.0,
    cancel_event: threading.Event | None = None,
):
    """Genera conformero y emite etapas verificables desde el worker RDKit aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_conformer3d_stream",
        flip_y=True,
    )
    request.update(
        {
            "forcefield": str(forcefield or "MMFF94"),
            "max_iters": int(max_iters or 200),
            "seed": int(seed),
        }
    )
    started = time.monotonic()
    last_stage: str | None = None
    for event in _run_worker_stream(
        request, timeout_s=timeout_s, cancel_event=cancel_event
    ):
        if event.get("event") == "progress":
            last_stage = str(event.get("stage") or last_stage or "") or None
        if event.get("event") in {"error", "cancelled"}:
            diagnostics = event.get("diagnostics")
            if not isinstance(diagnostics, dict):
                diagnostics = {
                    "error_code": event.get("error", event.get("event")),
                    "stage": event.get("stage") or last_stage or "worker_start",
                    "detail": event.get("detail", ""),
                    "graph": _graph_diagnostics(graph),
                    "timings_s": {"total": max(0.0, time.monotonic() - started)},
                    "worker": {
                        key: event[key]
                        for key in ("returncode", "python_executable", "worker_path")
                        if event.get(key) is not None
                    },
                }
            yield {**event, "diagnostics": diagnostics}
            continue
        yield event


def _graph_diagnostics(graph) -> dict[str, Any]:
    atoms = list(getattr(graph, "atoms", {}).values())
    bonds = list(getattr(graph, "bonds", {}).values())
    elements: dict[str, int] = {}
    for atom in atoms:
        symbol = str(getattr(atom, "element", "?"))
        elements[symbol] = elements.get(symbol, 0) + 1
    return {
        "atom_count": len(atoms),
        "bond_count": len(bonds),
        "element_counts": dict(sorted(elements.items())),
        "formal_charge": sum(
            int(getattr(atom, "charge", 0) or 0) for atom in atoms
        ),
        "stereocenter_count": sum(
            bool(getattr(atom, "stereo_cip", None)) for atom in atoms
        ),
        "stereo_bond_count": sum(
            bool(getattr(bond, "stereo_ez", None)) for bond in bonds
        ),
    }


def optimize_3d_isolated(
    graph,
    *,
    coordinates: dict[int, tuple[float, float, float]] | None = None,
    forcefield: str = "MMFF94",
    max_iters: int = 200,
    steps_per_update: int = 25,
    seed: int = 0xC0FFEE,
    timeout_s: float = 20.0,
) -> tuple[dict[int, tuple[float, float, float]] | None, dict[str, Any], str | None]:
    """Optimiza conformación 3D RDKit en un proceso aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_optimize3d",
        flip_y=True,
    )
    request.update(
        {
            "forcefield": str(forcefield or "MMFF94"),
            "max_iters": int(max_iters or 200),
            "steps_per_update": int(steps_per_update or 25),
            "seed": int(seed),
            "coordinates": _coordinates_payload(coordinates or {}),
        }
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, {}, str(response.get("error", "worker_error"))
    positions, error = _positions3d_from_response(response)
    if error:
        return None, {}, error
    if not positions:
        return None, {}, "empty_positions"
    metadata = _metadata_with_frames(response)
    return positions, metadata, None


def optimize_3d_stream_isolated(
    graph,
    *,
    coordinates: dict[int, tuple[float, float, float]] | None = None,
    forcefield: str = "MMFF94",
    max_iters: int = 200,
    steps_per_update: int = 25,
    seed: int = 0xC0FFEE,
    fixed_atom_ids: set[int] | tuple[int, ...] = (),
    timeout_s: float = 20.0,
    cancel_event: threading.Event | None = None,
):
    """Emite eventos NDJSON de optimización conforme llegan del worker RDKit."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_optimize3d_stream",
        flip_y=True,
    )
    request.update(
        {
            "forcefield": str(forcefield or "MMFF94"),
            "max_iters": int(max_iters or 200),
            "steps_per_update": int(steps_per_update or 25),
            "seed": int(seed),
            "coordinates": _coordinates_payload(coordinates or {}),
            "fixed_atom_ids": sorted({int(atom_id) for atom_id in fixed_atom_ids}),
        }
    )
    yield from _run_worker_stream(request, timeout_s=timeout_s, cancel_event=cancel_event)


def clean2d_isolated(
    graph,
    timeout_s: float = 8.0,
) -> tuple[dict[int, tuple[float, float]] | None, str | None]:
    """Genera coordenadas 2D limpias usando RDKit en un worker aislado.

    Construye el Mol desde el grafo, llama Compute2DCoords y devuelve
    posiciones 2D mapeadas por atom_id del grafo original.

    Args:
        graph: MolGraph de Chemuson.
        timeout_s: Timeout en segundos.

    Returns:
        Tupla (posiciones, error) donde posiciones mapea atom_id -> (x, y).
    """
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=[],
        mode="graph_clean2d",
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return None, str(response.get("error", "worker_error"))
    positions, error = _positions2d_from_response(response)
    if error:
        return None, error
    positions = _project_missing_clean2d_hydrogens(graph, positions)
    if not positions:
        return None, "empty_positions"
    return positions, None


def _positions2d_from_response(response: dict[str, Any]) -> tuple[dict[int, tuple[float, float]], str | None]:
    raw_positions = response.get("positions", {})
    if not isinstance(raw_positions, dict):
        return {}, "invalid_positions"
    positions: dict[int, tuple[float, float]] = {}
    try:
        for atom_id, coords in raw_positions.items():
            if not isinstance(coords, (list, tuple)) or len(coords) < 2:
                continue
            positions[int(atom_id)] = (float(coords[0]), float(coords[1]))
    except Exception as exc:
        return {}, str(exc)
    return positions, None


def _positions3d_from_response(response: dict[str, Any]) -> tuple[dict[int, tuple[float, float, float]], str | None]:
    raw_positions = response.get("positions", {})
    if not isinstance(raw_positions, dict):
        return {}, "invalid_positions"
    positions: dict[int, tuple[float, float, float]] = {}
    try:
        for atom_id, coords in raw_positions.items():
            if not isinstance(coords, (list, tuple)) or len(coords) != 3:
                continue
            positions[int(atom_id)] = (float(coords[0]), float(coords[1]), float(coords[2]))
    except Exception as exc:
        return {}, str(exc)
    return positions, None


def _metadata_with_frames(response: dict[str, Any]) -> dict[str, Any]:
    metadata = response.get("metadata", {})
    if not isinstance(metadata, dict):
        metadata = {}
    else:
        metadata = dict(metadata)
    frames = response.get("frames", [])
    if isinstance(frames, list):
        metadata["frames"] = frames
    return metadata


def _project_missing_clean2d_hydrogens(
    graph,
    positions: dict[int, tuple[float, float]],
) -> dict[int, tuple[float, float]]:
    """Completa H explícitos omitidos por RemoveHs conservando vectores locales."""
    projected = dict(positions)
    atoms = getattr(graph, "atoms", {}) or {}
    bonds = getattr(graph, "bonds", {}) or {}
    if not atoms or not bonds:
        return projected

    adjacency: dict[int, list[int]] = {}
    for bond in bonds.values():
        try:
            a1 = int(bond.a1_id)
            a2 = int(bond.a2_id)
        except Exception:
            continue
        adjacency.setdefault(a1, []).append(a2)
        adjacency.setdefault(a2, []).append(a1)

    for atom_id, atom in atoms.items():
        try:
            aid = int(atom_id)
        except Exception:
            continue
        if getattr(atom, "element", None) != "H" or aid in projected:
            continue
        candidates: list[tuple[float, float]] = []
        for anchor_id in adjacency.get(aid, []):
            anchor = atoms.get(anchor_id)
            if anchor is None or anchor_id not in projected:
                continue
            dx = float(getattr(atom, "x", 0.0)) - float(getattr(anchor, "x", 0.0))
            dy = float(getattr(atom, "y", 0.0)) - float(getattr(anchor, "y", 0.0))
            ax, ay = projected[anchor_id]
            candidates.append((ax + dx, ay + dy))
        if candidates:
            projected[aid] = (
                sum(x for x, _y in candidates) / len(candidates),
                sum(y for _x, y in candidates) / len(candidates),
            )
    return projected


def _coordinates_payload(coordinates: dict[int, tuple[float, float, float]]) -> dict[str, list[float]]:
    payload: dict[str, list[float]] = {}
    for atom_id, coords in coordinates.items():
        if not isinstance(coords, (list, tuple)) or len(coords) != 3:
            continue
        payload[str(int(atom_id))] = [float(coords[0]), float(coords[1]), float(coords[2])]
    return payload


def is_rdkit_worker_available(timeout_s: float = 5.0) -> bool:
    """Smoke-check liviano para saber si el worker RDKit está utilizable."""
    result = run_rdkit_stereo_extract("CC", fmt="smiles", timeout_s=timeout_s)
    return bool(result.get("ok"))


def stereo_descriptors_for_chain(
    graph,
    chain_atom_ids: list[int],
    timeout_s: float = 8.0,
) -> list[str]:
    """Obtiene designadores estereo para una cadena orientada usando worker aislado."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=chain_atom_ids,
        mode="graph",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return []
    descriptors = response.get("descriptors", [])
    if not isinstance(descriptors, list):
        return []
    return [str(item) for item in descriptors if str(item).strip()]


def advanced_stereo_descriptors_for_chain(
    graph,
    chain_atom_ids: list[int],
    timeout_s: float = 8.0,
) -> list[str]:
    """Obtiene designadores estereo avanzados (M/P, R_a/S_a, endo/exo, si/re)."""
    request = _graph_request_payload(
        graph=graph,
        chain_atom_ids=chain_atom_ids,
        mode="advanced_graph",
        flip_y=True,
    )
    response = _run_worker(request, timeout_s=timeout_s)
    if not response.get("ok"):
        return []
    descriptors = response.get("descriptors", [])
    if not isinstance(descriptors, list):
        return []
    return [str(item) for item in descriptors if str(item).strip()]


def _graph_request_payload(
    graph,
    chain_atom_ids: list[int],
    mode: str,
    *,
    flip_y: bool = False,
) -> dict[str, Any]:
    """Serializa un grafo interno para el worker aislado de RDKit."""
    def _payload_y(value: float) -> float:
        coord = float(value)
        if coord == 0.0:
            return 0.0
        return -coord if flip_y else coord

    return {
        "mode": str(mode),
        "chain": [int(atom_id) for atom_id in chain_atom_ids],
        "atoms": [
            {
                "id": int(atom.id),
                "element": str(atom.element),
                "x": float(getattr(atom, "x", 0.0)),
                "y": _payload_y(getattr(atom, "y", 0.0)),
                "formal_charge": int(getattr(atom, "formal_charge", getattr(atom, "charge", 0)) or 0),
                "isotope": getattr(atom, "isotope", None),
                "radical_electrons": int(getattr(atom, "radical_electrons", 0) or 0),
                "stereo_cip": getattr(atom, "stereo_cip", None),
                "stereo_axial": getattr(atom, "stereo_axial", None),
                "stereo_helical": getattr(atom, "stereo_helical", None),
                "stereo_si_re": getattr(atom, "stereo_si_re", None),
            }
            for atom in sorted(getattr(graph, "atoms", {}).values(), key=lambda a: a.id)
        ],
        "bonds": [
            {
                "id": int(bond.id),
                "a1_id": int(bond.a1_id),
                "a2_id": int(bond.a2_id),
                "order": int(getattr(bond, "order", 1) or 1),
                "is_aromatic": bool(getattr(bond, "is_aromatic", False)),
                "style": str(getattr(getattr(bond, "style", None), "value", getattr(bond, "style", ""))),
                "stereo": str(getattr(getattr(bond, "stereo", None), "value", getattr(bond, "stereo", ""))),
                "donor_atom_id": getattr(bond, "donor_atom_id", None),
                "stereo_ez": getattr(bond, "stereo_ez", None),
                "ez_from_drawing": bool(getattr(bond, "ez_from_drawing", False)),
                "stereo_axial": getattr(bond, "stereo_axial", None),
                "stereo_endo_exo": getattr(bond, "stereo_endo_exo", None),
                "stereo_helical": getattr(bond, "stereo_helical", None),
            }
            for bond in sorted(getattr(graph, "bonds", {}).values(), key=lambda b: b.id)
        ],
    }


def _worker_path() -> Path:
    return Path(__file__).with_name("_rdkit_worker.py")


def _run_worker(request: dict[str, Any], timeout_s: float) -> dict[str, Any]:
    """Ejecuta worker RDKit aislado en Python o dentro del EXE congelado."""
    frozen = bool(getattr(sys, "frozen", False))
    worker = _worker_path()
    worker_label = "frozen:chemuson.chemio._rdkit_worker" if frozen else str(worker)
    base = {"python_executable": sys.executable, "worker_path": worker_label}
    timeout = max(1.0, float(timeout_s))

    answer = rdkit_helper.request(request, timeout)
    if answer is not None:
        return {**base, **answer}
    if frozen:
        return _run_frozen_worker(request, timeout=timeout, base=base)

    try:
        proc = subprocess.run(
            [sys.executable, str(worker)],
            input=json.dumps(request),
            text=True,
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": "timeout", **base}
    except OSError as exc:
        return {
            "ok": False,
            "error": "worker_start_failed",
            "detail": str(exc),
            **base,
        }
    except Exception as exc:
        return {"ok": False, "error": "worker_start_failed", "detail": str(exc), **base}

    if proc.returncode != 0:
        payload = {
            "ok": False,
            "returncode": int(proc.returncode),
            "stderr": (proc.stderr or "").strip(),
            "stdout": (proc.stdout or "").strip(),
            **base,
        }
        if proc.returncode < 0:
            payload["error"] = f"worker_exit_signal:{-proc.returncode}"
        else:
            payload["error"] = f"worker_exit_code:{proc.returncode}"
        return payload
    return _parse_worker_response(proc.stdout or "", base, stderr=proc.stderr or "")


def _run_frozen_worker(
    request: dict[str, Any],
    *,
    timeout: float,
    base: dict[str, str],
) -> dict[str, Any]:
    """Run the embedded worker mode using JSON files, independent of console IO."""
    try:
        with tempfile.TemporaryDirectory(prefix="chemuson-rdkit-worker-") as temporary:
            root = Path(temporary)
            request_path = root / "request.json"
            response_path = root / "response.json"
            request_path.write_text(json.dumps(request), encoding="utf-8")
            environment = os.environ.copy()
            environment["CHEMUSON_INTERNAL_RDKIT_WORKER"] = "1"
            command = [
                sys.executable,
                "--chemuson-internal-rdkit-worker",
                str(request_path),
                str(response_path),
            ]
            options: dict[str, Any] = {}
            if os.name == "nt":
                options["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0)
            try:
                proc = subprocess.run(
                    command,
                    stdin=subprocess.DEVNULL,
                    capture_output=True,
                    text=True,
                    env=environment,
                    timeout=timeout,
                    check=False,
                    **options,
                )
            except subprocess.TimeoutExpired:
                return {"ok": False, "error": "timeout", **base}
            except OSError as exc:
                return {
                    "ok": False,
                    "error": "worker_start_failed",
                    "detail": str(exc),
                    **base,
                }
            except Exception as exc:
                return {"ok": False, "error": "worker_start_failed", "detail": str(exc), **base}

            if proc.returncode != 0:
                error = (
                    f"worker_exit_signal:{-proc.returncode}"
                    if proc.returncode < 0
                    else f"worker_exit_code:{proc.returncode}"
                )
                return {
                    "ok": False,
                    "error": error,
                    "returncode": int(proc.returncode),
                    "stdout": (proc.stdout or "").strip(),
                    "stderr": (proc.stderr or "").strip(),
                    **base,
                }
            if not response_path.is_file():
                return {
                    "ok": False,
                    "error": "worker_no_response",
                    "stdout": (proc.stdout or "").strip(),
                    "stderr": (proc.stderr or "").strip(),
                    **base,
                }
            try:
                output = response_path.read_text(encoding="utf-8")
            except OSError as exc:
                return {"ok": False, "error": "invalid_worker_json", "detail": str(exc), **base}
            return _parse_worker_response(output, base, stderr=proc.stderr or "")
    except OSError as exc:
        return {"ok": False, "error": "worker_start_failed", "detail": str(exc), **base}


def _parse_worker_response(
    output: str,
    base: dict[str, str],
    *,
    stderr: str = "",
) -> dict[str, Any]:
    try:
        data = json.loads(output or "{}")
    except Exception:
        return {
            "ok": False,
            "error": "invalid_worker_json",
            "stdout": output.strip()[-4000:],
            "stderr": stderr.strip()[-4000:],
            **base,
        }
    if not isinstance(data, dict):
        return {"ok": False, "error": "invalid_worker_payload", **base}
    data.setdefault("python_executable", sys.executable)
    data.setdefault("worker_path", base["worker_path"])
    return data


def _worker_error_text(response: dict[str, Any]) -> str:
    error = str(response.get("error", "worker_error"))
    detail = str(response.get("detail", "") or response.get("stderr", "") or "").strip()
    if detail:
        return f"{error}: {detail[:500]}"
    return error


def _run_worker_stream(
    request: dict[str, Any],
    *,
    timeout_s: float,
    cancel_event: threading.Event | None = None,
):
    """Lee eventos NDJSON en paralelo y termina el hijo ante cancelación/timeout."""
    if cancel_event is not None and cancel_event.is_set():
        yield {"event": "cancelled", "ok": False, "error": "cancelled"}
        return

    if bool(getattr(sys, "frozen", False)):
        yield from _run_worker_stream_frozen(
            request, timeout_s=timeout_s, cancel_event=cancel_event
        )
        return

    worker = _worker_path()
    command = [sys.executable, str(worker)]
    try:
        process = subprocess.Popen(
            command,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
        )
    except Exception as exc:
        yield {
            "event": "error",
            "ok": False,
            "error": "worker_start_failed",
            "detail": str(exc),
        }
        return

    messages: queue.Queue[tuple[str, str | None]] = queue.Queue()
    stderr_parts: list[str] = []

    def read_stdout() -> None:
        try:
            if process.stdout is not None:
                for line in process.stdout:
                    messages.put(("line", line))
        finally:
            messages.put(("stdout_end", None))

    def read_stderr() -> None:
        if process.stderr is None:
            return
        retained = 0
        try:
            for line in process.stderr:
                if retained < 8192:
                    stderr_parts.append(line)
                    retained += len(line)
        except (OSError, ValueError):
            return

    stdout_thread = threading.Thread(target=read_stdout, daemon=True)
    stderr_thread = threading.Thread(target=read_stderr, daemon=True)
    stdout_thread.start()
    stderr_thread.start()
    terminal_event: dict[str, Any] | None = None
    last_stage: str | None = None
    deadline = time.monotonic() + max(0.01, float(timeout_s))
    try:
        if process.stdin is not None:
            process.stdin.write(json.dumps(request))
            process.stdin.close()

        stdout_finished = False
        while not stdout_finished:
            if cancel_event is not None and cancel_event.is_set():
                _terminate_stream_process(process)
                cancelled = {"event": "cancelled", "ok": False, "error": "cancelled"}
                if last_stage is not None:
                    cancelled["stage"] = last_stage
                yield cancelled
                return
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                _terminate_stream_process(process)
                timed_out = {"event": "error", "ok": False, "error": "timeout"}
                if last_stage is not None:
                    timed_out["stage"] = last_stage
                yield timed_out
                return
            try:
                kind, raw_line = messages.get(timeout=min(0.05, remaining))
            except queue.Empty:
                continue
            if kind == "stdout_end":
                stdout_finished = True
                continue
            try:
                payload = json.loads(raw_line or "")
            except (TypeError, json.JSONDecodeError):
                _terminate_stream_process(process)
                yield {"event": "error", "ok": False, "error": "invalid_worker_json"}
                return
            if not isinstance(payload, dict):
                _terminate_stream_process(process)
                yield {"event": "error", "ok": False, "error": "invalid_worker_payload"}
                return
            if payload.get("event") == "progress":
                reported_stage = payload.get("stage")
                if reported_stage:
                    last_stage = str(reported_stage)
            if payload.get("event") in {"done", "error", "cancelled"}:
                terminal_event = payload
            else:
                yield payload

        remaining = max(0.0, deadline - time.monotonic())
        try:
            returncode = process.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            _terminate_stream_process(process)
            yield {"event": "error", "ok": False, "error": "timeout"}
            return
        if returncode != 0:
            detail = "".join(stderr_parts).strip()[-4000:]
            error = "worker_exit_signal" if returncode < 0 else "worker_exit_code"
            yield {
                "event": "error",
                "ok": False,
                "error": error,
                "returncode": int(returncode),
                "detail": detail,
            }
            return
        if terminal_event is None:
            detail = "".join(stderr_parts).strip()[-4000:]
            yield {
                "event": "error",
                "ok": False,
                "error": "missing_terminal_event",
                "detail": detail,
            }
            return
        yield terminal_event
    finally:
        if process.poll() is None:
            _terminate_stream_process(process)
        for pipe in (process.stdin, process.stdout, process.stderr):
            if pipe is not None:
                try:
                    pipe.close()
                except (OSError, ValueError):
                    pass
        stdout_thread.join(timeout=0.25)
        stderr_thread.join(timeout=0.25)


def _run_worker_stream_frozen(
    request: dict[str, Any],
    *,
    timeout_s: float,
    cancel_event: threading.Event | None = None,
):
    """Transmite eventos NDJSON del worker interno congelado vía archivo de respuesta.

    En una aplicación congelada ``sys.executable`` es el propio binario, por lo
    que el worker se relanza en modo interno (``--chemuson-internal-rdkit-worker``)
    y el flujo NDJSON se lee del archivo de respuesta en lugar de stdout.
    """
    base = {
        "python_executable": sys.executable,
        "worker_path": "frozen:chemuson.chemio._rdkit_worker",
    }
    if cancel_event is not None and cancel_event.is_set():
        yield {"event": "cancelled", "ok": False, "error": "cancelled", **base}
        return

    with tempfile.TemporaryDirectory(prefix="chemuson-rdkit-stream-") as temporary:
        root = Path(temporary)
        request_path = root / "request.json"
        response_path = root / "response.json"
        request_path.write_text(json.dumps(request), encoding="utf-8")
        environment = os.environ.copy()
        environment["CHEMUSON_INTERNAL_RDKIT_WORKER"] = "1"
        options: dict[str, Any] = {}
        if os.name == "nt":
            options["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        try:
            process = subprocess.Popen(
                [
                    sys.executable,
                    "--chemuson-internal-rdkit-worker",
                    str(request_path),
                    str(response_path),
                ],
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=environment,
                **options,
            )
        except Exception as exc:
            yield {
                "event": "error",
                "ok": False,
                "error": "worker_start_failed",
                "detail": str(exc),
                **base,
            }
            return

        messages: queue.Queue[tuple[str, str | None]] = queue.Queue()
        stderr_parts: list[str] = []

        def read_stderr() -> None:
            retained = 0
            try:
                if process.stderr is not None:
                    for line in process.stderr:
                        if retained < 8192:
                            stderr_parts.append(line)
                            retained += len(line)
            except (OSError, ValueError):
                return

        stderr_thread = threading.Thread(target=read_stderr, daemon=True)
        stderr_thread.start()

        def tail_response_file() -> None:
            stream = None
            try:
                while True:
                    if stream is None:
                        try:
                            stream = response_path.open(
                                "r", encoding="utf-8", errors="replace"
                            )
                        except FileNotFoundError:
                            if process.poll() is not None:
                                break
                            time.sleep(0.02)
                            continue
                    line = stream.readline()
                    if line:
                        messages.put(("line", line))
                        continue
                    if process.poll() is not None:
                        # Drenado final: el proceso ya terminó y descargó su
                        # búfer; capturar cualquier resto sin-newline.
                        try:
                            rest = stream.read()
                        except OSError:
                            rest = ""
                        if rest:
                            if not rest.endswith("\n"):
                                rest += "\n"
                            messages.put(("line", rest))
                        break
                    time.sleep(0.02)
            finally:
                if stream is not None:
                    try:
                        stream.close()
                    except OSError:
                        pass
                messages.put(("stream_end", None))

        tail_thread = threading.Thread(target=tail_response_file, daemon=True)
        tail_thread.start()

        terminal_event: dict[str, Any] | None = None
        last_stage: str | None = None
        deadline = time.monotonic() + max(0.01, float(timeout_s))
        stream_finished = False
        while not stream_finished:
            if cancel_event is not None and cancel_event.is_set():
                _terminate_stream_process(process)
                cancelled = {"event": "cancelled", "ok": False, "error": "cancelled", **base}
                if last_stage is not None:
                    cancelled["stage"] = last_stage
                yield cancelled
                return
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                _terminate_stream_process(process)
                timed_out = {"event": "error", "ok": False, "error": "timeout", **base}
                if last_stage is not None:
                    timed_out["stage"] = last_stage
                yield timed_out
                return
            try:
                kind, raw_line = messages.get(timeout=min(0.05, remaining))
            except queue.Empty:
                continue
            if kind == "stream_end":
                stream_finished = True
                continue
            try:
                payload = json.loads(raw_line or "")
            except (TypeError, json.JSONDecodeError):
                _terminate_stream_process(process)
                yield {"event": "error", "ok": False, "error": "invalid_worker_json", **base}
                return
            if not isinstance(payload, dict):
                _terminate_stream_process(process)
                yield {"event": "error", "ok": False, "error": "invalid_worker_payload", **base}
                return
            if payload.get("ok") is False and payload.get("event") is None and "error" in payload:
                payload = {"event": "error", **payload}
            if payload.get("event") == "progress":
                reported_stage = payload.get("stage")
                if reported_stage:
                    last_stage = str(reported_stage)
            if payload.get("event") in {"done", "error", "cancelled"}:
                terminal_event = payload
            else:
                yield payload

        remaining = max(0.0, deadline - time.monotonic())
        try:
            returncode = process.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            _terminate_stream_process(process)
            yield {"event": "error", "ok": False, "error": "timeout", **base}
            return
        if process.poll() is None:
            _terminate_stream_process(process)
        for pipe in (process.stdout, process.stderr):
            if pipe is not None:
                try:
                    pipe.close()
                except (OSError, ValueError):
                    pass
        stderr_thread.join(timeout=0.25)
        tail_thread.join(timeout=0.25)
        if returncode != 0:
            detail = "".join(stderr_parts).strip()[-4000:]
            error = "worker_exit_signal" if returncode < 0 else "worker_exit_code"
            yield {
                "event": "error",
                "ok": False,
                "error": error,
                "returncode": int(returncode),
                "detail": detail,
                **base,
            }
            return
        if terminal_event is None:
            detail = "".join(stderr_parts).strip()[-4000:]
            yield {
                "event": "error",
                "ok": False,
                "error": "missing_terminal_event",
                "detail": detail,
                **base,
            }
            return
        yield terminal_event


def _terminate_stream_process(process: subprocess.Popen[str]) -> None:
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=0.25)
        except subprocess.TimeoutExpired:
            process.kill()
            try:
                process.wait(timeout=1.0)
            except subprocess.TimeoutExpired:
                return
