"""Comprobación del backend instalado: qué se usa y si coincide con la referencia."""

from __future__ import annotations

import math
from typing import Any

from chemuson.core import backend, graph_kernels


def run_smoke() -> dict[str, Any]:
    """Diagnóstico y resultado de los mismos cálculos con cada backend."""
    report: dict[str, Any] = {"ok": False}
    try:
        report["backend"] = backend.diagnostics()
    except backend.BackendError as error:
        report["error"] = str(error)
        return report
    report["results"] = _results()
    with backend.using("python"):
        report["reference"] = _results()
    report["ok"] = report["results"] == report["reference"]
    return report


def _results() -> dict[str, Any]:
    from chemuson.clean2d.v2 import Clean2DParameters, optimize_clean2d_positions
    from chemuson.core.model import MolGraph

    # Decalina con un sustituyente y un hexágono deformado que se cruza con ella.
    graph = MolGraph()
    ids = [
        graph.add_atom("CCCCCCCCCCO"[index], 40 * math.cos(index) + 9 * index, 35 * math.sin(2 * index)).id
        for index in range(11)
    ]
    pairs = [(index, index + 1) for index in range(9)] + [(9, 0), (4, 9), (2, 10)]
    for first, second in pairs:
        graph.add_bond(ids[first], ids[second])
    edges = [(ids[first], ids[second]) for first, second in pairs]
    positions = {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}
    polished = optimize_clean2d_positions(graph, None, Clean2DParameters.quick(40.0))
    return {
        "ring_edges": graph_kernels.ring_edges(edges),
        "rings": graph_kernels.cycle_basis(edges, 8),
        "crossings": graph_kernels.count_crossings(positions, edges, "endpoint"),
        "closest": graph_kernels.min_nonbonded_distance(positions, edges),
        "polished": [list(polished[atom_id]) for atom_id in ids],
    }
