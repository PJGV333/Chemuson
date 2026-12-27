"""Compara los cálculos Python y Rust, y separa el coste de pasar los datos.

    PYTHONPATH=src:. python -m tools.benchmark_backends [--output resultados.json]

Tarda menos de un minuto. Las moléculas son cadenas de anillos fusionados
generadas aquí: no hace falta RDKit.
"""

from __future__ import annotations

import argparse
import functools
import json
import math
import statistics
import sys
import time
from pathlib import Path

from chemuson.clean2d.v2 import Clean2DParameters, optimize_clean2d_positions
from chemuson.core import backend, graph_kernels
from chemuson.core.model import MolGraph

SIZES = (10, 50, 100, 500, 1000)


def molecule(atoms: int) -> MolGraph:
    """Hexágonos en fila y una cadena lateral en cada uno, algo deformados."""
    graph = MolGraph()
    previous: list[int] = []
    last_ring = 0
    for ring in range(max(1, atoms // 10)):
        ids = [
            graph.add_atom(
                "C",
                95.0 * ring + 40.0 * math.cos(math.pi / 3 * step) + (step * 7 + ring) % 5,
                40.0 * math.sin(math.pi / 3 * step) + (step * 3 + ring) % 4,
            ).id
            for step in range(6)
        ]
        for step in range(6):
            graph.add_bond(ids[step], ids[(step + 1) % 6], order=1 + step % 2)
        for step in range(4):
            side = graph.add_atom("O" if step == 3 else "C", 95.0 * ring + 9 * step, 80 + 36.0 * step)
            graph.add_bond(previous[-1] if step else ids[1], side.id)
            previous = [side.id]
        if ring:
            graph.add_bond(ids[3], last_ring)
        last_ring = ids[0]
    return graph


def _median(call, budget: float = 0.25) -> float:
    """Mediana en milisegundos, con al menos tres repeticiones."""
    samples: list[float] = []
    begin = time.perf_counter()
    while len(samples) < 3 or (time.perf_counter() - begin < budget and len(samples) < 200):
        start = time.perf_counter()
        call()
        samples.append((time.perf_counter() - start) * 1000.0)
    return round(statistics.median(samples), 4)


def _operations(graph: MolGraph) -> dict:
    positions = {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}
    edges = [(bond.a1_id, bond.a2_id) for bond in graph.bonds.values()]
    quick = Clean2DParameters.quick(40.0)
    return {
        "enlaces en anillo": lambda: graph_kernels.ring_edges(edges),
        "anillos": lambda: graph_kernels.cycle_basis(edges, 18),
        "cruces": lambda: graph_kernels.count_crossings(positions, edges, "endpoint"),
        "distancia mínima": lambda: graph_kernels.min_nonbonded_distance(positions, edges),
        "pulido Clean 2D": lambda: optimize_clean2d_positions(graph, None, quick),
    }


def measure() -> list[dict]:
    rows = []
    for size in SIZES:
        operations = _operations(molecule(size))
        graph = molecule(size)
        data = (
            [(atom.x, atom.y) for atom in graph.atoms.values()],
            [(index, index + 1) for index in range(len(graph.bonds))],
        )
        times = {}
        for mode in ("python", "rust"):
            with backend.using(mode) as module:
                times[mode] = {name: _median(call) for name, call in operations.items()}
                if module is not None:
                    exchange = _median(functools.partial(module.exchange, *data))
        for name in operations:
            python, rust = times["python"][name], times["rust"][name]
            rows.append({
                "atoms": len(graph.atoms), "operation": name, "python_ms": python,
                "rust_ms": rust, "exchange_ms": exchange, "speedup": round(python / rust, 1),
            })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    with backend.using("rust"):
        info = backend.diagnostics()
    if info["native_profile"] != "release":
        print("Aviso: extensión sin optimizar; los tiempos no son representativos.", file=sys.stderr)
    rows = measure()
    print(f"{'átomos':>7} {'operación':<18} {'Python ms':>10} {'Rust ms':>9} {'paso ms':>8} {'mejora':>7}")
    for row in rows:
        print(f"{row['atoms']:>7} {row['operation']:<18} {row['python_ms']:>10.3f} "
              f"{row['rust_ms']:>9.3f} {row['exchange_ms']:>8.3f} {row['speedup']:>6.1f}x")
    if arguments.output:
        arguments.output.write_text(
            json.dumps({"backend": info, "python": sys.version.split()[0], "rows": rows},
                       ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
