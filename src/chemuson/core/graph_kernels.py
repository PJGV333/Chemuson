"""Cálculos de conectividad y geometría con dos implementaciones equivalentes.

La versión Python es la referencia; la de Rust está en `native/`. Todas las
funciones reciben datos simples y no modifican el modelo.
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Iterable, Mapping, Sequence

from chemuson.core import backend

Edge = tuple[int, int]
Point = tuple[float, float]


# --- Conectividad ---------------------------------------------------------------


def ring_edges(edges: Sequence[Edge]) -> list[bool]:
    """Para cada enlace, si pertenece a algún anillo.

    Equivale a que no sea un puente: su eliminación no separa la molécula. Dos
    enlaces entre los mismos átomos no forman anillo.
    """
    edges = list(edges)
    return backend.compute(
        "ring_edges", lambda module: module.ring_edges(edges), lambda: _ring_edges(edges)
    )


def _ring_edges(edges: list[Edge]) -> list[bool]:
    adjacency: dict[int, set[int]] = {}
    for first, second in edges:
        adjacency.setdefault(first, set()).add(second)
        adjacency.setdefault(second, set()).add(first)
    separating = bridges(adjacency)
    return [
        first != second and (min(first, second), max(first, second)) not in separating
        for first, second in edges
    ]


def bridges(adjacency: Mapping[int, Iterable[int]]) -> set[Edge]:
    """Enlaces `(menor, mayor)` cuya eliminación separa la molécula."""
    found: set[Edge] = set()
    order: dict[int, int] = {}
    low: dict[int, int] = {}
    for root in adjacency:
        if root in order:
            continue
        order[root] = low[root] = len(order)
        stack = [(root, None, iter(adjacency[root]))]
        while stack:
            node, parent, neighbors = stack[-1]
            for neighbor in neighbors:
                if neighbor == parent:
                    continue
                if neighbor in order:
                    low[node] = min(low[node], order[neighbor])
                elif neighbor in adjacency:
                    order[neighbor] = low[neighbor] = len(order)
                    stack.append((neighbor, node, iter(adjacency[neighbor])))
                    break
            else:
                stack.pop()
                if parent is not None:
                    low[parent] = min(low[parent], low[node])
                    if low[node] > order[parent]:
                        found.add((min(node, parent), max(node, parent)))
    return found


def cycles_for_edges(
    adjacency: Mapping[int, Sequence[int]], edges: Sequence[Edge]
) -> list[list[int] | None]:
    """Ciclo mínimo de cada enlace, o `None` si es un puente.

    Entre ciclos de igual tamaño decide el orden de los vecinos en `adjacency`.
    """
    edges = list(edges)
    return backend.compute(
        "cycles_for_edges",
        lambda module: module.cycles_for_edges(
            [(node, list(neighbors)) for node, neighbors in adjacency.items()], edges
        ),
        lambda: _cycles_for_edges(adjacency, edges),
    )


def _cycles_for_edges(adjacency, edges: list[Edge]) -> list[list[int] | None]:
    separating = bridges(adjacency)
    return [
        None
        if (min(edge), max(edge)) in separating
        else _path_without_edge(adjacency, *edge)
        for edge in edges
    ]


def _path_without_edge(adjacency, start: int, end: int) -> list[int] | None:
    previous: dict[int, int | None] = {start: None}
    pending = deque([start])
    while pending:
        node = pending.popleft()
        if node == end:
            path = []
            current: int | None = end
            while current is not None:
                path.append(current)
                current = previous[current]
            return path[::-1]
        for neighbor in adjacency.get(node, ()):
            if neighbor in previous or (node == start and neighbor == end):
                continue
            previous[neighbor] = node
            pending.append(neighbor)
    return None


def cycle_basis(edges: Sequence[Edge], max_size: int) -> list[list[int]]:
    """Anillos de hasta `max_size` átomos: uno por enlace, en ese orden y sin repetir.

    Los vecinos se recorren en orden creciente, que es lo que decide los empates.
    """
    edges = list(edges)
    return backend.compute(
        "cycle_basis",
        lambda module: module.cycle_basis(edges, max_size),
        lambda: _cycle_basis(edges, max_size),
    )


def _cycle_basis(edges: list[Edge], max_size: int) -> list[list[int]]:
    neighbors: dict[int, set[int]] = {}
    for first, second in edges:
        neighbors.setdefault(first, set()).add(second)
        neighbors.setdefault(second, set()).add(first)
    adjacency = {node: sorted(items) for node, items in neighbors.items()}
    rings: list[list[int]] = []
    seen: set[tuple[int, ...]] = set()
    for path in _cycles_for_edges(adjacency, edges):
        if path is None or not 3 <= len(path) <= max_size:
            continue
        key = tuple(sorted(path))
        if key not in seen:
            seen.add(key)
            rings.append(path)
    return rings


# --- Geometría ------------------------------------------------------------------


def _orient(a: Point, b: Point, c: Point) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _in_box(a: Point, b: Point, c: Point) -> bool:
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def segments_cross(p1: Point, p2: Point, p3: Point, p4: Point, rule: str) -> bool:
    """Si dos segmentos se cruzan según `rule`.

    - `any_touch`: cualquier alineación dentro de 1e-9 descarta el cruce.
    - `endpoint`: se descarta si un extremo cae sobre el otro segmento, con 1e-9.
    - `exact_endpoint`: igual, sin tolerancia.
    - `strict_sides`: los extremos quedan a lados estrictamente opuestos.
    """
    o1, o2 = _orient(p1, p2, p3), _orient(p1, p2, p4)
    o3, o4 = _orient(p3, p4, p1), _orient(p3, p4, p2)
    if rule == "strict_sides":
        return o1 * o2 < 0 and o3 * o4 < 0
    if rule == "any_touch":
        if abs(o1) < 1e-9 or abs(o2) < 1e-9 or abs(o3) < 1e-9 or abs(o4) < 1e-9:
            return False
    else:
        limit = {"endpoint": 1e-9, "exact_endpoint": 0.0}[rule]
        if (
            (abs(o1) <= limit and _in_box(p1, p2, p3))
            or (abs(o2) <= limit and _in_box(p1, p2, p4))
            or (abs(o3) <= limit and _in_box(p3, p4, p1))
            or (abs(o4) <= limit and _in_box(p3, p4, p2))
        ):
            return False
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def count_crossings(
    positions: Mapping[int, Point], edges: Iterable[Edge], rule: str, *, limit: int | None = None
) -> int:
    """Pares de enlaces sin átomos comunes que se cruzan; `limit` detiene la cuenta.

    Se ignoran los enlaces con algún átomo sin posición.
    """
    drawn = [edge for edge in edges if edge[0] in positions and edge[1] in positions]
    if len(drawn) < 2:
        return 0

    def native_call(module):
        points, indexed = _indexed(positions, drawn)
        return module.count_crossings(points, indexed, rule, limit)

    return backend.compute(
        "count_crossings", native_call, lambda: _count_crossings(positions, drawn, rule, limit)
    )


def _indexed(positions: Mapping[int, Point], edges: list[Edge]) -> tuple[list[Point], list[Edge]]:
    index: dict[int, int] = {}
    points: list[Point] = []
    for edge in edges:
        for atom_id in edge:
            if atom_id not in index:
                index[atom_id] = len(points)
                points.append(positions[atom_id])
    return points, [(index[first], index[second]) for first, second in edges]


def _count_crossings(positions, edges: list[Edge], rule: str, limit: int | None) -> int:
    crossings = 0
    for index, (a, b) in enumerate(edges):
        for c, d in edges[index + 1 :]:
            if a == c or a == d or b == c or b == d:
                continue
            if segments_cross(positions[a], positions[b], positions[c], positions[d], rule):
                crossings += 1
                if limit is not None and crossings >= limit:
                    return crossings
    return crossings


def min_nonbonded_distance(positions: Mapping[int, Point], bonded: Iterable[Edge]) -> float:
    """Menor distancia entre átomos no enlazados; infinito si no hay ningún par."""
    bonded = [edge for edge in bonded if edge[0] in positions and edge[1] in positions]

    def native_call(module):
        index = {atom_id: position for position, atom_id in enumerate(positions)}
        return module.min_nonbonded_distance(
            list(positions.values()), [(index[first], index[second]) for first, second in bonded]
        )

    return backend.compute(
        "min_nonbonded_distance",
        native_call,
        lambda: _min_nonbonded_distance(positions, bonded),
        lambda left, right: left == right or math.isclose(left, right, rel_tol=1e-12),
    )


def _min_nonbonded_distance(positions, bonded: list[Edge]) -> float:
    pairs = {(min(edge), max(edge)) for edge in bonded}
    ids = sorted(positions)
    best = math.inf
    for index, first in enumerate(ids):
        ax, ay = positions[first]
        for second in ids[index + 1 :]:
            if (first, second) in pairs:
                continue
            bx, by = positions[second]
            best = min(best, math.hypot(bx - ax, by - ay))
    return best
