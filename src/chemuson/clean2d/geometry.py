from __future__ import annotations

import copy
import math
from typing import Iterable

from chemuson.core import graph_kernels
from chemuson.core.model import Bond, MolGraph


Point2D = tuple[float, float]
CoordMap = dict[int, Point2D]


def normalize_atom_ids(graph: MolGraph, atom_ids: Iterable[int] | None) -> set[int]:
    """Return existing atom ids, preserving the all-atoms default used by Clean2D."""
    if atom_ids is None:
        return set(graph.atoms)
    return {int(atom_id) for atom_id in atom_ids if int(atom_id) in graph.atoms}


def graph_atom_coords(graph: MolGraph, atom_ids: Iterable[int] | None = None) -> CoordMap:
    """Read 2D atom coordinates as floats for scoring/layout code."""
    selected = normalize_atom_ids(graph, atom_ids)
    return {
        atom_id: (float(graph.atoms[atom_id].x), float(graph.atoms[atom_id].y))
        for atom_id in selected
    }


def graph_with_coords(graph: MolGraph, coords: CoordMap) -> MolGraph:
    """Return a copy of graph with replacement coordinates for scoring only."""
    out = copy.deepcopy(graph)
    for atom_id, (x, y) in coords.items():
        if atom_id in out.atoms:
            out.atoms[atom_id].x = float(x)
            out.atoms[atom_id].y = float(y)
    return out


def apply_coords_in_place(graph: MolGraph, coords: CoordMap) -> None:
    """Apply coordinates to an already-copied graph."""
    for atom_id, (x, y) in coords.items():
        if atom_id in graph.atoms:
            graph.atoms[atom_id].x = float(x)
            graph.atoms[atom_id].y = float(y)


def finite_coords(coords: CoordMap) -> bool:
    return all(math.isfinite(x) and math.isfinite(y) for x, y in coords.values())


def centroid(coords: CoordMap, atom_ids: Iterable[int]) -> Point2D | None:
    points = [coords[atom_id] for atom_id in atom_ids if atom_id in coords]
    if not points:
        return None
    return sum(x for x, _y in points) / len(points), sum(y for _x, y in points) / len(points)


def adjacency_from_bonds(atom_ids: Iterable[int], bonds: Iterable[Bond]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {int(atom_id): set() for atom_id in atom_ids}
    for bond in bonds:
        adjacency.setdefault(int(bond.a1_id), set()).add(int(bond.a2_id))
        adjacency.setdefault(int(bond.a2_id), set()).add(int(bond.a1_id))
    return adjacency


def count_crossings(coords: CoordMap, bonds: list[Bond]) -> int:
    return graph_kernels.count_crossings(
        coords, [(bond.a1_id, bond.a2_id) for bond in bonds], "any_touch"
    )


def segments_intersect(p1: Point2D, p2: Point2D, p3: Point2D, p4: Point2D) -> bool:
    def orient(a: Point2D, b: Point2D, c: Point2D) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1 = orient(p1, p2, p3)
    o2 = orient(p1, p2, p4)
    o3 = orient(p3, p4, p1)
    o4 = orient(p3, p4, p2)
    if abs(o1) < 1e-9 or abs(o2) < 1e-9 or abs(o3) < 1e-9 or abs(o4) < 1e-9:
        return False
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def cycle_basis(atom_ids: set[int], bonds: list[Bond], *, max_size: int) -> list[list[int]]:
    """Small cycle basis approximation used by geometric safety/scoring."""
    return graph_kernels.cycle_basis(
        [(bond.a1_id, bond.a2_id) for bond in sorted(bonds, key=lambda item: item.id)], max_size
    )
