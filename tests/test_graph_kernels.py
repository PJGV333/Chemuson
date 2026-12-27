"""Rust, Python y la definición directa dan los mismos anillos, cruces y distancias."""

from __future__ import annotations

import math
import random
from collections import deque

import pytest

from chemuson.chemname.molview import MolView
from chemuson.chemname.rings import _build_adjacency, find_rings_simple, ring_bonds
from chemuson.clean2d.v2 import Clean2DParameters, optimize_clean2d_positions
from chemuson.core import backend, graph_kernels
from chemuson.core.model import BondStyle, MolGraph

RULES = ("any_touch", "endpoint", "exact_endpoint", "strict_sides")


def _native_available() -> bool:
    with backend.using("auto") as module:
        return module is not None


BACKENDS = ["python", pytest.param("rust", marks=pytest.mark.skipif(
    not _native_available(), reason="la extensión Rust no está instalada"))]


@pytest.fixture(params=BACKENDS)
def engine(request):
    with backend.using(request.param):
        yield request.param


def _graph(seed: int) -> MolGraph:
    """Grafo con identificadores dispersos, componentes sueltas y varios ciclos."""
    generator = random.Random(seed)
    atoms, extra = generator.randint(1, 70), generator.randint(0, 14)
    graph = MolGraph()
    ids = [
        graph.add_atom(generator.choice("CCCCNOH"), generator.uniform(-150, 150),
                       generator.uniform(-150, 150), atom_id=item).id
        for item in generator.sample(range(1, 5000), atoms)
    ]
    pairs = [
        (ids[index], generator.choice(ids[:index]))
        for index in range(1, atoms) if generator.random() < 0.9
    ]
    if atoms > 1:
        pairs += [tuple(generator.sample(ids, 2)) for _ in range(extra)]
    for first, second in {frozenset(pair): pair for pair in pairs}.values():
        graph.add_bond(first, second, order=generator.choice([1, 1, 1, 2, 3]),
                       is_aromatic=generator.random() < 0.1)
    return graph


def _edges(graph) -> list[tuple[int, int]]:
    return [(bond.a1_id, bond.a2_id) for bond in graph.bonds.values()]


def _positions(graph) -> dict[int, tuple[float, float]]:
    return {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}


def _shortest_alternative(adjacency, start, end) -> list[int]:
    previous = {start: None}
    pending = deque([start])
    while pending:
        node = pending.popleft()
        for other in adjacency[node]:
            if other not in previous and {node, other} != {start, end}:
                previous[other] = node
                pending.append(other)
    path = [end] if end in previous else []
    while path and previous[path[-1]] is not None:
        path.append(previous[path[-1]])
    return path


@pytest.mark.parametrize("seed", range(30))
def test_rings_match_the_definition(engine, seed) -> None:
    graph = _graph(seed)
    view = MolView(graph)
    adjacency = _build_adjacency(view)
    expected = {
        frozenset(path) for first, second in _edges(graph)
        if len(path := _shortest_alternative(adjacency, min(first, second), max(first, second))) >= 3
    }
    rings = find_rings_simple(view)
    assert set(rings) == expected
    assert rings == sorted(rings, key=lambda ring: (len(ring), tuple(sorted(ring))))
    # Los enlaces en anillo que usa el dibujo son los de esos mismos anillos.
    in_rings = set().union(*(ring_bonds(view, ring) for ring in rings))
    flags = graph_kernels.ring_edges(_edges(graph))
    assert {frozenset(edge) for edge, flag in zip(_edges(graph), flags) if flag} == in_rings


@pytest.mark.parametrize("seed", range(30))
def test_both_backends_agree(monkeypatch, seed) -> None:
    if not _native_available():
        pytest.skip("la extensión Rust no está instalada")
    monkeypatch.setenv("CHEMUSON_BACKEND_CHECK", "1")
    graph = _graph(seed)
    positions, edges = _positions(graph), _edges(graph)
    with backend.using("rust"):
        graph_kernels.ring_edges(edges)
        for size in (3, 6, 18):
            graph_kernels.cycle_basis(edges, size)
        graph_kernels.cycles_for_edges(_build_adjacency(MolView(graph)), edges)
        for rule in RULES:
            graph_kernels.count_crossings(positions, edges, rule)
            graph_kernels.count_crossings(positions, edges, rule, limit=1)
        graph_kernels.min_nonbonded_distance(positions, edges)
        for parameters in (Clean2DParameters.quick(40.0), Clean2DParameters.publication()):
            optimize_clean2d_positions(graph, None, parameters)


@pytest.mark.parametrize("rule", RULES)
def test_crossings_ignore_motion_reflection_and_numbering(engine, rule) -> None:
    graph = _graph(5)
    positions, edges = _positions(graph), _edges(graph)
    count = graph_kernels.count_crossings(positions, edges, rule)
    assert count > 0
    cos, sin = math.cos(0.7), math.sin(0.7)
    for move in (
        lambda x, y: (x * cos - y * sin + 300.0, x * sin + y * cos - 80.0),
        lambda x, y: (-x, y),
    ):
        moved = {atom_id: move(*point) for atom_id, point in positions.items()}
        assert graph_kernels.count_crossings(moved, edges, rule) == count
    renumbered = {-atom_id: point for atom_id, point in reversed(positions.items())}
    swapped = [(-second, -first) for first, second in reversed(edges)]
    assert graph_kernels.count_crossings(renumbered, swapped, rule) == count


def test_limits(engine) -> None:
    assert graph_kernels.ring_edges([]) == []
    assert graph_kernels.ring_edges([(4, 4), (1, 2), (2, 1)]) == [False, False, False]
    assert graph_kernels.cycle_basis([], 8) == []
    assert graph_kernels.count_crossings({}, [(1, 2), (3, 4)], "endpoint") == 0
    assert graph_kernels.min_nonbonded_distance({}, []) == math.inf
    assert graph_kernels.min_nonbonded_distance({1: (0, 0), 2: (0, 3)}, [(2, 1)]) == math.inf
    # Un extremo apoyado en otro enlace no es un cruce.
    points = {1: (0.0, 0.0), 2: (4.0, 0.0), 3: (2.0, 0.0), 4: (2.0, 3.0)}
    for rule in RULES:
        assert graph_kernels.count_crossings(points, [(1, 2), (3, 4)], rule) == 0


def test_interactions_do_not_close_rings(engine) -> None:
    graph = MolGraph()
    ids = [graph.add_atom("O", 40.0 * i, 30.0 * (i % 2)).id for i in range(3)]
    graph.add_bond(ids[0], ids[1])
    graph.add_bond(ids[1], ids[2])
    closing = graph.add_bond(ids[2], ids[0], style=BondStyle.INTERACTION)
    assert find_rings_simple(MolView(graph)) == []
    graph.update_bond(closing.id, style=BondStyle.PLAIN)
    assert len(find_rings_simple(MolView(graph))) == 1


@pytest.mark.parametrize("seed", range(6))
def test_polishing_follows_a_translation(engine, seed) -> None:
    graph = _graph(seed)
    before = optimize_clean2d_positions(graph, None, Clean2DParameters.quick(40.0))
    for atom in graph.atoms.values():
        atom.x += 512.0
        atom.y -= 256.0
    after = optimize_clean2d_positions(graph, None, Clean2DParameters.quick(40.0))
    for atom_id, (x, y) in before.items():
        assert math.dist(after[atom_id], (x + 512.0, y - 256.0)) < 1e-6


def test_native_rounding_is_that_of_python() -> None:
    """El pulido amplifica cualquier bit distinto, así que `hypot` debe ser idéntico."""
    if not _native_available():
        pytest.skip("la extensión Rust no está instalada")
    with backend.using("rust") as module:
        generator = random.Random(1)
        for _ in range(20_000):
            x, y = (generator.uniform(-1, 1) * 10.0 ** generator.randint(-9, 4) for _ in "xy")
            assert module.hypot(x, y) == math.hypot(x, y)
        assert module.hypot(math.inf, math.nan) == math.inf


def test_native_input_errors_are_reported() -> None:
    if not _native_available():
        pytest.skip("la extensión Rust no está instalada")
    with backend.using("rust") as module:
        with pytest.raises(ValueError, match="no corresponde"):
            module.count_crossings([(0.0, 0.0)], [(0, 1)], "endpoint")
        with pytest.raises(ValueError, match="criterio de cruce desconocido"):
            module.count_crossings([], [], "otro")
        with pytest.raises(OverflowError):
            module.ring_edges([(2**70, 1)])
