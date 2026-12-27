"""La búsqueda de anillos coincide con la definición arista por arista."""

from __future__ import annotations

import random

import pytest

from chemuson.chemname import rings
from chemuson.chemname.molview import MolView
from chemuson.core.model import MolGraph


def _graph(generator: random.Random, atoms: int, extra: int) -> MolGraph:
    graph = MolGraph()
    ids = [graph.add_atom("C", 0.0, 0.0, atom_id=item).id
           for item in generator.sample(range(1, 5000), atoms)]
    pairs = set()
    for index in range(1, atoms):
        if generator.random() < 0.9:  # A veces deja componentes separados.
            pairs.add(frozenset((ids[index], generator.choice(ids[:index]))))
    for _ in range(extra):
        pairs.add(frozenset(generator.sample(ids, 2)))
    for pair in pairs:
        graph.add_bond(*pair)
    return graph


def _by_definition(view: MolView) -> list[frozenset[int]]:
    adjacency = rings._build_adjacency(view)
    found = set()
    for first, neighbors in adjacency.items():
        for second in neighbors:
            if first < second:
                path = rings._shortest_path_excluding_edge(adjacency, first, second, (first, second))
                if len(set(path)) >= 3:
                    found.add(frozenset(path))
    return sorted(found, key=lambda ring: (len(ring), tuple(sorted(ring))))


@pytest.mark.parametrize("seed", range(40))
def test_random_graphs(seed) -> None:
    generator = random.Random(seed)
    graph = _graph(generator, generator.randint(2, 60), generator.randint(0, 12))
    view = MolView(graph)
    assert rings.find_rings_simple(view) == _by_definition(view)


def test_graphs_without_rings() -> None:
    assert rings.find_rings_simple(MolView(MolGraph())) == []
    chain = _graph(random.Random(1), 30, 0)
    assert rings.find_rings_simple(MolView(chain)) == []
