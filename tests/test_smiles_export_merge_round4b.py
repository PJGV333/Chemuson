"""Ronda 4, sección 1b (B): fusión de átomos superpuestos al exportar SMILES."""

from __future__ import annotations

import math

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from chemuson.chemio import rdkit_io, rdkit_safe
from chemuson.chemio.rdkit_io import (
    expand_abbreviations_for_calculation,
    molgraph_to_molfile,
    molgraph_to_smiles,
    molgraph_to_smiles_isolated_or_error,
)
from chemuson.core.model import MolGraph
from test_stereo_cip_round4 import _canvas_from_smiles

EXPORTERS = [molgraph_to_smiles, molgraph_to_smiles_isolated_or_error]

# La segunda escritura deja, según el orden de los átomos, dos carbonos de
# anillo a menos de 6 px en la proyección 2D de RDKit.
OPIOIDS = {
    "morfina": (
        "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
        "c1cc(O)c2O[C@@H]3[C@@]45CCN(C)[C@H](Cc1c25)[C@@H]4C=C[C@@H]3O",
        "C17H19NO3",
        21,
    ),
    "codeina": (
        "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O",
        "C1CN(C)[C@@H]2Cc3ccc(c4c3[C@@]13[C@H]2C=C[C@H](O)[C@@H]3O4)OC",
        "C18H21NO3",
        22,
    ),
    "naloxona": (
        "C=CCN1CC[C@]23[C@@H]4C(=O)CC[C@]2([C@H]1CC5=C3C(=C(C=C5)O)O4)O",
        "C1N(CC=C)[C@@H]2Cc3ccc(O)c4c3[C@@]3([C@]2(CCC(=O)[C@@H]3O4)O)C1",
        "C19H21NO4",
        24,
    ),
}


def _flat(smiles: str) -> str:
    return smiles.replace("[C@@H]", "C").replace("[C@H]", "C").replace("[C@@]", "C").replace("[C@]", "C")


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None, smiles
    return Chem.MolToSmiles(molecule)


def _closest_pair(graph: MolGraph):
    atoms = list(graph.atoms.values())
    return min(
        (math.hypot(a.x - b.x, a.y - b.y), a.id, b.id)
        for index, a in enumerate(atoms)
        for b in atoms[index + 1 :]
        if a.element == b.element == "C" and graph.find_bond_between(a.id, b.id) is None
    )


def _assert_same_molecule(output: str, source: str, formula: str, count: int) -> None:
    molecule = Chem.MolFromSmiles(output)
    assert molecule is not None, output
    assert molecule.GetNumAtoms() == count
    assert rdMolDescriptors.CalcMolFormula(molecule) == formula
    assert Chem.MolToSmiles(molecule) == _canonical(source)


@pytest.mark.parametrize("export", EXPORTERS)
@pytest.mark.parametrize("stereo", [True, False], ids=["estereo", "plano"])
@pytest.mark.parametrize("spelling", [0, 1], ids=["enunciado", "proximo"])
@pytest.mark.parametrize("name", list(OPIOIDS))
def test_r4b_imported_opioids_keep_identity(export, stereo: bool, spelling: int, name: str) -> None:
    *spellings, formula, count = OPIOIDS[name]
    source = spellings[spelling] if stereo else _flat(spellings[spelling])
    canvas = _canvas_from_smiles(source)
    try:
        assert len(canvas.model.atoms) == count
        _assert_same_molecule(export(canvas.model), source, formula, count)
    finally:
        canvas.close()


@pytest.mark.parametrize("export", EXPORTERS)
@pytest.mark.parametrize("distance", [5.5, 1.0, 0.0])
@pytest.mark.parametrize("name", list(OPIOIDS))
def test_r4b_projected_ring_atoms_never_merge(export, distance: float, name: str) -> None:
    """Independiente de las coordenadas que genere cada versión de RDKit."""
    source, _other, formula, count = OPIOIDS[name]
    source = _flat(source)
    canvas = _canvas_from_smiles(source)
    try:
        graph = canvas.model
        current, first, second = _closest_pair(graph)
        a, b = graph.atoms[first], graph.atoms[second]
        scale = distance / current
        a.x, a.y = b.x + (a.x - b.x) * scale, b.y + (a.y - b.y) * scale
        assert math.hypot(a.x - b.x, a.y - b.y) == pytest.approx(distance, abs=1e-6)
        _assert_same_molecule(export(graph), source, formula, count)
    finally:
        canvas.close()


def _polyline(graph: MolGraph, points, elements=None, orders=None) -> list[int]:
    elements = elements or ["C"] * len(points)
    ids = [graph.add_atom(e, x, y).id for e, (x, y) in zip(elements, points)]
    for index, (first, second) in enumerate(zip(ids, ids[1:])):
        graph.add_bond(first, second, orders[index] if orders else 1)
    return ids


def _hexagon(cx: float, cy: float, radius: float = 40.0) -> list[tuple[float, float]]:
    return [
        (cx + radius * math.cos(math.radians(60 * i)), cy + radius * math.sin(math.radians(60 * i)))
        for i in range(6)
    ]


def _add_ring(graph: MolGraph, points, elements=None) -> list[int]:
    ids = _polyline(graph, points, elements)
    graph.add_bond(ids[-1], ids[0], 1)
    return ids


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_chain_end_over_start_closes_ring(export) -> None:
    graph = MolGraph()
    points = _hexagon(0, 0)
    _polyline(graph, points + [(points[0][0] + 2, points[0][1] - 2)])
    assert _canonical(export(graph)) == "C1CCCCC1"


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_chain_end_over_ring_atom_closes_fused_ring(export) -> None:
    graph = MolGraph()
    first = _hexagon(0, 0)
    ring = _add_ring(graph, first)
    height = 40.0 * math.sqrt(3) / 2
    second = _hexagon(60.0, height)
    # El segundo hexágono comparte la arista ring[0]-ring[1].
    path = sorted(
        (p for p in second if min(math.dist(p, q) for q in first) > 1.0),
        key=lambda p: math.atan2(p[1] - height, p[0] - 60.0),
    )
    assert len(path) == 4
    if math.dist(path[0], first[0]) > 41:
        path.reverse()
    ids = _polyline(graph, path + [(first[1][0] + 1, first[1][1] + 1)])
    graph.add_bond(ring[0], ids[0], 1)
    assert _canonical(export(graph)) == "C1CCC2CCCCC2C1"


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_overlapping_fragments_join(export) -> None:
    graph = MolGraph()
    ring = _hexagon(0, 0)
    _add_ring(graph, ring)
    _polyline(graph, [(ring[0][0] + 1, 1), (80, 0)], ["C", "O"])
    assert _canonical(export(graph)) == "OC1CCCCC1"


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_overlapping_ring_edges_fuse(export) -> None:
    graph = MolGraph()
    _add_ring(graph, _hexagon(0, 0))
    _add_ring(graph, _hexagon(60.0, 40.0 * math.sqrt(3) / 2))
    assert _canonical(export(graph)) == "C1CCC2CCCCC2C1"


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_loose_bond_over_both_chain_ends_closes_ring(export) -> None:
    graph = MolGraph()
    points = _hexagon(0, 0)
    _polyline(graph, points)
    _polyline(graph, [points[5], points[0]])
    assert _canonical(export(graph)) == "C1CCCCC1"


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_impossible_valence_is_not_merged(export) -> None:
    graph = MolGraph()
    center = graph.add_atom("C", 0, 0).id
    for x, y in ((40, 0), (-40, 0), (0, 40), (0, -40)):
        graph.add_bond(center, graph.add_atom("C", x, y).id, 1)
    _polyline(graph, [(1, 1), (30, 30)], ["C", "O"])
    assert _canonical(export(graph)) == _canonical("CC(C)(C)C.CO")


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_two_imports_at_page_center_are_not_mixed(export) -> None:
    first = OPIOIDS["morfina"][0]
    for second in ("C1CCCCC1", first, "CCCCCCCC"):
        canvas = _canvas_from_smiles(first)
        try:
            imported = rdkit_io.smiles_to_molgraph_isolated_or_error(second, timeout_s=20.0)
            canvas._insert_molgraph(imported)
            assert _canonical(export(canvas.model)) == _canonical(f"{first}.{second}")
        finally:
            canvas.close()


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_expanded_abbreviations_keep_formula(export) -> None:
    graph = MolGraph()
    root = graph.add_atom("N", 0, 0).id
    for label, x in (("Boc", 40.0), ("Ts", -40.0)):
        graph.add_bond(root, graph.add_atom(label, x, 0, is_explicit=True).id, 1)
    expected = _canonical("CC(C)(C)OC(=O)NS(=O)(=O)c1ccc(C)cc1")
    # El análisis de la interfaz expande antes de exportar; copiar no lo hace.
    assert _canonical(export(graph)) == expected
    assert _canonical(export(expand_abbreviations_for_calculation(graph))) == expected


@pytest.mark.parametrize("export", EXPORTERS)
def test_r4b_unreadable_smiles_is_a_clear_error(export) -> None:
    graph = MolGraph()
    center = graph.add_atom("C", 0, 0).id
    for index in range(5):
        angle = math.radians(72 * index)
        atom = graph.add_atom("C", 40 * math.cos(angle), 40 * math.sin(angle)).id
        graph.add_bond(center, atom, 1)
    with pytest.raises(RuntimeError, match="invalid_smiles: RDKit no puede leer"):
        export(graph)


def test_r4b_internal_writer_survives_missing_rdkit(monkeypatch) -> None:
    graph = MolGraph()
    _polyline(graph, [(0, 0), (40, 0)])
    monkeypatch.setattr(
        rdkit_safe,
        "_run_worker",
        lambda *_args, **_kwargs: {"ok": False, "error": "rdkit_unavailable"},
    )
    assert molgraph_to_smiles(graph) == "CC"


def test_r4b_export_does_not_modify_the_drawing() -> None:
    graph = MolGraph()
    points = _hexagon(0, 0)
    _polyline(graph, points + [points[0]])
    before = molgraph_to_molfile(graph)
    molgraph_to_smiles_isolated_or_error(graph)
    assert len(graph.atoms) == 7
    assert molgraph_to_molfile(graph) == before
