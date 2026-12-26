"""Ronda 4, secciones 4a y 4b: qué dobles enlaces admiten E/Z y qué se declara.

Cada grafo reúne muchas variantes como moléculas sueltas: así una sola
derivación (un solo worker en modo aislado) las comprueba todas.
"""

from __future__ import annotations

import math
import random

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdDepictor  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.chemio.rdkit_io import molfile_to_molgraph, molgraph_to_molfile  # noqa: E402
from chemuson.chemio.rdkit_safe import (  # noqa: E402
    molgraph_to_inchi_isolated,
    molgraph_to_smiles_isolated,
    smiles_to_molgraph_isolated,
)
from chemuson.core.model import BondStereo, BondStyle, MolGraph  # noqa: E402


# --- Alquenos dibujados: X e Y a la izquierda, F (y H implícito) a la derecha --

# Sustituyente: lista de (elemento, isótopo, índice del padre); el 0 es el que
# se une al doble enlace. `None` es un hidrógeno implícito.
GROUPS = {
    "H": [("H", None, None)],
    "D": [("H", 2, None)],
    "T": [("H", 3, None)],
    "CH3": [("C", None, None)],
    "CD3": [("C", None, None), ("H", 2, 0), ("H", 2, 0), ("H", 2, 0)],
    "13CH3": [("C", 13, None)],
    "C2H5": [("C", None, None), ("C", None, 0)],
    "iPr": [("C", None, None), ("C", None, 0), ("C", None, 0)],
    "CH2OH": [("C", None, None), ("O", None, 0)],
    "Cl": [("Cl", None, None)],
    "Br": [("Br", None, None)],
}

# (X, Y, gana): "X"/"Y" es el de mayor prioridad CIP; None, equivalentes.
PAIRS = [
    ("H", None, None),
    ("H", "H", None),
    ("H", "D", "Y"),
    ("D", None, "X"),
    ("H", "T", "Y"),
    ("D", "T", "Y"),
    ("D", "D", None),
    ("CH3", "CH3", None),
    ("CH3", "CD3", "Y"),
    ("CH3", "13CH3", "Y"),
    ("CH3", None, "X"),
    ("CH3", "H", "X"),
    ("CH3", "C2H5", "Y"),
    ("C2H5", "iPr", "Y"),
    ("iPr", "iPr", None),
    ("iPr", "CH2OH", "Y"),
    ("Cl", "Cl", None),
    ("Cl", "Br", "Y"),
]


def _alkene_atoms(x, y):
    """Átomos (elemento, isótopo, x, y) y enlaces; X y F quedan arriba."""
    atoms = [("C", None, 0.0, 0.0), ("C", None, 40.0, 0.0), ("F", None, 60.0, -34.6)]
    bonds = [(0, 1, 2), (1, 2, 1)]
    for name, side in ((x, -1), (y, 1)):
        if name is None:
            continue
        offset = len(atoms)
        for index, (element, isotope, parent) in enumerate(GROUPS[name]):
            if parent is None:
                atoms.append((element, isotope, -20.0, side * 34.6))
                bonds.append((0, offset, 1))
            else:
                angle = math.radians(120 + 60 * index)
                atoms.append((element, isotope, -20.0 + 40 * math.cos(angle),
                              side * (34.6 + 40 * math.sin(angle))))
                bonds.append((offset + parent, offset + index, 1))
    return atoms, bonds


def _add(graph, atoms, bonds, *, angle=0.0, shift=(0.0, 0.0), mirror=False, seed=None) -> int:
    """Añade la molécula y devuelve el ID de su doble enlace."""
    order = list(range(len(atoms)))
    bonds = list(bonds)
    rng = random.Random(seed)
    if seed is not None:
        rng.shuffle(order)
        rng.shuffle(bonds)
    cos_a, sin_a = math.cos(angle), math.sin(angle)
    ids = {}
    for index in order:
        element, isotope, x, y = atoms[index]
        x = -x if mirror else x
        ids[index] = graph.add_atom(
            element, x * cos_a - y * sin_a + shift[0], x * sin_a + y * cos_a + shift[1],
            isotope=isotope,
        ).id
    target = 0
    for first, second, bond_order in bonds:
        if seed is not None and rng.random() < 0.5:
            first, second = second, first
        bond = graph.add_bond(ids[first], ids[second], order=bond_order)
        if bond_order == 2:
            target = bond.id
    return target


def _derive(graph):
    details: dict = {}
    _cip, ez, error = stereo_sync.derive_drawing_descriptors(graph, details)
    assert error == ""
    return ez, details["ez_applicable"]


@pytest.mark.parametrize("x, y, winner", PAIRS, ids=[f"{x}-{y}" for x, y, _w in PAIRS])
def test_r4s4_ez_needs_two_different_substituents_on_each_end(x, y, winner) -> None:
    """F y X están del mismo lado: gana X → Z, gana Y → E."""
    expected = {"X": "Z", "Y": "E", None: None}[winner]
    drawing = _alkene_atoms(x, y)
    graph = MolGraph()
    variants = [
        {},
        {"angle": math.pi / 2},
        {"angle": 0.7},
        {"angle": -2.3, "shift": (900.0, -350.0)},
        {"mirror": True},
        {"mirror": True, "angle": 1.1},
        *({"seed": seed, "angle": seed * 0.9} for seed in range(1, 6)),
    ]
    bonds = [_add(graph, *drawing, **variant) for variant in variants]
    ez, applicable = _derive(graph)
    assert [ez.get(bond) for bond in bonds] == [expected] * len(bonds)
    assert [bond in applicable for bond in bonds] == [winner is not None] * len(bonds)


def test_r4s4_the_other_side_gives_the_other_label() -> None:
    graph = MolGraph()
    expected = {}
    for x, y, winner in PAIRS:
        atoms, bonds = _alkene_atoms(x, y)
        element, isotope, fx, fy = atoms[2]
        atoms[2] = (element, isotope, fx, -fy)
        expected[_add(graph, atoms, bonds)] = {"X": "E", "Y": "Z", None: None}[winner]
    ez, _applicable = _derive(graph)
    assert {bond: ez.get(bond) for bond in expected} == expected


CONTROLS = {
    "C1CCCCC1=CF": 0,           # ramas exocíclicas equivalentes
    "CC1CCCCC1=CF": 1,          # no equivalentes
    "C1=CC=CC=C1": 0,           # aromático en forma de Kekulé
    "C1=CC2=CC=CC=C2C=C1": 0,   # fusionado
    "FC=C=CF": 0,               # acumulado
    "FC=C=C=CF": 0,
    "C1CCC=CC1": 0,             # ciclohexeno
    "C1CCC=CCC1": 0,            # ciclohepteno
    "C1CCCC=CCC1": 1,           # cicloocteno: candidato, no obligatoriamente E/Z
    "C1CCCC=CCCC1": 1,          # ciclononeno
    "C1CCCCCC=CCCCC1": 1,
    "C1CCC2=C(C1)CCCCCCCC2": 0,  # compartido por anillos de 6 y 10
    "C1CC2CCC1C=C2": 0,         # puente: anillos menores de ocho
    "CS(=O)(=O)C": 0,
    "C[N+](=O)[O-]": 0,
    "FC=C(C=CCl)C=CCl": 2,      # las dos ramas iguales sin especificar no distinguen
}


@pytest.mark.parametrize("smiles, count", CONTROLS.items())
def test_r4s4_structural_controls(smiles, count) -> None:
    graph, error = smiles_to_molgraph_isolated(smiles)
    assert error is None
    ez, applicable = _derive(graph)
    assert (len(applicable), ez) == (count, {}), smiles
    assert not any(bond.stereo_ez for bond in graph.bonds.values())


def test_r4s4_degenerate_geometry_stays_undetermined() -> None:
    """Sustituyente sobre el eje, o los dos del mismo lado: no se inventa nada."""
    graph = MolGraph()
    bonds = []
    for f_position in ((80.0, 0.0), (80.0, 0.5), (40.0, 0.0)):
        atoms, links = _alkene_atoms("CH3", None)
        atoms[2] = ("F", None, *f_position)
        bonds.append(_add(graph, atoms, links))
    atoms, links = _alkene_atoms("Cl", "Br")
    atoms[4] = ("Br", None, -30.0, -20.0)
    bonds.append(_add(graph, atoms, links))
    ez, applicable = _derive(graph)
    assert ez == {} and set(bonds) == applicable


def test_r4s4_ez_that_depends_on_other_stereo() -> None:
    """Prioridad CIP decidida por otros centros o dobles enlaces, no por rangos."""
    for smiles in ("FC=C(/C=C/Cl)/C=C\\Cl", "F/C=C([C@H](F)Cl)/[C@@H](F)Cl"):
        graph, error = smiles_to_molgraph_isolated(smiles)
        assert error is None
        smiles_out, error = molgraph_to_smiles_isolated(graph)
        assert error is None and smiles_out == Chem.CanonSmiles(smiles)


def test_r4s4_explicit_hydrogens_do_not_create_ez() -> None:
    """H–CH=CH–F dibujado, importado y resuelto: nunca E/Z."""
    atoms, bonds = _alkene_atoms("H", "H")
    graph = MolGraph()
    target = _add(graph, atoms, bonds)
    graph.bonds[target].ez_from_drawing = True
    imported = molfile_to_molgraph(molgraph_to_molfile(graph))
    for candidate in (graph, imported):
        assert not any(bond.stereo_ez for bond in candidate.bonds.values())
        ez, applicable = _derive(candidate)
        assert ez == {} and applicable == set()
        assert Chem.CanonSmiles(molgraph_to_smiles_isolated(candidate)[0]) == "C=CF"
    # Una versión intermedia pudo anotarlo: ni contradice ni impide exportar.
    graph.bonds[target].stereo_ez = "Z"
    assert stereo_sync.contradictions_on_load(graph) == []
    assert Chem.CanonSmiles(molgraph_to_smiles_isolated(graph)[0]) == "C=CF"
    stereo_sync.refresh_stereo_descriptors(graph)
    assert graph.bonds[target].stereo_ez is None


# --- 4b: lo no especificado sigue así ---------------------------------------


def _hand_drawn_difluoroethene(*, declared: bool) -> tuple[MolGraph, int]:
    atoms, bonds = _alkene_atoms(None, None)
    atoms.append(("F", None, -20.0, 34.6))
    bonds.append((0, 3, 1))
    graph = MolGraph()
    target = _add(graph, atoms, bonds)
    graph.bonds[target].ez_from_drawing = declared
    return graph, target


def _molfile_bond_codes(molfile: str) -> dict[int, int]:
    """Código de estereo de los enlaces dobles del CTAB V2000."""
    lines = molfile.splitlines()
    atoms, bonds = int(lines[3][:3]), int(lines[3][3:6])
    return {
        index: int(line[9:12])
        for index, line in enumerate(lines[4 + atoms:4 + atoms + bonds])
        if int(line[6:9]) == 2
    }


def test_r4s4_only_a_drawn_double_bond_declares_its_geometry() -> None:
    legacy, _bond = _hand_drawn_difluoroethene(declared=False)
    drawn, bond = _hand_drawn_difluoroethene(declared=True)
    assert molgraph_to_smiles_isolated(legacy)[0] == "FC=CF"
    assert molgraph_to_smiles_isolated(drawn)[0] == "F/C=C/F"
    assert list(_molfile_bond_codes(molgraph_to_molfile(legacy)).values()) == [3]
    assert list(_molfile_bond_codes(molgraph_to_molfile(drawn)).values()) == [0]
    assert molgraph_to_inchi_isolated(legacy)[0].endswith("/h1-2H")
    assert molgraph_to_inchi_isolated(drawn)[0].endswith("/b2-1+")
    # Moverlo a mano cambia lo que declara; girarlo, no.
    for atom in drawn.atoms.values():
        atom.x, atom.y = atom.y, -atom.x
    assert molgraph_to_smiles_isolated(drawn)[0] == "F/C=C/F"
    # Mitad ondulada: el usuario dice que no la conoce.
    single = next(b for b in drawn.bonds.values() if b.id != bond)
    drawn.update_bond(single.id, style=BondStyle.WAVY, stereo=BondStereo.EITHER)
    assert molgraph_to_smiles_isolated(drawn)[0] == "FC=CF"


def test_r4s4_the_mark_only_lives_on_plain_double_bonds() -> None:
    graph, bond = _hand_drawn_difluoroethene(declared=True)
    for change in ({"order": 1}, {"is_aromatic": True},
                   {"style": BondStyle.WAVY, "stereo": BondStereo.EITHER}):
        graph.update_bond(bond, order=2, style=BondStyle.PLAIN, stereo=BondStereo.NONE,
                          is_aromatic=False, ez_from_drawing=True)
        assert graph.bonds[bond].ez_from_drawing
        graph.update_bond(bond, **change)
        assert not graph.bonds[bond].ez_from_drawing, change


def test_r4s4_resolving_an_old_document_does_not_invent_ez() -> None:
    graph, bond = _hand_drawn_difluoroethene(declared=False)
    cip, ez, error = stereo_sync.derive_drawing_descriptors(graph)
    assert error == "" and ez == {bond: "E"}, "las coordenadas sí muestran E"
    stereo_sync.apply_derived_component_descriptors(graph, set(graph.atoms), cip, ez)
    assert graph.bonds[bond].stereo_ez is None
    graph.bonds[bond].stereo_ez = "Z"
    stereo_sync.apply_derived_component_descriptors(graph, set(graph.atoms), cip, ez)
    assert graph.bonds[bond].stereo_ez == "E"


def test_r4s4_unspecified_import_is_marked_in_both_routes() -> None:
    from chemuson.chemio import rdkit_io

    graphs = [smiles_to_molgraph_isolated("FC=CF")[0]]
    if rdkit_io._rdkit_available():
        graphs.append(rdkit_io.rdkit_to_molgraph(Chem.MolFromSmiles("FC=CF")))
    for graph in graphs:
        double = next(bond for bond in graph.bonds.values() if bond.order == 2)
        assert (double.stereo, double.stereo_ez, double.ez_from_drawing) == (
            BondStereo.EITHER, None, False
        )
        ez, applicable = _derive(graph)
        assert ez == {} and applicable == {double.id}
        assert list(_molfile_bond_codes(molgraph_to_molfile(graph)).values()) == [3]


def test_r4s4_v3000_is_never_read_as_an_empty_drawing() -> None:
    """En V3000 los códigos son otros (CFG=2 es «cualquiera», no 3)."""
    from chemuson.chemio import rdkit_io

    molecule = Chem.MolFromSmiles("FC=CF")
    rdDepictor.Compute2DCoords(molecule)
    block = Chem.MolToV3KMolBlock(molecule)
    assert "CFG=2" in block
    if not rdkit_io._rdkit_available():
        with pytest.raises(ValueError, match="V3000"):
            molfile_to_molgraph(block)
        return
    graph = molfile_to_molgraph(block)
    assert molgraph_to_smiles_isolated(graph)[0] == "FC=CF"


def test_r4s4_internal_molfile_writer_uses_v2000_codes() -> None:
    """Sin RDKit: 3 = cis o trans, 0 = usar las coordenadas; 4 es de sencillos."""
    from chemuson.chemio.rdkit_io import _molgraph_to_molfile_fallback

    for declared, code in ((False, 3), (True, 0)):
        graph, _bond = _hand_drawn_difluoroethene(declared=declared)
        assert list(_molfile_bond_codes(_molgraph_to_molfile_fallback(graph)).values()) == [code]
    graph = smiles_to_molgraph_isolated("FC=CF")[0]
    assert list(_molfile_bond_codes(_molgraph_to_molfile_fallback(graph)).values()) == [3]
