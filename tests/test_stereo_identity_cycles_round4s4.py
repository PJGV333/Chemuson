"""Identidad estereoquímica tras varios ciclos, giros y renumeraciones."""

from __future__ import annotations

import math
import random

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.chemio.rdkit_io import molfile_to_molgraph, molgraph_to_molfile  # noqa: E402
from chemuson.chemio.rdkit_safe import (  # noqa: E402
    molgraph_to_inchi_isolated,
    molgraph_to_smiles_isolated,
)
from chemuson.core.model import MolGraph  # noqa: E402

from test_stereo_identity_matrix_round4s4 import (  # noqa: E402
    CASES,
    CRITICAL,
    _assert_identity,
    _canvas,
    _expected,
    _import,
    _pasted,
    _reopened,
)

@pytest.mark.parametrize("name", CRITICAL)
def test_r4s4_identity_survives_five_cycles(name) -> None:
    """SMILES → CMSN → copia → MOL → grafo, cinco veces seguidas."""
    expected = _expected(name)
    graph = _import(CASES[name][0])
    for _cycle in range(5):
        smiles, error = molgraph_to_smiles_isolated(graph, timeout_s=20.0)
        assert error is None, error
        pasted = _pasted(_reopened(_canvas(_import(smiles))))
        graph = molfile_to_molgraph(molgraph_to_molfile(pasted))
    _assert_identity(graph, expected, "cinco ciclos")


INVARIANT = ["ácido L-láctico", "L-mentol", "morfina", "artemisinina", "(E)-1,2-difluoroeteno",
             "1,2-difluoroeteno", "E y sin especificar", "R/S y E", "deuterio Z"]


def _transformed(graph, *, angle=0.0, dx=0.0, dy=0.0, seed=None) -> MolGraph:
    """Copia girada, trasladada y, con `seed`, renumerada y reordenada."""
    result = MolGraph()
    atoms, bonds = list(graph.atoms.values()), list(graph.bonds.values())
    if seed is not None:
        random.Random(seed).shuffle(atoms)
        random.Random(seed + 1).shuffle(bonds)
    cos_a, sin_a = math.cos(angle), math.sin(angle)
    ids = {}
    for atom in atoms:
        ids[atom.id] = result.add_atom(
            atom.element, atom.x * cos_a - atom.y * sin_a + dx,
            atom.x * sin_a + atom.y * cos_a + dy, charge=atom.charge, isotope=atom.isotope,
            stereo_cip=atom.stereo_cip,
        ).id
    for bond in bonds:
        result.add_bond(ids[bond.a1_id], ids[bond.a2_id], order=bond.order, style=bond.style,
                        stereo=bond.stereo, stereo_ez=bond.stereo_ez)
    return result


@pytest.mark.parametrize("name", INVARIANT)
def test_r4s4_identity_does_not_depend_on_drawing_or_numbering(name) -> None:
    expected = _expected(name)
    graph = _import(CASES[name][0])
    for variant in ({"angle": 1.1}, {"angle": math.pi / 2, "dx": 900.0, "dy": -400.0},
                    {"seed": 1}, {"seed": 7, "angle": -2.0}):
        moved = _transformed(graph, **variant)
        assert stereo_sync.contradictions_on_load(moved) == [], variant
        inchi, error = molgraph_to_inchi_isolated(moved, timeout_s=20.0)
        assert (inchi, error) == (expected, None), variant


@pytest.mark.parametrize("name", INVARIANT)
def test_r4s4_writing_order_does_not_change_the_result(name) -> None:
    molecule = Chem.MolFromSmiles(CASES[name][0])
    order = list(range(molecule.GetNumAtoms()))
    random.Random(3).shuffle(order)
    rewritten = Chem.MolToSmiles(Chem.RenumberAtoms(molecule, order), canonical=False)
    _assert_identity(_import(rewritten), _expected(name), rewritten)
