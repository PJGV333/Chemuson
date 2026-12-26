"""Ronda 4, sección 1b (A): la cuña solo define el centro de su extremo estrecho."""

from __future__ import annotations

import pytest
from rdkit import Chem

from chemuson.chemio import rdkit_io, stereo_sync
from chemuson.chemio.rdkit_safe import (
    conformer_3d_isolated,
    molgraph_to_inchi_isolated,
    molgraph_to_molblock_isolated,
    molgraph_to_smiles_isolated,
)
from chemuson.core.model import BondStereo, BondStyle, MolGraph

# C1 queda R por su cuña; C2 solo tiene el CIP guardado.
EXPECTED = {
    "S": "C[C@H](Br)[C@@H](C)Cl",
    "R": "C[C@@H](Br)[C@@H](C)Cl",
}
STYLES = {
    "wedge": (BondStyle.WEDGE, BondStereo.UP),
    "hashed": (BondStyle.HASHED, BondStereo.DOWN),
}


def _graph(cip: str | None, *, c1_cip: str | None = None, style: str = "wedge"):
    graph = MolGraph()
    ids = [
        graph.add_atom(element, x, y).id
        for element, x, y in (
            ("C", 0.0, 0.0),
            ("C", 40.0, 0.0),
            ("C", -20.0, 35.0),
            ("Cl", -20.0, -35.0),
            ("C", 60.0, 35.0),
            ("Br", 60.0, -35.0),
        )
    ]
    bond_style, bond_stereo = STYLES[style]
    graph.add_bond(ids[0], ids[1], 1, style=bond_style, stereo=bond_stereo)
    for first, second in ((0, 2), (0, 3), (1, 4), (1, 5)):
        graph.add_bond(ids[first], ids[second], 1)
    graph.atoms[ids[0]].stereo_cip = c1_cip
    graph.atoms[ids[1]].stereo_cip = cip
    return graph, ids[0], ids[1]


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None, smiles
    return Chem.MolToSmiles(molecule)


def _export(graph: MolGraph, mode: str) -> dict[str, str]:
    if mode == "isolated":
        results = {
            "smiles": molgraph_to_smiles_isolated(graph, timeout_s=20.0),
            "mol": molgraph_to_molblock_isolated(graph, timeout_s=20.0),
            "inchi": molgraph_to_inchi_isolated(graph, timeout_s=20.0),
        }
        for value, error in results.values():
            assert error is None and value, error
        return {key: value for key, (value, _error) in results.items()}
    if not rdkit_io._direct_rdkit_enabled():
        pytest.skip("requiere CHEMUSON_ENABLE_DIRECT_RDKIT=1")
    molecule, _id_map = rdkit_io.molgraph_to_rdkit_with_map(graph)
    return {
        "smiles": Chem.MolToSmiles(molecule),
        "mol": rdkit_io.molgraph_to_molfile(graph),
        "inchi": Chem.MolToInchi(molecule),
    }


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("cip", ["R", "S"])
def test_r4b_wide_end_keeps_saved_cip_in_every_format(mode: str, cip: str) -> None:
    graph, _c1, _c2 = _graph(cip)
    expected = _canonical(EXPECTED[cip])
    outputs = _export(graph, mode)

    assert _canonical(outputs["smiles"]) == expected
    from_mol = Chem.MolFromMolBlock(outputs["mol"])
    assert from_mol is not None
    assert Chem.MolToSmiles(from_mol) == expected
    assert outputs["inchi"] == Chem.MolToInchi(Chem.MolFromSmiles(expected))


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("style", ["wedge", "hashed"])
def test_r4b_narrow_end_still_follows_the_drawing(mode: str, style: str) -> None:
    drawn, _c1, _c2 = _graph("S", style=style)
    stale, _c1, _c2 = _graph("S", c1_cip="S" if style == "wedge" else "R", style=style)

    drawn_smiles = _canonical(_export(drawn, mode)["smiles"])
    assert _canonical(_export(stale, mode)["smiles"]) == drawn_smiles
    assert (drawn_smiles == _canonical(EXPECTED["S"])) is (style == "wedge")


@pytest.mark.parametrize("mode", ["direct", "isolated"])
@pytest.mark.parametrize("target", ["narrow", "wide"])
def test_r4b_unpreservable_cip_is_an_error(mode: str, target: str) -> None:
    graph, c1, c2 = _graph(None if target == "narrow" else "S")
    # Dos sustituyentes iguales: el átomo deja de poder ser un estereocentro.
    if target == "narrow":
        graph.atoms[c1].stereo_cip = "R"
        next(a for a in graph.atoms.values() if a.element == "Cl").element = "C"
    else:
        next(a for a in graph.atoms.values() if a.element == "Br").element = "C"

    if mode == "isolated":
        for export in (
            molgraph_to_smiles_isolated,
            molgraph_to_molblock_isolated,
            molgraph_to_inchi_isolated,
        ):
            value, error = export(graph, timeout_s=20.0)
            assert value is None
            assert "cannot_preserve_tetrahedral_descriptor" in str(error)
        return
    if not rdkit_io._direct_rdkit_enabled():
        pytest.skip("requiere CHEMUSON_ENABLE_DIRECT_RDKIT=1")
    with pytest.raises(ValueError, match="Cannot preserve tetrahedral"):
        rdkit_io.molgraph_to_rdkit_with_map(graph)
    with pytest.raises(RuntimeError, match="MOL stereo serialization failed"):
        rdkit_io.molgraph_to_molfile(graph)


@pytest.mark.parametrize("cip", ["R", "S"])
def test_r4b_conformer_accepts_wedge_towards_another_center(cip: str) -> None:
    graph, c1, c2 = _graph(cip)
    positions, metadata, error = conformer_3d_isolated(graph, timeout_s=30.0)
    assert error is None and positions, error
    assert metadata["stereochemistry"]["atoms"] == {str(c1): "R", str(c2): cip}


def test_r4b_only_narrow_end_has_directional_bond() -> None:
    graph, c1, c2 = _graph("S")
    assert stereo_sync.atom_has_directional_bond(graph, c1)
    assert not stereo_sync.atom_has_directional_bond(graph, c2)


@pytest.mark.parametrize("cip", ["R", "S"])
def test_r4b_refresh_and_load_keep_wide_end_cip(cip: str) -> None:
    graph, c1, c2 = _graph(cip, c1_cip="S")
    kinds = [(entry["kind"], entry["id"]) for entry in stereo_sync.contradictions_on_load(graph)]
    assert kinds == [("cip", c1)]

    report = stereo_sync.refresh_stereo_descriptors(graph)
    assert report["errors"] == []
    assert report["cip_cleared"] == []
    assert report["cip_kept_undirected"] == [c2]
    assert graph.atoms[c1].stereo_cip == "R"
    assert graph.atoms[c2].stereo_cip == cip


def test_r4b_component_resolution_keeps_wide_end_cip() -> None:
    graph, c1, c2 = _graph("S", c1_cip="S")
    cip, ez, error = stereo_sync.derive_drawing_descriptors(graph)
    assert error == ""
    stereo_sync.apply_derived_component_descriptors(graph, graph.atoms, cip, ez)
    assert graph.atoms[c1].stereo_cip == "R"
    assert graph.atoms[c2].stereo_cip == "S"
