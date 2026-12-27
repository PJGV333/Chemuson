"""Ronda 4, secciones 4b, 4c y 7: identidad estereoquímica entre formatos.

El InChI esperado de las moléculas con `cid` procede de PubChem, no de RDKit.
Morfina y artemisinina se contrastaron además con ChEMBL (CHEMBL70 y
CHEMBL269671). Nunca se comparan SMILES literales de versiones distintas.
"""

from __future__ import annotations

import math
import random

import pytest

pytest.importorskip("rdkit")

from PyQt6.QtCore import QPointF  # noqa: E402
from PyQt6.QtWidgets import QApplication  # noqa: E402
from rdkit import Chem  # noqa: E402

from chemuson.chemio import stereo_sync  # noqa: E402
from chemuson.chemio.persistence import PersistenceManager  # noqa: E402
from chemuson.chemio.rdkit_io import molfile_to_molgraph, molgraph_to_molfile  # noqa: E402
from chemuson.chemio.rdkit_safe import (  # noqa: E402
    molgraph_to_inchi_isolated,
    molgraph_to_smiles_isolated,
    smiles_to_molgraph_isolated,
)
from chemuson.core.model import MolGraph  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402

# nombre: (SMILES, InChI de PubChem, CID)
REFERENCES = {
    "ácido L-láctico": ("C[C@@H](C(=O)O)O", "InChI=1S/C3H6O3/c1-2(4)3(5)6/h2,4H,1H3,(H,5,6)/t2-/m0/s1", 107689),
    "(R)-2-butanol": ("CC[C@@H](C)O", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1", 84682),
    "ácido meso-tartárico": ("[C@@H]([C@@H](C(=O)O)O)(C(=O)O)O", "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2+", 447315),
    "ácido D-tartárico": ("[C@H]([C@@H](C(=O)O)O)(C(=O)O)O", "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2-/m0/s1", 439655),
    "L-mentol": ("C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C", "InChI=1S/C10H20O/c1-7(2)9-5-4-8(3)6-10(9)11/h7-11H,4-6H2,1-3H3/t8-,9+,10-/m1/s1", 16666),
    "esomeprazol": ("CC1=CN=C(C(=C1OC)C)C[S@](=O)C2=NC3=C(N2)C=C(C=C3)OC", "InChI=1S/C17H19N3O3S/c1-10-8-18-15(11(2)16(10)23-4)9-24(21)17-19-13-6-5-12(22-3)7-14(13)20-17/h5-8H,9H2,1-4H3,(H,19,20)/t24-/m0/s1", 9568614),
    "morfina": ("CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O", "InChI=1S/C17H19NO3/c1-18-7-6-17-10-3-5-13(20)16(17)21-15-12(19)4-2-9(14(15)17)8-11(10)18/h2-5,10-11,13,16,19-20H,6-8H2,1H3/t10-,11+,13-,16-,17-/m0/s1", 5288826),
    "artemisinina": ("C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C", "InChI=1S/C15H22O5/c1-8-4-5-11-9(2)12(16)17-13-15(11)10(8)6-7-14(3,18-13)19-20-15/h8-11,13H,4-7H2,1-3H3/t8-,9-,10+,11+,13-,14-,15-/m1/s1", 68827),
    "artemisinina, otro orden": ("C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@@]23OO4", "InChI=1S/C15H22O5/c1-8-4-5-11-9(2)12(16)17-13-15(11)10(8)6-7-14(3,18-13)19-20-15/h8-11,13H,4-7H2,1-3H3/t8-,9-,10+,11+,13-,14-,15-/m1/s1", 68827),
    "colesterol": ("C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C", "InChI=1S/C27H46O/c1-18(2)7-6-8-19(3)23-11-12-24-22-10-9-20-17-21(28)13-15-26(20,4)25(22)14-16-27(23,24)5/h9,18-19,21-25,28H,6-8,10-17H2,1-5H3/t19-,21+,22+,23-,24+,25+,26+,27-/m1/s1", 5997),
    "fluoroeteno": ("C=CF", "InChI=1S/C2H3F/c1-2-3/h2H,1H2", 6339),
    "1,2-difluoroeteno": ("FC=CF", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H", 14841),
    "(E)-1,2-difluoroeteno": ("F/C=C/F", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H/b2-1+", 5365501),
    "(Z)-1,2-difluoroeteno": ("F/C=C\\F", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H/b2-1-", 5462921),
    "ácido maleico": ("C(=C\\C(=O)O)\\C(=O)O", "InChI=1S/C4H4O4/c5-3(6)1-2-4(7)8/h1-2H,(H,5,6)(H,7,8)/b2-1-", 444266),
    "ácido fumárico": ("C(=C/C(=O)O)\\C(=O)O", "InChI=1S/C4H4O4/c5-3(6)1-2-4(7)8/h1-2H,(H,5,6)(H,7,8)/b2-1+", 444972),
    "(E)-2-buteno": ("C/C=C/C", "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+", 62695),
    "(Z)-2-buteno": ("C/C=C\\C", "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-", 5287573),
    "(E)-estilbeno": ("C1=CC=C(C=C1)/C=C/C2=CC=CC=C2", "InChI=1S/C14H12/c1-3-7-13(8-4-1)11-12-14-9-5-2-6-10-14/h1-12H/b12-11+", 638088),
    "(Z)-estilbeno": ("C1=CC=C(C=C1)/C=C\\C2=CC=CC=C2", "InChI=1S/C14H12/c1-3-7-13(8-4-1)11-12-14-9-5-2-6-10-14/h1-12H/b12-11-", 5356785),
}

# Sin referencia externa: la expectativa es la propia configuración escrita.
WRITTEN = {
    "2-buteno sin especificar": "CC=CC",
    "estilbeno sin especificar": "c1ccccc1C=Cc1ccccc1",
    "propeno": "CC=C",
    "isobuteno": "CC(C)=C",
    "(2R,3R)-2,3-diclorobutano": "C[C@@H](Cl)[C@@H](C)Cl",
    "meso-2,3-diclorobutano": "C[C@H](Cl)[C@@H](C)Cl",
    "fosfina quiral": "CC[P@](C)c1ccccc1",
    "dos E": "C/C=C/C=C/C",
    "E y sin especificar": "C/C=C/CC=CC",
    "dos sin especificar": "CC=CCC=CC",
    "R/S y alqueno sin especificar": "C[C@H](O)CC=CC",
    "R/S y E": "C[C@H](O)C/C=C/C",
    "E y centro sin especificar": "CC(O)C/C=C/C",
    "deuterio E": "[2H]/C=C/F",
    "deuterio Z": "[2H]/C=C\\F",
    "deuterio sin especificar": "[2H]C=CF",
    "tritio y deuterio": "[2H]/C([3H])=C/F",
    "cicloocteno sin especificar": "C1CCCC=CCC1",
}

CASES = {
    **{name: (smiles, inchi) for name, (smiles, inchi, _cid) in REFERENCES.items()},
    **{name: (smiles, None) for name, smiles in WRITTEN.items()},
}
# Lo que se puede perder en cada vuelta se acumula: cinco ciclos completos.
CRITICAL = ["1,2-difluoroeteno", "(E)-1,2-difluoroeteno", "E y sin especificar",
            "R/S y alqueno sin especificar", "deuterio sin especificar", "morfina",
            "artemisinina", "artemisinina, otro orden"]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _expected(name) -> str:
    smiles, inchi = CASES[name]
    computed = Chem.MolToInchi(Chem.MolFromSmiles(smiles))
    if inchi is not None:
        assert computed == inchi, "el SMILES de partida no es el compuesto de referencia"
    return computed


def _import(smiles) -> MolGraph:
    graph, error = smiles_to_molgraph_isolated(smiles, timeout_s=20.0)
    assert error is None, error
    return graph


def _identities(graph) -> dict[str, str]:
    """InChI del grafo por tres caminos: SMILES, MOL (y SDF) e InChI directo."""
    smiles, error = molgraph_to_smiles_isolated(graph, timeout_s=20.0)
    assert error is None, error
    molfile = molgraph_to_molfile(graph)
    supplier = Chem.SDMolSupplier()
    supplier.SetData(molfile + "\n$$$$\n")
    inchi, error = molgraph_to_inchi_isolated(graph, timeout_s=20.0)
    assert error is None, error
    return {
        "smiles": Chem.MolToInchi(Chem.MolFromSmiles(smiles)),
        "mol": Chem.MolToInchi(Chem.MolFromMolBlock(molfile)),
        "sdf": Chem.MolToInchi(supplier[0]),
        "inchi": inchi,
    }


def _assert_identity(graph, expected, where) -> None:
    assert _identities(graph) == dict.fromkeys(("smiles", "mol", "sdf", "inchi"), expected), where


def _canvas(graph) -> ChemusonCanvas:
    canvas = ChemusonCanvas()
    canvas._insert_molgraph(graph)
    return canvas


def _reopened(canvas) -> ChemusonCanvas:
    copy = ChemusonCanvas()
    contradictions = PersistenceManager.load_from_dict(PersistenceManager.save_to_dict(canvas), copy)
    assert contradictions == []
    return copy


def _pasted(canvas) -> MolGraph:
    canvas.scene.clearSelection()
    for item in [*canvas.atom_items.values(), *canvas.bond_items.values()]:
        item.setSelected(True)
    canvas._sync_selection_from_scene()
    before = set(canvas.model.atoms)
    canvas._paste_selection_payload(canvas._build_selection_payload())
    pasted = set(canvas.model.atoms) - before
    bonds = [bond for bond in canvas.model.bonds.values() if bond.a1_id in pasted]
    return canvas._build_selection_graph(pasted, bonds)


@pytest.mark.parametrize("name", CASES)
def test_r4s4_identity_survives_every_route(name) -> None:
    expected = _expected(name)
    graph = _import(CASES[name][0])
    _assert_identity(graph, expected, "importado")
    assert stereo_sync.contradictions_on_load(graph) == []
    _assert_identity(molfile_to_molgraph(molgraph_to_molfile(graph)), expected, "MOL")
    canvas = _canvas(graph)
    _assert_identity(_reopened(canvas).model, expected, "guardado y reabierto")
    _assert_identity(_pasted(canvas), expected, "copiado y pegado")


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


@pytest.mark.parametrize("name", ["ácido L-láctico", "R/S y E", "1,2-difluoroeteno"])
def test_r4s4_moving_undoing_and_reflecting_twice(name) -> None:
    from chemuson.gui.commands.transform_commands import MoveAtomsCommand

    expected = _expected(name)
    canvas = _canvas(_import(CASES[name][0]))
    initial = {key: (atom.x, atom.y) for key, atom in canvas.model.atoms.items()}
    moved = {key: (x + 300.0, y - 80.0) for key, (x, y) in initial.items()}
    mirrored = {key: (x, 2 * 100.0 - y) for key, (x, y) in initial.items()}
    canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, initial, moved))
    _assert_identity(canvas.model, expected, "trasladado")
    canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, moved, mirrored))
    canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, mirrored, initial))
    _assert_identity(canvas.model, expected, "reflejado dos veces")
    for _step in range(3):
        canvas.undo_stack.undo()
    for _step in range(3):
        canvas.undo_stack.redo()
    _assert_identity(canvas.model, expected, "deshecho y rehecho")


@pytest.mark.parametrize("name", ["morfina", "artemisinina", "artemisinina, otro orden"])
def test_r4s4_generated_drawing_recovers_every_center(name) -> None:
    """El dibujo, sin las letras guardadas, define la misma molécula."""
    from tools.stereo_oracle_round3 import independent_smiles

    graph = _import(CASES[name][0])
    assert Chem.MolToInchi(Chem.MolFromSmiles(independent_smiles(graph))) == _expected(name)


# --- Doble enlace trazado en el lienzo ---------------------------------------


def _trace(canvas, *, z: bool):
    """F–C=C–F trazado con las herramientas del lienzo."""
    from chemuson.gui.commands import AddAtomCommand

    ids = []
    for element, x, y in (("F", -20.0, 34.6), ("C", 0.0, 0.0), ("C", 40.0, 0.0),
                          ("F", 60.0, 34.6 if z else -34.6)):
        command = AddAtomCommand(canvas.model, canvas, element, x, y)
        canvas.undo_stack.push(command)
        ids.append(command.atom_id)
    for first, second in zip(ids, ids[1:]):
        canvas._add_bond_between(first, second)
    return canvas.model.find_bond_between(ids[1], ids[2])


@pytest.mark.parametrize("z, inchi", [(False, "/b2-1+"), (True, "/b2-1-")])
def test_r4s4_a_traced_alkene_keeps_what_was_drawn(z, inchi) -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=z)
    canvas._set_bond_order_hotkey(bond.id, 2)
    assert (bond.ez_from_drawing, bond.stereo_ez) == (True, None)
    expected = "InChI=1S/C2H2F2/c3-1-2-4/h1-2H" + inchi
    _assert_identity(canvas.model, expected, "trazado")
    _assert_identity(_reopened(canvas).model, expected, "reabierto")
    _assert_identity(_pasted(canvas), expected, "pegado")
    canvas.undo_stack.undo()  # el pegado
    canvas.undo_stack.undo()
    assert (bond.order, bond.ez_from_drawing) == (1, False)
    canvas.undo_stack.redo()
    assert (bond.order, bond.ez_from_drawing) == (2, True)


def test_r4s4_editing_an_unspecified_import_is_explicit() -> None:
    """Moverlo no declara nada; volver a aplicarle el doble enlace, sí."""
    from chemuson.gui.commands.transform_commands import MoveAtomsCommand

    canvas = _canvas(_import("FC=CF"))
    unspecified = CASES["1,2-difluoroeteno"][1]
    fluorine = next(atom for atom in canvas.model.atoms.values() if atom.element == "F")
    before = {fluorine.id: (fluorine.x, fluorine.y)}
    after = {fluorine.id: (fluorine.x + 5.0, fluorine.y - 5.0)}
    canvas.undo_stack.push(MoveAtomsCommand(canvas.model, canvas, before, after))
    _assert_identity(canvas.model, unspecified, "movido")
    double = next(bond for bond in canvas.model.bonds.values() if bond.order == 2)
    canvas._set_bond_order_hotkey(double.id, 2)
    assert molgraph_to_inchi_isolated(canvas.model)[0] == CASES["(E)-1,2-difluoroeteno"][1]
    canvas.undo_stack.undo()
    _assert_identity(canvas.model, unspecified, "deshecho")


def test_r4s4_old_documents_without_the_mark_stay_unspecified() -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=False)
    canvas._set_bond_order_hotkey(bond.id, 2)
    data = PersistenceManager.save_to_dict(canvas)
    marked = [item for item in data["model"]["bonds"] if item.pop("ez_from_drawing", False)]
    assert len(marked) == 1, "la clave sólo se escribe donde hace falta"
    old = ChemusonCanvas()
    PersistenceManager.load_from_dict(data, old)
    _assert_identity(old.model, CASES["1,2-difluoroeteno"][1], "documento antiguo")


@pytest.mark.parametrize("declared", [False, True])
def test_r4s4_clean2d_neither_declares_nor_loses_geometry(declared) -> None:
    from chemuson.chemio.rdkit_safe import clean2d_isolated

    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=True)
    canvas._set_bond_order_hotkey(bond.id, 2)
    bond.ez_from_drawing = declared
    positions, error = clean2d_isolated(canvas.model, timeout_s=20.0)
    assert error is None and positions
    for atom_id, (x, y) in positions.items():
        canvas.model.update_atom_position(atom_id, x, y)
    name = "(Z)-1,2-difluoroeteno" if declared else "1,2-difluoroeteno"
    _assert_identity(canvas.model, CASES[name][1], "Clean 2D")


def test_r4s4_template_insertion_at_a_point_keeps_the_mark() -> None:
    source = ChemusonCanvas()
    bond = _trace(source, z=False)
    source._set_bond_order_hotkey(bond.id, 2)
    canvas = ChemusonCanvas()
    canvas._insert_molgraph_at(source.model, QPointF(300.0, 300.0))
    _assert_identity(canvas.model, CASES["(E)-1,2-difluoroeteno"][1], "plantilla")


# --- CML dentro de la matriz (sección 4f) ----------------------------------------


@pytest.mark.parametrize("name", CASES)
def test_r4s5_cmsn_cml_cmsn_keeps_the_molecule(name) -> None:
    from chemuson.chemio.cml_io import cml_to_molgraph, molgraph_to_cml

    opened = _reopened(_canvas(_import(CASES[name][0])))
    converted = _canvas(cml_to_molgraph(molgraph_to_cml(opened.model)))
    _assert_identity(_reopened(converted).model, _expected(name), "CMSN → CML → CMSN")
