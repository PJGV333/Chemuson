"""Oráculo RDKit independiente para las pruebas de estereoquímica R3.

No importa ChemIO ni `stereo_sync`: construye un RWMol desde el grafo y las
coordenadas Qt, invierte Y y serializa/parsea un MOL con RDKit directamente.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler


def _bond_type(order: int, aromatic: bool):
    if aromatic:
        return Chem.BondType.AROMATIC
    return {
        1: Chem.BondType.SINGLE,
        2: Chem.BondType.DOUBLE,
        3: Chem.BondType.TRIPLE,
    }.get(int(order or 1), Chem.BondType.SINGLE)


def mol_from_qt_coordinates(graph) -> Chem.Mol:
    """Construye un MOL RDKit sin usar las funciones ChemIO corregidas."""
    rw = Chem.RWMol()
    id_map = {}
    for atom in sorted(graph.atoms.values(), key=lambda item: item.id):
        rd_atom = Chem.Atom(atom.element)
        rd_atom.SetFormalCharge(int(getattr(atom, "charge", 0) or 0))
        if getattr(atom, "isotope", None) is not None:
            rd_atom.SetIsotope(int(atom.isotope))
        id_map[atom.id] = rw.AddAtom(rd_atom)
    for bond in sorted(graph.bonds.values(), key=lambda item: item.id):
        aromatic = bool(getattr(bond, "is_aromatic", False))
        rw.AddBond(
            id_map[bond.a1_id],
            id_map[bond.a2_id],
            _bond_type(bond.order, aromatic),
        )
        rd_bond = rw.GetBondBetweenAtoms(id_map[bond.a1_id], id_map[bond.a2_id])
        if aromatic:
            rd_bond.GetBeginAtom().SetIsAromatic(True)
            rd_bond.GetEndAtom().SetIsAromatic(True)
        style = getattr(getattr(bond, "style", None), "value", getattr(bond, "style", ""))
        stereo = getattr(getattr(bond, "stereo", None), "value", getattr(bond, "stereo", ""))
        if style == "wedge" or stereo == "up":
            rd_bond.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif style == "hashed" or stereo == "down":
            rd_bond.SetBondDir(Chem.BondDir.BEGINDASH)
        elif style == "wavy" or stereo == "either":
            rd_bond.SetBondDir(Chem.BondDir.UNKNOWN)
    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(False)
    for atom in graph.atoms.values():
        conf.SetAtomPosition(id_map[atom.id], (atom.x, -atom.y, 0.0))
    mol.AddConformer(conf, assignId=True)
    # El MOL serializado y vuelto a leer es deliberadamente el oráculo.
    parsed = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)
    if parsed is None:
        raise AssertionError("RDKit no pudo parsear el MOL del oráculo")
    Chem.AssignStereochemistry(parsed, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(parsed)
    return parsed


def independent_cip(graph) -> dict[int, str]:
    parsed = mol_from_qt_coordinates(graph)
    ordered_ids = sorted(graph.atoms)
    return {
        atom_id: parsed.GetAtomWithIdx(index).GetProp("_CIPCode")
        for index, atom_id in enumerate(ordered_ids)
        if parsed.GetAtomWithIdx(index).HasProp("_CIPCode")
    }


def independent_smiles(graph) -> str:
    return Chem.MolToSmiles(mol_from_qt_coordinates(graph), isomericSmiles=True)


def canonical_smiles(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise AssertionError(f"SMILES inválido: {smiles}")
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def molblock_identity(molblock: str) -> str:
    mol = Chem.MolFromMolBlock(molblock, removeHs=False)
    if mol is None:
        raise AssertionError("RDKit no pudo parsear el MOL exportado")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
