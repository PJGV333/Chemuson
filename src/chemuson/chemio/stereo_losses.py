"""Qué estereoquímica pierde un texto químico respecto al grafo de origen.

No se razona sobre lo que cada formato *podría* conservar: se vuelve a leer el
texto generado, como haría otro programa, y se compara. Sólo se declara aparte
lo que ningún lector estándar puede devolver.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from chemuson.chemio.stereo_sync import (
    declares_ez,
    directional_stereo_components,
    has_stereo_annotations,
)
from chemuson.core.model import MolGraph

FORMAT_NAMES = {"mol": "MOL", "smiles": "SMILES", "inchi": "InChI", "cml": "CML"}
# Extremos cuyo E/Z percibe ChemUSON (`_rdkit_worker._double_bond_ends`).
_EZ_ELEMENTS = frozenset({"C", "N", "P", "As"})


@dataclass
class StereoLosses:
    """Recuento, en centros y dobles enlaces, de lo que no llega al destino."""

    centers: int = 0
    double_bonds: int = 0
    # Quiralidad axial o helicoidal y otros descriptores propios.
    descriptors: int = 0
    # Dobles enlaces con geometría declarada que ChemUSON no sabe comprobar.
    unchecked_double_bonds: int = 0
    # Se leyó, no falta nada, pero describe otra configuración.
    changed: bool = False
    # No se pudo volver a leer.
    unverified: bool = False

    @property
    def lost(self) -> bool:
        return bool(self.centers or self.double_bonds or self.descriptors)

    @property
    def uncertain(self) -> bool:
        return bool(self.unchecked_double_bonds or self.changed or self.unverified)


def _declares_stereo(graph: MolGraph) -> bool:
    return (
        has_stereo_annotations(graph)
        or bool(directional_stereo_components(graph))
        or any(bond.order == 2 and declares_ez(bond) for bond in graph.bonds.values())
    )


def _unchecked_double_bonds(graph: MolGraph) -> int:
    count = 0
    for bond in graph.bonds.values():
        ends = (bond.a1_id, bond.a2_id)
        if (
            bond.order != 2 or bond.is_aromatic or not declares_ez(bond)
            or all(graph.atoms[item].element in _EZ_ELEMENTS for item in ends)
        ):
            continue
        around = [
            [other for other in graph.bonds.values()
             if other.id != bond.id and item in (other.a1_id, other.a2_id)]
            for item in ends
        ]
        if all(1 <= len(items) <= 2 and all(o.order == 1 for o in items) for items in around):
            count += 1
    return count


def stereo_losses(graph: MolGraph, format_name: str, text: str) -> StereoLosses:
    """Compara `graph` con lo que un lector estándar obtiene de `text`."""
    result = StereoLosses(
        descriptors=sum(
            bool(atom.stereo_axial or atom.stereo_helical or atom.stereo_si_re)
            for atom in graph.atoms.values()
        ) + sum(
            bool(bond.stereo_axial or bond.stereo_endo_exo or bond.stereo_helical)
            for bond in graph.bonds.values()
        ),
        unchecked_double_bonds=_unchecked_double_bonds(graph),
    )
    # Sin nada declarado no hay nada que perder ni que comprobar.
    if not _declares_stereo(graph):
        return result
    from chemuson.chemio.rdkit_safe import compare_stereo

    target = text
    if format_name == "cml":
        from chemuson.chemio.cml_io import read_cml

        # Otro programa no conoce las extensiones de ChemUSON.
        target = read_cml(re.sub(r' chemuson:\w+="[^"]*"', "", text)).graph
    response = compare_stereo(graph, format_name, target)
    if not response.get("ok"):
        result.unverified = True
        return result
    source, read = response["source"], response["target"]
    result.centers = max(0, source["centers"] - read["centers"])
    result.double_bonds = max(0, source["double_bonds"] - read["double_bonds"])
    result.changed = not response["same"] and not (result.centers or result.double_bonds)
    return result
