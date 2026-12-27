from __future__ import annotations

"""Importación/exportación CML con estereoquímica.

Cada archivo lleva dos capas:

- **CML estándar**, para otros programas: `atomParity` en los centros,
  `bondStereo` C/T con `atomRefs4` en los dobles enlaces, y W/H en las cuñas.
  Las coordenadas siguen la convención química (+Y hacia arriba).
- **Extensiones de ChemUSON** (`https://chemuson.org/schema`): R/S y E/Z
  guardados, trazo de cada enlace y si la geometría la declaró el usuario. Sólo
  las lee ChemUSON.

Si las dos capas no coinciden no se elige en silencio: se conserva el
descriptor que contradice al dibujo y la revisión habitual de contradicciones
pregunta al abrir. Los archivos de versiones anteriores no llevan
`chemuson:cmlVersion`; tienen +Y hacia abajo y no guardaban E/Z.
"""

import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass

from chemuson.core.model import BondStyle, BondStereo, MolGraph

_CML_NS = "http://www.xml-cml.org/schema"
_CHEMUSON_NS = "https://chemuson.org/schema"
_CML_VERSION = "2"
_TETRAHEDRAL_MARKS = {
    BondStyle.WEDGE: ("W", BondStereo.UP),
    BondStyle.HASHED: ("H", BondStereo.DOWN),
}
# Descriptores internos que CML estándar no contempla.
_ATOM_TEXT = {
    "stereo_cip": "stereoCip", "stereo_axial": "stereoAxial",
    "stereo_helical": "stereoHelical", "stereo_si_re": "stereoSiRe",
}
_ATOM_INT = {
    "oxidation_state": "oxidationState", "group_h_cap": "groupHCap", "mapping": "mapping",
}
_BOND_TEXT = {
    "stereo_ez": "stereoEz", "stereo_axial": "stereoAxial",
    "stereo_endo_exo": "stereoEndoExo", "stereo_helical": "stereoHelical",
}
ET.register_namespace("cml", _CML_NS)
ET.register_namespace("chemuson", _CHEMUSON_NS)


@dataclass
class CmlDocument:
    """Resultado de leer un CML."""

    graph: MolGraph
    # Escrito por una versión de ChemUSON que no registraba la convención.
    legacy: bool = False
    # Hay coordenadas ajenas o antiguas: la geometría de un doble enlace sin
    # `bondStereo` puede ser intencionada o no.
    undeclared_double_bonds: bool = False
    # Indicaciones estándar que no se pudieron interpretar.
    unread_stereo: int = 0


def molgraph_to_cml(graph: MolGraph) -> str:
    """Serializa un ``MolGraph`` a CML 2D con extensiones Chemuson."""
    root = ET.Element(_q("cml"), {_cq("cmlVersion"): _CML_VERSION})
    parities, double_bonds = _standard_stereo(graph)
    molecule = ET.SubElement(root, _q("molecule"), {"id": "m1"})
    atom_array = ET.SubElement(molecule, _q("atomArray"))
    atom_ids: dict[int, str] = {}
    for atom in sorted(graph.atoms.values(), key=lambda item: item.id):
        atom_ref = f"a{int(atom.id)}"
        atom_ids[int(atom.id)] = atom_ref
        attrs = {
            "id": atom_ref,
            "elementType": str(atom.element),
            "x2": _num(atom.x),
            "y2": _num(-atom.y),
        }
        if int(getattr(atom, "charge", 0) or 0):
            attrs["formalCharge"] = str(int(atom.charge))
        if getattr(atom, "isotope", None) is not None:
            attrs["isotopeNumber"] = str(int(atom.isotope))
        if int(getattr(atom, "radical_electrons", 0) or 0):
            attrs[_cq("radicalElectrons")] = str(int(atom.radical_electrons))
        if getattr(atom, "explicit_h", None) is not None:
            attrs[_cq("explicitH")] = str(int(atom.explicit_h))
        if bool(getattr(atom, "is_explicit", False)):
            attrs[_cq("isExplicit")] = "true"
        if bool(getattr(atom, "no_implicit", False)):
            attrs[_cq("noImplicit")] = "true"
        r_subs = getattr(atom, "r_group_substituents", ()) or ()
        if r_subs:
            attrs[_cq("rGroupSubstituents")] = ",".join(str(item) for item in r_subs)
        _write_attributes(attrs, atom, {**_ATOM_TEXT, **_ATOM_INT})
        atom_el = ET.SubElement(atom_array, _q("atom"), attrs)
        if int(atom.id) in parities:
            references, sign = parities[int(atom.id)]
            parity = ET.SubElement(
                atom_el, _q("atomParity"), {"atomRefs4": " ".join(f"a{item}" for item in references)}
            )
            parity.text = str(sign)

    bond_array = ET.SubElement(molecule, _q("bondArray"))
    for bond in sorted(graph.bonds.values(), key=lambda item: item.id):
        a1 = atom_ids.get(int(bond.a1_id))
        a2 = atom_ids.get(int(bond.a2_id))
        if not a1 or not a2:
            continue
        attrs = {
            "id": f"b{int(bond.id)}",
            "atomRefs2": f"{a1} {a2}",
            "order": "A" if bool(getattr(bond, "is_aromatic", False)) else str(int(getattr(bond, "order", 1) or 1)),
        }
        style = getattr(bond, "style", BondStyle.PLAIN)
        stereo = getattr(bond, "stereo", BondStereo.NONE)
        attrs[_cq("style")] = str(getattr(style, "value", style))
        attrs[_cq("stereo")] = str(getattr(stereo, "value", stereo))
        if getattr(bond, "display_order", None) is not None:
            attrs[_cq("displayOrder")] = str(int(bond.display_order))
        if getattr(bond, "donor_atom_id", None) is not None:
            attrs[_cq("donorAtomId")] = atom_ids.get(int(bond.donor_atom_id), "")
        _write_attributes(attrs, bond, _BOND_TEXT)
        if getattr(bond, "ez_from_drawing", False):
            attrs[_cq("ezFromDrawing")] = "true"
        bond_el = ET.SubElement(bond_array, _q("bond"), attrs)
        if int(bond.id) in double_bonds:
            references, cis = double_bonds[int(bond.id)]
            mark = ET.SubElement(
                bond_el, _q("bondStereo"), {"atomRefs4": " ".join(f"a{item}" for item in references)}
            )
            mark.text = "C" if cis else "T"
        elif style in _TETRAHEDRAL_MARKS:
            ET.SubElement(bond_el, _q("bondStereo")).text = _TETRAHEDRAL_MARKS[style][0]
    return ET.tostring(root, encoding="unicode", xml_declaration=True)


def _standard_stereo(graph: MolGraph):
    """`({átomo: (referencias, signo)}, {enlace: (referencias, cis)})`.

    Vacío si RDKit no puede calcularlo: quedan las extensiones, y quien exporta
    lo comprueba y avisa.
    """
    from chemuson.chemio.rdkit_safe import cml_stereo
    from chemuson.chemio.stereo_sync import has_stereo_annotations

    if not has_stereo_annotations(graph) and not any(
        bond.ez_from_drawing or bond.style in _TETRAHEDRAL_MARKS for bond in graph.bonds.values()
    ):
        return {}, {}
    response = cml_stereo(graph)
    if not response.get("ok"):
        return {}, {}
    ids = sorted(graph.atoms)
    parities = {
        ids[index]: ([ids[item] for item in references], sign)
        for index, references, sign in response["parities"]
    }
    double_bonds = {}
    for *references, cis in response["double_bonds"]:
        atoms = [ids[item] for item in references]
        bond = graph.find_bond_between(atoms[1], atoms[2])
        # `atomRefs4` lleva en el centro los átomos del enlace, en su orden.
        if bond.a1_id != atoms[1]:
            atoms.reverse()
        double_bonds[int(bond.id)] = (atoms, cis)
    return parities, double_bonds


def cml_to_molgraph(cml: str) -> MolGraph:
    """Importa CML a ``MolGraph``."""
    return read_cml(cml).graph


def read_cml(cml: str) -> CmlDocument:
    """Lee un CML propio, antiguo o de otro programa."""
    root = ET.fromstring(str(cml or ""))
    current = root.attrib.get(_cq("cmlVersion")) is not None
    legacy = not current and any(
        name.startswith(f"{{{_CHEMUSON_NS}}}") for element in root.iter() for name in element.attrib
    )
    # Las versiones anteriores escribían la Y de pantalla.
    y_sign = 1.0 if legacy else -1.0
    graph = MolGraph()
    atom_id_map: dict[str, int] = {}
    parities: list[tuple[int, list[str], str]] = []
    has_coordinates = False
    for atom_el in _elements(root, "atom"):
        cml_id = atom_el.attrib.get("id") or f"a{len(atom_id_map) + 1}"
        element = atom_el.attrib.get("elementType", "C")
        has_coordinates = has_coordinates or "x2" in atom_el.attrib
        isotope = "isotopeNumber" if "isotopeNumber" in atom_el.attrib else "isotope"
        atom = graph.add_atom(
            element,
            _float_attr(atom_el, "x2", 0.0),
            y_sign * _float_attr(atom_el, "y2", 0.0) + 0.0,
            charge=_int_attr(atom_el, "formalCharge", 0),
            isotope=_optional_int_attr(atom_el, isotope),
            radical_electrons=_int_attr(atom_el, _cq("radicalElectrons"), 0),
            explicit_h=_optional_int_attr(atom_el, _cq("explicitH")),
            is_explicit=_bool_attr(atom_el, _cq("isExplicit"), element != "C"),
            no_implicit=_bool_attr(atom_el, _cq("noImplicit"), False),
            r_group_substituents=_split_csv(atom_el.attrib.get(_cq("rGroupSubstituents"))),
            **{name: atom_el.attrib.get(_cq(attribute)) for name, attribute in _ATOM_TEXT.items()},
            **{name: _optional_int_attr(atom_el, _cq(attribute)) for name, attribute in _ATOM_INT.items()},
        )
        atom_id_map[cml_id] = atom.id
        for child in _elements(atom_el, "atomParity"):
            parities.append((atom.id, child.attrib.get("atomRefs4", "").split(), child.text or ""))

    double_bonds: list[tuple[list[str], str]] = []
    unread = 0
    for bond_el in _elements(root, "bond"):
        refs = str(bond_el.attrib.get("atomRefs2", "")).split()
        if len(refs) != 2 or refs[0] not in atom_id_map or refs[1] not in atom_id_map:
            continue
        order_text = str(bond_el.attrib.get("order", "1")).strip().upper()
        is_aromatic = order_text == "A"
        order = 1 if is_aromatic else {"S": 1, "D": 2, "T": 3}.get(order_text) or _safe_int(order_text, 1)
        style = _parse_enum(BondStyle, bond_el.attrib.get(_cq("style")), BondStyle.PLAIN)
        stereo = _parse_enum(BondStereo, bond_el.attrib.get(_cq("stereo")), BondStereo.NONE)
        marks = [
            (child.attrib.get("atomRefs4", "").split(), (child.text or "").strip().upper())
            for child in _elements(bond_el, "bondStereo")
        ]
        if "bondStereo" in bond_el.attrib:  # Así lo escribe RDKit.
            marks.append(([], bond_el.attrib["bondStereo"].strip().upper()))
        for references, value in marks:
            wedge = next((key for key, mark in _TETRAHEDRAL_MARKS.items() if mark[0] == value), None)
            if value in {"C", "T"}:
                double_bonds.append((references, value))
            elif wedge is None:
                unread += 1
            elif style == BondStyle.PLAIN and not legacy and not current:
                style, stereo = wedge, _TETRAHEDRAL_MARKS[wedge][1]
        donor_ref = bond_el.attrib.get(_cq("donorAtomId"))
        donor_atom_id = atom_id_map.get(donor_ref) if donor_ref else None
        graph.add_bond(
            atom_id_map[refs[0]],
            atom_id_map[refs[1]],
            order=order,
            style=style,
            stereo=stereo,
            is_aromatic=is_aromatic,
            display_order=_optional_int_attr(bond_el, _cq("displayOrder")),
            donor_atom_id=donor_atom_id,
            ez_from_drawing=_bool_attr(bond_el, _cq("ezFromDrawing"), False),
            **{name: bond_el.attrib.get(_cq(attribute)) for name, attribute in _BOND_TEXT.items()},
        )
    if not legacy and not current:
        # RDKit escribe la cuña en el orden interno del enlace. Si sólo el
        # segundo átomo es un centro, el extremo estrecho es el suyo.
        centers = {atom_id for atom_id, _references, _text in parities}
        for bond in graph.bonds.values():
            if bond.style in _TETRAHEDRAL_MARKS and bond.a1_id not in centers and bond.a2_id in centers:
                bond.a1_id, bond.a2_id = bond.a2_id, bond.a1_id
        from chemuson.chemio.rdkit_io import _scale_to_default

        _scale_to_default(graph)
    unread += _merge_standard_stereo(
        graph, atom_id_map, parities, double_bonds, external=not legacy and not current,
        depict=not has_coordinates and len(graph.atoms) > 1,
    )
    return CmlDocument(graph, legacy, not current and has_coordinates, unread)


def _merge_standard_stereo(
    graph: MolGraph, atom_id_map, parities, double_bonds, *, external: bool, depict: bool
) -> int:
    """Aplica la capa estándar; devuelve cuántas indicaciones no se entendieron.

    Donde el archivo no trae descriptor propio, vale el estándar. Si ambos
    discrepan se guarda el que contradice al dibujo, para que se pregunte.
    """
    wedges_only = external and any(b.style in _TETRAHEDRAL_MARKS for b in graph.bonds.values())
    if not parities and not double_bonds and not wedges_only and not depict:
        return 0
    from chemuson.chemio.rdkit_safe import cml_stereo

    ids = sorted(graph.atoms)
    index_of = {atom_id: index for index, atom_id in enumerate(ids)}
    unread = 0
    request = {"parities": [], "double_bonds": [], "depict": depict}
    for atom_id, references, text in parities:
        sign = _sign(text)
        if len(references) != 4 or not sign or any(item not in atom_id_map for item in references):
            unread += 1
            continue
        request["parities"].append(
            [index_of[atom_id], [index_of[atom_id_map[item]] for item in references], sign]
        )
    repeated = Counter(frozenset(references[1:3]) for references, _value in double_bonds)
    for references, value in double_bonds:
        if (
            len(references) != 4
            or any(item not in atom_id_map for item in references)
            or repeated[frozenset(references[1:3])] > 1
        ):
            unread += 1
            continue
        request["double_bonds"].append(
            [*(index_of[atom_id_map[item]] for item in references), value == "C"]
        )
    response = cml_stereo(graph, request)
    if not response.get("ok"):
        return unread + len(request["parities"]) + len(request["double_bonds"])
    for atom_id, (x, y) in zip(ids, response.get("positions", [])):
        graph.update_atom_position(atom_id, x, -y)
    if depict:
        from chemuson.chemio.rdkit_io import _scale_to_default

        _scale_to_default(graph)
        # La geometría la inventa el dibujo: igual que al importar un SMILES.
        for begin, end in response["unspecified"]:
            bond = graph.find_bond_between(ids[begin], ids[end])
            bond.style, bond.stereo = BondStyle.WAVY, BondStereo.EITHER

    standard = {ids[index]: label for index, label in response["cip"]}
    drawn = {} if depict else {ids[index]: label for index, label in response["drawn_cip"]}
    if external and not parities:
        # Las cuñas de otro programa definen el centro, como al importar un MOL.
        standard = dict(drawn)
    # Un archivo ajeno que se contradice no es fiable donde no hay cuña con que
    # contrastarlo: esos centros quedan sin especificar y se declaran.
    unreliable = external and any(
        drawn.get(atom_id, label) != label for atom_id, label in standard.items()
    )
    redrawn = set()
    for atom_id, label in standard.items():
        atom = graph.atoms[atom_id]
        shown = drawn.get(atom_id)
        if shown is None and unreliable:
            unread += 1
        elif shown is None:
            redrawn.add(atom_id)
            atom.stereo_cip = atom.stereo_cip or label
        elif external or label != shown:
            atom.stereo_cip = label
    for index, count in response["conflicts"]:
        # Una de las declaraciones contradice por fuerza al dibujo: se pregunta.
        # Sin dibujo no hay nada que comparar y el centro queda sin especificar.
        atom = graph.atoms[ids[index]]
        shown = drawn.get(atom.id)
        atom.stereo_cip = {"R": "S", "S": "R"}.get(shown)
        if shown is None:
            unread += count
    for begin, end, kind in response["wedges"]:
        bond = graph.find_bond_between(ids[begin], ids[end])
        if ids[begin] in redrawn and bond.style == BondStyle.PLAIN and bond.order == 1:
            if bond.a1_id != ids[begin]:
                bond.a1_id, bond.a2_id = bond.a2_id, bond.a1_id
            bond.style = BondStyle(kind)
            bond.stereo = _TETRAHEDRAL_MARKS[bond.style][1]

    shown_ez = {frozenset(pair): label for *pair, label in response["drawn_ez"]}
    for begin, end, label in response["ez"]:
        bond = graph.find_bond_between(ids[begin], ids[end])
        saved = bond.stereo_ez
        shown = shown_ez.get(frozenset((begin, end)))
        if saved and label != saved:
            bond.stereo_ez = label if label != shown else saved
        elif not saved and (label != shown or not bond.ez_from_drawing):
            bond.stereo_ez = label
    return unread + int(response.get("invalid", 0))


def _sign(text: str) -> int:
    try:
        value = float(text)
    except ValueError:
        return 0
    return (value > 0) - (value < 0)


def _write_attributes(attrs: dict[str, str], entity, names: dict[str, str]) -> None:
    for name, attribute in names.items():
        value = getattr(entity, name, None)
        if value is not None and str(value).strip():
            attrs[_cq(attribute)] = str(value)


def _q(name: str) -> str:
    return f"{{{_CML_NS}}}{name}"


def _cq(name: str) -> str:
    return f"{{{_CHEMUSON_NS}}}{name}"


def _elements(root: ET.Element, local_name: str) -> list[ET.Element]:
    return [element for element in root.iter() if element.tag.split("}")[-1] == local_name]


def _num(value: object) -> str:
    return f"{float(value):.6g}"


def _safe_int(value: object, default: int = 0) -> int:
    try:
        return int(value)
    except Exception:
        return int(default)


def _int_attr(element: ET.Element, name: str, default: int = 0) -> int:
    return _safe_int(element.attrib.get(name), default)


def _optional_int_attr(element: ET.Element, name: str) -> int | None:
    if name not in element.attrib:
        return None
    return _safe_int(element.attrib.get(name), 0)


def _float_attr(element: ET.Element, name: str, default: float = 0.0) -> float:
    try:
        return float(element.attrib.get(name, default))
    except Exception:
        return float(default)


def _bool_attr(element: ET.Element, name: str, default: bool = False) -> bool:
    if name not in element.attrib:
        return bool(default)
    return str(element.attrib.get(name, "")).strip().lower() in {"1", "true", "yes"}


def _split_csv(value: str | None) -> tuple[str, ...]:
    if not value:
        return ()
    return tuple(item.strip() for item in value.split(",") if item.strip())


def _parse_enum(enum_cls, value: str | None, default):
    try:
        return enum_cls(value)
    except Exception:
        return default
