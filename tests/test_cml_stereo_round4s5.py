"""Ronda 4, sección 4f: estereoquímica en CML.

Un CML lleva la capa estándar, para otros programas, y las extensiones de
ChemUSON. Cada una se prueba por separado. Los archivos `cml_openbabel_*` los
escribió Open Babel 3.1.0, que no comparte código con RDKit; los
`cml_chemuson_legacy_*`, el commit `d44e6cf3`, anterior a esta sección.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from PyQt6.QtWidgets import QApplication, QMessageBox  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdDepictor  # noqa: E402

from chemuson.chemio import rdkit_safe, stereo_sync  # noqa: E402
from chemuson.chemio.cml_io import cml_to_molgraph, molgraph_to_cml, read_cml  # noqa: E402
from chemuson.chemio.rdkit_safe import molgraph_to_inchi_isolated  # noqa: E402
from chemuson.core.model import BondStereo, BondStyle, MolGraph  # noqa: E402
from chemuson.gui.canvas import ChemusonCanvas  # noqa: E402
from chemuson.gui.controllers import file_controller as file_module  # noqa: E402
from chemuson.gui.controllers.file_controller import FileController  # noqa: E402
from test_stereo_identity_matrix_round4s4 import (  # noqa: E402
    CASES,
    CRITICAL,
    REFERENCES,
    _assert_identity,
    _canvas,
    _expected,
    _import,
    _reopened,
    _trace,
)

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _standard_only(cml: str) -> str:
    """Lo que otro programa entendería: sin ninguna extensión."""
    return re.sub(r' chemuson:\w+="[^"]*"', "", cml)


def _extensions_only(cml: str) -> str:
    return re.sub(r"<cml:(atomParity|bondStereo)[^>]*>[^<]*</cml:\1>", "", cml)


def _state(graph: MolGraph) -> tuple:
    atoms = [
        (a.element, a.isotope, a.charge, a.explicit_h, a.stereo_cip, a.stereo_axial, a.stereo_helical)
        for a in graph.atoms.values()
    ]
    bonds = [
        (b.a1_id, b.a2_id, b.order, b.is_aromatic, b.style, b.stereo, b.stereo_ez,
         b.stereo_endo_exo, b.ez_from_drawing)
        for b in graph.bonds.values()
    ]
    return atoms, bonds


def _inchi(graph) -> str:
    inchi, error = molgraph_to_inchi_isolated(graph, timeout_s=20.0)
    assert error is None, error
    return inchi


# --- Conservación --------------------------------------------------------------


@pytest.mark.parametrize("name", CASES)
def test_r4s5_each_layer_preserves_the_molecule(name) -> None:
    graph = _import(CASES[name][0])
    cml = molgraph_to_cml(graph)
    for layer in (cml, _extensions_only(cml)):
        restored = read_cml(layer)
        assert _state(restored.graph) == _state(graph)
        assert (restored.legacy, restored.unread_stereo) == (False, 0)
    _assert_identity(cml_to_molgraph(cml), _expected(name), "CML")
    external = read_cml(_standard_only(cml))
    assert external.unread_stereo == 0
    assert _inchi(external.graph) == _expected(name), "sólo la capa estándar"
    assert stereo_sync.contradictions_on_load(external.graph) == []


@pytest.mark.parametrize("name", CRITICAL)
def test_r4s5_five_cycles_through_cml_and_cmsn(name) -> None:
    graph = _import(CASES[name][0])
    first = molgraph_to_cml(graph)
    assert molgraph_to_cml(cml_to_molgraph(first)) == first
    for _cycle in range(5):
        graph = _reopened(_canvas(cml_to_molgraph(molgraph_to_cml(graph)))).model
    _assert_identity(graph, _expected(name), "cinco ciclos CML → CMSN")


@pytest.mark.parametrize("z", [False, True])
def test_r4s5_drawn_geometry_and_its_origin_survive(z) -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=z)
    canvas._set_bond_order_hotkey(bond.id, 2)
    expected = CASES["(Z)-1,2-difluoroeteno" if z else "(E)-1,2-difluoroeteno"][1]
    cml = molgraph_to_cml(canvas.model)
    restored = cml_to_molgraph(cml)
    double = restored.find_bond_between(2, 3)
    assert (double.ez_from_drawing, double.stereo_ez) == (True, None)
    assert _inchi(restored) == expected
    # Otro programa sólo recibe la geometría, no quién la declaró.
    assert _inchi(cml_to_molgraph(_standard_only(cml))) == expected
    bond.ez_from_drawing = False
    plain = molgraph_to_cml(canvas.model)
    assert "bondStereo" not in plain
    assert _inchi(cml_to_molgraph(plain)) == CASES["1,2-difluoroeteno"][1]


def test_r4s5_hand_drawn_wedges_stay_unannotated() -> None:
    graph = _import(CASES["ácido L-láctico"][0])
    for atom in graph.atoms.values():
        atom.stereo_cip = None
    restored = cml_to_molgraph(molgraph_to_cml(graph))
    assert _state(restored) == _state(graph)
    assert _inchi(restored) == _expected("ácido L-láctico")


def test_r4s5_internal_descriptors_and_atom_data_survive() -> None:
    graph = MolGraph()
    first = graph.add_atom("Fe", 0.0, 0.0, charge=2, oxidation_state=2, stereo_axial="Ra",
                           stereo_helical="P", stereo_si_re="re", explicit_h=1, group_h_cap=2, mapping=7)
    second = graph.add_atom("N", 40.0, 0.0, isotope=15)
    graph.add_bond(first.id, second.id, stereo_axial="Sa", stereo_endo_exo="endo", stereo_helical="M")
    restored = cml_to_molgraph(molgraph_to_cml(graph))
    atom, bond = restored.atoms[1], restored.bonds[1]
    assert (atom.oxidation_state, atom.stereo_axial, atom.stereo_helical, atom.stereo_si_re) == (2, "Ra", "P", "re")
    assert (atom.explicit_h, atom.group_h_cap, atom.mapping, atom.charge) == (1, 2, 7, 2)
    assert (bond.stereo_axial, bond.stereo_endo_exo, bond.stereo_helical) == ("Sa", "endo", "M")


# --- Otros programas -------------------------------------------------------------


@pytest.mark.parametrize("fixture, name", [
    ("lactico", "ácido L-láctico"), ("fumarico", "ácido fumárico"),
    ("maleico", "ácido maleico"), ("artemisinina", "artemisinina"),
])
def test_r4s5_reads_open_babel_files_without_coordinates(fixture, name) -> None:
    document = read_cml((FIXTURES / f"cml_openbabel_{fixture}.cml").read_text(encoding="utf-8"))
    assert document.unread_stereo == 0
    assert len({(atom.x, atom.y) for atom in document.graph.atoms.values()}) == len(document.graph.atoms)
    _assert_identity(document.graph, CASES[name][1], "Open Babel")
    assert stereo_sync.contradictions_on_load(document.graph) == []
    assert not document.undeclared_double_bonds


def test_r4s5_a_missing_geometry_is_drawn_as_unspecified() -> None:
    text = (FIXTURES / "cml_openbabel_fumarico.cml").read_text(encoding="utf-8")
    graph = read_cml(re.sub(r"<bondStereo.*?</bondStereo>", "", text)).graph
    double = graph.find_bond_between(1, 2)
    assert (double.style, double.stereo, double.stereo_ez) == (BondStyle.WAVY, BondStereo.EITHER, None)
    assert _inchi(graph) == _expected("ácido fumárico").rsplit("/b", 1)[0]


@pytest.mark.parametrize("name", REFERENCES)
def test_r4s5_reads_rdkit_files(name) -> None:
    """RDKit escribe `order="D"`, cuñas como atributo e Y hacia arriba; no E/Z.

    Su `atomParity` tiene el signo contrario al de la norma y sus cuñas pueden
    empezar en el átomo que no es el centro. El archivo se contradice: se
    pregunta por cada centro en lugar de elegir. Donde no hay cuña con que
    contrastar, el centro queda sin especificar y se cuenta como no leído.
    """
    molecule = Chem.MolFromSmiles(REFERENCES[name][0])
    rdDepictor.Compute2DCoords(molecule)
    document = read_cml(Chem.MolToCMLBlock(molecule))
    graph = document.graph
    centers = {atom.id for atom in graph.atoms.values() if atom.stereo_cip}
    expected = Chem.Mol(molecule)
    for bond in expected.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
    expected.RemoveAllConformers()
    found = stereo_sync.contradictions_on_load(graph)
    assert {entry["id"] for entry in found} == centers
    total = len(Chem.FindMolChiralCenters(molecule, useLegacyImplementation=False))
    assert len(centers) + document.unread_stereo == total
    if not document.unread_stereo:
        for atom in graph.atoms.values():
            atom.stereo_cip = None
        assert _inchi(graph) == Chem.MolToInchi(expected)


def test_r4s5_wedges_alone_define_a_center_and_keep_orientation() -> None:
    cml = _standard_only(molgraph_to_cml(_import(CASES["ácido L-láctico"][0])))
    cml = re.sub(r"<cml:atomParity[^>]*>[^<]*</cml:atomParity>", "", cml)
    assert _inchi(cml_to_molgraph(cml)) == _expected("ácido L-láctico")


def _determinant(points) -> float:
    (a, b, c, d) = points
    u, v, w = ([p[k] - a[k] for k in range(3)] for p in (b, c, d))
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


@pytest.mark.parametrize("name", ["ácido L-láctico", "L-mentol", "morfina", "ácido meso-tartárico"])
def test_r4s5_parity_is_the_chiral_volume_defined_by_the_standard(name) -> None:
    """El signo se comprueba con coordenadas 3D reales, no con otro escritor."""
    from rdkit.Chem import AllChem

    graph = _import(CASES[name][0])
    parities = re.findall(
        r'atomRefs4="a(\d+) a(\d+) a(\d+) a(\d+)">(-?1)</cml:atomParity>', molgraph_to_cml(graph)
    )
    molecule = Chem.AddHs(Chem.MolFromSmiles(CASES[name][0]))
    assert AllChem.EmbedMolecule(molecule, randomSeed=7) == 0
    points = molecule.GetConformer().GetPositions()
    # `_import` conserva el orden de átomos del SMILES.
    assert [a.element for a in graph.atoms.values()] == [
        a.GetSymbol() for a in molecule.GetAtoms() if a.GetAtomicNum() > 1]
    assert parities
    for *references, sign in parities:
        volume = _determinant([points[int(item) - 1] for item in references])
        assert (volume > 0) == (int(sign) > 0)


# --- Discrepancias e información incompleta ---------------------------------------


def _flip_parity(cml: str) -> str:
    return re.sub(r">(-?)1</cml:atomParity>", lambda m: f">{'' if m[1] else '-'}1</cml:atomParity>", cml)


def test_r4s5_layers_that_disagree_become_a_contradiction() -> None:
    graph = _import(CASES["R/S y E"][0])
    cml = molgraph_to_cml(graph)
    tetrahedral = stereo_sync.contradictions_on_load(cml_to_molgraph(_flip_parity(cml)))
    assert [(e["kind"], e["saved"], e["drawn"]) for e in tetrahedral] == [("cip", "R", "S")]
    double = cml.replace(">T</cml:bondStereo>", ">C</cml:bondStereo>")
    assert [(e["kind"], e["saved"], e["drawn"])
            for e in stereo_sync.contradictions_on_load(cml_to_molgraph(double))] == [("ez", "Z", "E")]
    extension = cml.replace('chemuson:stereoEz="E"', 'chemuson:stereoEz="Z"')
    assert [(e["kind"], e["saved"], e["drawn"])
            for e in stereo_sync.contradictions_on_load(cml_to_molgraph(extension))] == [("ez", "Z", "E")]


def test_r4s5_disagreement_on_a_center_without_wedge_is_not_lost() -> None:
    graph = _import(CASES["ácido L-láctico"][0])
    for bond in graph.bonds.values():
        bond.style, bond.stereo = BondStyle.PLAIN, BondStereo.NONE
    restored = cml_to_molgraph(_flip_parity(molgraph_to_cml(graph)))
    assert [(e["saved"], e["drawn"]) for e in stereo_sync.contradictions_on_load(restored)] == [("S", "R")]


def test_r4s5_a_drawn_bond_that_disagrees_is_not_silently_accepted() -> None:
    canvas = ChemusonCanvas()
    bond = _trace(canvas, z=False)
    canvas._set_bond_order_hotkey(bond.id, 2)
    cml = molgraph_to_cml(canvas.model).replace(">T</cml:bondStereo>", ">C</cml:bondStereo>")
    found = stereo_sync.contradictions_on_load(cml_to_molgraph(cml))
    assert [(e["saved"], e["drawn"]) for e in found] == [("Z", "E")]


@pytest.mark.parametrize("change, unread", [
    (lambda text: text.replace('atomRefs4="a1 a3 a4 a2"', 'atomRefs4="a1 a3 a4"'), 1),
    (lambda text: text.replace('atomRefs4="a1 a3 a4 a2"', 'atomRefs4="a1 a3 a4 a7"'), 1),
    (lambda text: re.sub(r">-?1</cml:atomParity>", ">0</cml:atomParity>", text), 1),
    (lambda text: text.replace('atomRefs4="a4 a5 a6 a7"', 'atomRefs4="a1 a5 a6 a7"'), 1),
    (lambda text: text.replace(">T</cml:bondStereo>", ">other</cml:bondStereo>"), 1),
])
def test_r4s5_incomplete_standard_stereo_is_counted_not_guessed(change, unread) -> None:
    cml = _standard_only(molgraph_to_cml(_import(CASES["R/S y E"][0])))
    cml = cml.replace("<cml:bondStereo>H</cml:bondStereo>", "").replace(
        "<cml:bondStereo>W</cml:bondStereo>", "")
    changed = change(cml)
    assert changed != cml
    document = read_cml(changed)
    assert document.unread_stereo == unread
    centers = [atom.stereo_cip for atom in document.graph.atoms.values() if atom.stereo_cip]
    double = [bond.stereo_ez for bond in document.graph.bonds.values() if bond.stereo_ez]
    assert len(centers) + len(double) == 1


def test_r4s5_without_rdkit_only_the_extensions_travel(monkeypatch) -> None:
    graph = _import(CASES["R/S y E"][0])
    complete = molgraph_to_cml(graph)
    monkeypatch.setattr(rdkit_safe, "cml_stereo", lambda *_a, **_k: {"ok": False, "error": "timeout"})
    partial = molgraph_to_cml(graph)
    assert "atomParity" not in partial and "atomRefs4" not in partial
    assert _state(cml_to_molgraph(partial)) == _state(graph)
    # Al leer, lo que no se pudo interpretar se declara.
    assert read_cml(_standard_only(complete)).unread_stereo == 2


# --- Archivos anteriores ----------------------------------------------------------


def test_r4s5_old_chemuson_files_keep_orientation_and_gain_nothing() -> None:
    text = (FIXTURES / "cml_chemuson_legacy_fumarico.cml").read_text(encoding="utf-8")
    document = read_cml(text)
    assert document.legacy and document.undeclared_double_bonds
    first = re.search(r'id="a1"[^>]*y2="([^"]+)"', text)[1]
    assert document.graph.atoms[1].y == float(first)
    assert all(b.stereo_ez is None and not b.ez_from_drawing for b in document.graph.bonds.values())
    assert _inchi(document.graph) == _expected("ácido fumárico").rsplit("/b", 1)[0]


def _load(path, monkeypatch, answers=()):
    """Abre `path` y devuelve (lienzo, revisiones, contradicciones, avisos)."""
    asked = {"reviews": [], "contradictions": [], "warnings": []}
    pending = list(answers)

    def reviews(_parent, _canvas, items):
        asked["reviews"].extend(items)
        return [pending.pop(0) if pending else None for _item in items]

    def contradictions(_parent, _canvas, items):
        asked["contradictions"].append(items)
        return pending.pop(0) if pending else "defer"

    monkeypatch.setattr(file_module, "present_stereo_convention_reviews", reviews)
    monkeypatch.setattr(file_module, "present_stereo_contradictions", contradictions)
    monkeypatch.setattr(QMessageBox, "warning", staticmethod(lambda *a: asked["warnings"].append(a[2])))
    canvas = ChemusonCanvas()
    FileController().load_file_into_canvas(str(path), canvas)
    return canvas, asked


def test_r4s5_opening_old_wedges_asks_for_their_origin(monkeypatch) -> None:
    canvas, asked = _load(FIXTURES / "cml_chemuson_legacy_lactico.cml", monkeypatch)
    assert len(asked["reviews"]) == 1 and len(canvas.stereo_pending_reviews) == 1


def test_r4s5_opening_a_current_file_asks_nothing(tmp_path, monkeypatch) -> None:
    path = tmp_path / "actual.cml"
    path.write_text(molgraph_to_cml(_import(CASES["R/S y E"][0])), encoding="utf-8")
    canvas, asked = _load(path, monkeypatch)
    assert asked == {"reviews": [], "contradictions": [], "warnings": []}
    _assert_identity(canvas.model, _expected("R/S y E"), "abierto")


def test_r4s5_opening_a_contradictory_file_uses_the_usual_question(tmp_path, monkeypatch) -> None:
    path = tmp_path / "contradictorio.cml"
    path.write_text(_flip_parity(molgraph_to_cml(_import(CASES["ácido L-láctico"][0]))), encoding="utf-8")
    canvas, asked = _load(path, monkeypatch)
    assert len(asked["contradictions"]) == 1 and len(canvas.stereo_pending_contradictions) == 1
    assert canvas.stereo_pending_contradictions[0]["saved"] == "R"
    canvas, asked = _load(path, monkeypatch, ["recalculate"])
    assert canvas.stereo_pending_contradictions == []
    _assert_identity(canvas.model, _expected("ácido L-láctico"), "recalculado")


def test_r4s5_opening_unreadable_stereo_says_so(tmp_path, monkeypatch) -> None:
    path = tmp_path / "incompleto.cml"
    text = (FIXTURES / "cml_openbabel_fumarico.cml").read_text(encoding="utf-8")
    path.write_text(text.replace('atomRefs4="a6 a1 a2 a3"', 'atomRefs4="a6 a1"'), encoding="utf-8")
    _canvas_, asked = _load(path, monkeypatch)
    assert len(asked["warnings"]) == 1


def test_r4s5_copy_as_cml_recovers_the_structure() -> None:
    from types import SimpleNamespace

    canvas = _canvas(_import(CASES["R/S y E"][0]))
    FileController().copy_as(
        SimpleNamespace(parent=None, canvas=canvas, show_status=lambda _text: None), "cml"
    )
    _assert_identity(cml_to_molgraph(QApplication.clipboard().text()), _expected("R/S y E"), "copiado")


# --- Varias paridades para el mismo centro (R0.4) -----------------------------------


def _parity(cml: str) -> tuple[list[str], int]:
    references, sign = re.search(r'<cml:atomParity atomRefs4="([^"]+)">(-?1)<', cml).groups()
    return references.split(), int(sign)


def _with_parities(cml: str, *declarations) -> str:
    """Sustituye la única paridad de `cml` por las indicadas."""
    text = "".join(
        f'<cml:atomParity atomRefs4="{" ".join(references)}">{sign}</cml:atomParity>'
        for references, sign in declarations
    )
    changed, count = re.subn(r"<cml:atomParity[^>]*>[^<]*</cml:atomParity>", text, cml)
    assert count == 1
    return changed


def _without_wedges(cml: str) -> str:
    return re.sub(r"<cml:bondStereo>[WH]</cml:bondStereo>", "", _standard_only(cml))


def _even(references: list[str]) -> list[str]:
    a, b, c, d = references
    return [b, c, a, d]


def _odd(references: list[str]) -> list[str]:
    a, b, c, d = references
    return [b, a, c, d]


@pytest.mark.parametrize("case", [
    "idénticas", "permutación par, mismo signo", "permutación impar, signo opuesto", "tres equivalentes",
])
def test_r4s5_equivalent_parities_are_one_declaration(case) -> None:
    cml = _without_wedges(molgraph_to_cml(_import(CASES["ácido L-láctico"][0])))
    references, sign = _parity(cml)
    extra = {
        "idénticas": [(references, sign)],
        "permutación par, mismo signo": [(_even(references), sign)],
        "permutación impar, signo opuesto": [(_odd(references), -sign)],
        "tres equivalentes": [(_odd(references), -sign), (_even(references), sign)],
    }[case]
    document = read_cml(_with_parities(cml, (references, sign), *extra))
    assert document.unread_stereo == 0
    assert stereo_sync.contradictions_on_load(document.graph) == []
    _assert_identity(document.graph, _expected("ácido L-láctico"), case)


def _conflicts(cml: str) -> dict[str, str]:
    references, sign = _parity(cml)
    first = (references, sign)
    pairs = {
        "signos opuestos": (first, (references, -sign)),
        "signos opuestos, orden inverso": ((references, -sign), first),
        "permutación par, signo opuesto": (first, (_even(references), -sign)),
        # Mismo signo y, aun así, incompatibles.
        "permutación impar, mismo signo": (first, (_odd(references), sign)),
        "dos contra una": (first, (_even(references), sign), (_odd(references), sign)),
    }
    return {name: _with_parities(cml, *pair) for name, pair in pairs.items()}


CONFLICTS = list(_conflicts('<cml:atomParity atomRefs4="a1 a2 a3 a4">1</cml:atomParity>'))


@pytest.mark.parametrize("case", CONFLICTS)
def test_r4s5_incompatible_parities_never_choose_an_isomer(case) -> None:
    cml = _without_wedges(molgraph_to_cml(_import(CASES["R/S y E"][0])))
    document = read_cml(_conflicts(cml)[case])
    assert document.unread_stereo == (3 if case == "dos contra una" else 2)
    assert [atom.stereo_cip for atom in document.graph.atoms.values() if atom.stereo_cip] == []
    assert all(bond.style not in {BondStyle.WEDGE, BondStyle.HASHED}
               for bond in document.graph.bonds.values())
    # El resto de la molécula conserva su configuración.
    assert [bond.stereo_ez for bond in document.graph.bonds.values() if bond.stereo_ez] == ["E"]
    assert "/m" not in _inchi(document.graph) and "/b" in _inchi(document.graph)


@pytest.mark.parametrize("layer", ["estándar", "completo"])
@pytest.mark.parametrize("case", CONFLICTS)
def test_r4s5_incompatible_parities_on_a_wedge_are_asked(case, layer, tmp_path, monkeypatch) -> None:
    cml = molgraph_to_cml(_import(CASES["ácido L-láctico"][0]))
    cml = _standard_only(cml) if layer == "estándar" else cml
    path = tmp_path / "paridades.cml"
    path.write_text(_conflicts(cml)[case], encoding="utf-8")
    canvas, asked = _load(path, monkeypatch)
    assert len(asked["contradictions"]) == 1 and asked["warnings"] == []
    assert [(e["saved"], e["drawn"]) for e in canvas.stereo_pending_contradictions] == [("R", "S")]
    canvas, _asked = _load(path, monkeypatch, ["recalculate"])
    assert canvas.stereo_pending_contradictions == []
    _assert_identity(canvas.model, _expected("ácido L-láctico"), case)


def test_r4s5_incompatible_parities_override_the_extension_without_drawing(tmp_path, monkeypatch) -> None:
    graph = _import(CASES["ácido L-láctico"][0])
    for bond in graph.bonds.values():
        bond.style, bond.stereo = BondStyle.PLAIN, BondStereo.NONE
    cml = molgraph_to_cml(graph)
    assert 'stereoCip="S"' in cml
    path = tmp_path / "extension.cml"
    path.write_text(_conflicts(cml)["signos opuestos"], encoding="utf-8")
    canvas, asked = _load(path, monkeypatch)
    assert len(asked["warnings"]) == 1 and "contradictorias" in asked["warnings"][0]
    assert not any(atom.stereo_cip for atom in canvas.model.atoms.values())


@pytest.mark.parametrize("broken", ["incompletas", "átomo inexistente", "átomo repetido"])
@pytest.mark.parametrize("position", ["antes", "después"])
def test_r4s5_an_unusable_parity_does_not_hide_the_valid_one(broken, position) -> None:
    cml = _without_wedges(molgraph_to_cml(_import(CASES["ácido L-láctico"][0])))
    references, sign = _parity(cml)
    wrong = {
        "incompletas": references[:3],
        "átomo inexistente": [*references[:3], "a99"],
        "átomo repetido": [*references[:3], references[0]],
    }[broken]
    declarations = [(references, sign), (wrong, -sign)]
    document = read_cml(_with_parities(cml, *declarations[:: -1 if position == "antes" else 1]))
    assert document.unread_stereo == 1
    _assert_identity(document.graph, _expected("ácido L-láctico"), broken)


def test_r4s5_one_conflicting_center_leaves_the_others_alone() -> None:
    cml = _without_wedges(molgraph_to_cml(_import(CASES["L-mentol"][0])))
    parities = list(re.finditer(r'<cml:atomParity atomRefs4="([^"]+)">(-?1)</cml:atomParity>', cml))
    assert len(parities) == 3
    first = parities[0]
    opposite = f'<cml:atomParity atomRefs4="{first[1]}">{-int(first[2])}</cml:atomParity>'
    original = read_cml(cml).graph
    document = read_cml(cml[: first.end()] + opposite + cml[first.end():])
    before = {a.id: a.stereo_cip for a in original.atoms.values() if a.stereo_cip}
    after = {a.id: a.stereo_cip for a in document.graph.atoms.values() if a.stereo_cip}
    assert document.unread_stereo == 2 and len(before) == 3 and len(after) == 2
    assert _inchi(document.graph) != _inchi(original)
    # Los dos centros restantes mantienen su orientación en el espacio.
    assert after.items() <= before.items()
