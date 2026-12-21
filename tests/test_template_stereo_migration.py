"""Regresiones del Punto 2 (OpenSpec fix-stereo-consistency-followup).

Biblioteca de plantillas de usuario: las guardadas desde el lienzo en beta.4
contienen un MOL con la Y antigua. La migración sólo marca casos inequívocos
para revisión con vista previa; invierte la Y sin tocar cuñas y recalcula el
SMILES sólo cuando el usuario elige «reflejar». Las externas tal cual (Y ya
correcta) y las predefinidas (regeneradas por sync_builtin_templates) no se
tocan.
"""

from __future__ import annotations

import json
from pathlib import Path

from rdkit import Chem

from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.gui import template_stereo_migration as migration
from chemuson.gui.template_library import LIBRARY_VERSION, TemplateLibrary

BETA4_TITLE = "RDKit          2D"


def _beta4_canvas_molblock(smiles: str) -> str:
    """Molblock con la firma del worker beta.4: título «RDKit…2D» desplazado.

    Simula la salida de `molgraph_to_molfile` de 94d13645 (worker con bug de
    strip + `normalize_molblock_header`): coordenadas Y-down escritas tal cual
    y encabezado desplazado.
    """
    from chemuson.chemio.rdkit_io import molgraph_to_molfile

    graph = smiles_to_molgraph(smiles)
    molblock = molgraph_to_molfile(graph)
    lines = molblock.splitlines()
    # La exportación actual invierte Y y escribe encabezado de 3 líneas; se
    # reconstruye la forma beta.4: título RDKit en la línea 0 y coordenadas
    # sin invertir (Y de pantalla).
    body = []
    counts_idx = next(i for i, line in enumerate(lines) if "V2000" in line)
    atom_count = int(lines[counts_idx][:3])
    for line in lines[counts_idx + 1 : counts_idx + 1 + atom_count]:
        y = -float(line[10:20])  # deshace la inversión de Y de la exportación actual
        body.append(line[:10] + f"{y:>10.4f}" + line[20:])
    return "\n".join([BETA4_TITLE, "", lines[counts_idx], *body, *lines[counts_idx + 1 + atom_count :]]) + "\n"


def _library_payload(*templates: dict) -> dict:
    return {
        "version": 1,
        "categories": ["Usuario"],
        "templates": list(templates),
    }


def _template(template_id: str, molblock: str, smiles: str = "", **extra) -> dict:
    return {
        "id": template_id,
        "name": f"Plantilla {template_id}",
        "category": "Usuario",
        "molblock": molblock,
        "smiles": smiles,
        **extra,
    }


def test_beta4_signature_detection() -> None:
    molblock = _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl")
    assert migration.is_beta4_canvas_molblock(molblock)
    external = "pubchem\n  -OEChem-\n  \n" + molblock.splitlines()[2]
    assert not migration.is_beta4_canvas_molblock(external)


def _external_consistent_molblock(smiles: str) -> str:
    """Molblock externo correcto (Y-up) con encabezado no-beta.4."""
    from chemuson.chemio.rdkit_io import molgraph_to_molfile

    molblock = molgraph_to_molfile(smiles_to_molgraph(smiles))
    lines = molblock.splitlines()
    lines[0] = "externa"
    lines[1] = "  -OEChem-"
    return "\n".join(lines) + "\n"


def test_flags_only_beta4_stereo_templates(tmp_path: Path) -> None:
    beta4_stereo = _template(
        "tpl_beta4", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
        smiles="C[C@H](Cl)[C@H](C)Cl",
    )
    external_stereo = _template(
        "tpl_external",
        _external_consistent_molblock("C[C@H](Cl)[C@H](C)Cl"),
        smiles="C[C@H](Cl)[C@H](C)Cl",
    )
    beta4_flat = _template("tpl_flat", _beta4_canvas_molblock("CCCC"))
    data = _library_payload(beta4_stereo, external_stereo, beta4_flat)
    report = migration.flag_legacy_stereo_templates(data)
    assert report["flagged"] == ["tpl_beta4"]
    assert beta4_stereo["stereo_review"] is True
    assert "stereo_review" not in external_stereo
    assert "stereo_review" not in beta4_flat
    assert data["version"] == migration.STEREO_REVIEW_VERSION


def test_migration_is_idempotent_and_bumps_version(tmp_path: Path) -> None:
    payload = _library_payload(
        _template("tpl_a", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
                  smiles="C[C@H](Cl)[C@H](C)Cl")
    )
    path = tmp_path / "template_library.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    original = json.loads(path.read_text())

    library = TemplateLibrary(path)
    data = library.as_dict()
    assert data["version"] == LIBRARY_VERSION == 2
    flagged = library.templates_needing_review()
    assert [t["id"] for t in flagged] == ["tpl_a"]
    backup = tmp_path / "template_library.json.pre-stereo-migration.bak"
    assert backup.exists()
    assert json.loads(backup.read_text()) == original

    # Segunda carga: no se vuelve a marcar ni a respaldar (idempotente).
    library2 = TemplateLibrary(path)
    assert [t["id"] for t in library2.templates_needing_review()] == ["tpl_a"]


def test_builtins_are_not_flagged(tmp_path: Path) -> None:
    # Una biblioteca versión 1 con sólo predefinidas: la sincronización las
    # regenera y la migración no las marca.
    path = tmp_path / "template_library.json"
    payload = _library_payload(
        _template("Benceno", "", smiles=""),  # clave built-in exacta
    )
    payload["templates"][0]["name"] = "Benceno"
    payload["templates"][0]["category"] = "Aromáticos"
    payload["templates"][0]["molblock"] = _beta4_canvas_molblock("c1ccccc1")
    path.write_text(json.dumps(payload), encoding="utf-8")
    library = TemplateLibrary(path)
    assert library.templates_needing_review() == []


def _drawn_cip(molblock: str) -> list:
    from chemuson.chemio import stereo_sync
    from chemuson.chemio.rdkit_io import molfile_to_molgraph

    cip, _ez, error = stereo_sync.derive_drawing_descriptors(
        molfile_to_molgraph(molblock)
    )
    assert not error
    return sorted(cip.values())


def test_flip_inverts_y_without_touching_wedges_and_recalculates_smiles() -> None:
    # Molblock estilo beta.4 (Y antigua): el dibujo derivado es el espejo del
    # SMILES de origen (S,S -> R,R percibido).
    molblock = _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl")
    assert _drawn_cip(molblock) == ["R", "R"]

    flipped = migration.flip_template_molblock_y(molblock)
    assert flipped != molblock
    # Las líneas de enlace (cuñas) son idénticas; sólo cambian las Y atómicas.
    def bond_lines(mb):
        lines = mb.splitlines()
        counts_idx = next(i for i, line in enumerate(lines) if "V2000" in line)
        atom_count = int(lines[counts_idx][:3])
        return lines[counts_idx + 1 + atom_count :]
    assert bond_lines(flipped) == bond_lines(molblock)
    # Tras reflejar, el dibujo recupera la química de origen (S,S).
    assert _drawn_cip(flipped) == ["S", "S"]
    smiles = migration.template_flipped_smiles(flipped)
    smiles_cip = sorted(
        a.GetProp("_CIPCode")
        for a in Chem.MolFromSmiles(smiles).GetAtoms()
        if a.HasProp("_CIPCode")
    )
    assert smiles_cip == ["S", "S"]


def test_flip_template_via_library_and_review_dismiss(tmp_path: Path) -> None:
    payload = _library_payload(
        _template("tpl_flip", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
                  smiles="C[C@H](Cl)[C@H](C)Cl")
    )
    path = tmp_path / "template_library.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    library = TemplateLibrary(path)
    assert library.flip_template_stereo("tpl_flip") is True
    template = library.get_template("tpl_flip")
    assert not template.get("stereo_review")
    assert migration.is_beta4_canvas_molblock(template["molblock"])
    cip = sorted(
        a.GetProp("_CIPCode")
        for a in Chem.MolFromSmiles(template["smiles"]).GetAtoms()
        if a.HasProp("_CIPCode")
    )
    # El molblock beta.4 se percibía como R,R; al reflejar recupera S,S.
    assert cip == ["S", "S"]
    # Un segundo reflejo devuelve el dibujo a la orientación anterior.
    assert library.flip_template_stereo("tpl_flip") is True
    template = library.get_template("tpl_flip")
    cip = sorted(
        a.GetProp("_CIPCode")
        for a in Chem.MolFromSmiles(template["smiles"]).GetAtoms()
        if a.HasProp("_CIPCode")
    )
    assert cip == ["R", "R"]


def test_import_of_old_library_gets_same_treatment(tmp_path: Path) -> None:
    old = tmp_path / "old_library.json"
    old.write_text(
        json.dumps(
            _library_payload(
                _template("tpl_old", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
                          smiles="C[C@H](Cl)[C@H](C)Cl")
            )
        ),
        encoding="utf-8",
    )
    path = tmp_path / "template_library.json"
    library = TemplateLibrary(path)
    added = library.import_from_file(old, merge=True)
    assert added >= 1
    flagged = [t["id"] for t in library.templates_needing_review()]
    assert "tpl_old" in flagged


def test_normalize_preserves_review_flag() -> None:
    from chemuson.gui.template_store import normalize_library_data

    raw = _library_payload(_template("tpl_x", "m", smiles="s", stereo_review=True))
    normalized = normalize_library_data(
        raw,
        library_version=2,
        default_category_user="Usuario",
        normalize_molblock_header_fn=lambda value: value,
    )
    assert normalized["templates"][0].get("stereo_review") is True
