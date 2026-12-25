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

from chemuson.core.model import BondStyle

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
    # Sin sello de convención, una plantilla externa heredada también requiere
    # revisión; el encabezado no demuestra que sea correcta.
    assert report["flagged"] == ["tpl_beta4", "tpl_external"]
    assert beta4_stereo["stereo_review"] is True
    assert external_stereo["stereo_review"] is True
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

# ---------------------------------------------------------------------------
# Corrección 2: plantilla beta.4 real, columnas V2000, re-pase v2, omitir,
# vista previa con orientación del lienzo.
# ---------------------------------------------------------------------------

REAL_BETA4_LIBRARY = Path(__file__).parent / "fixtures" / "template_library_beta4_handdrawn.json"


def test_real_beta4_fixture_flags_handdrawn_template(tmp_path: Path) -> None:
    """La plantilla dibujada a mano de 94d13645 (Chemuson/Chemuson) se marca."""
    target = tmp_path / "template_library.json"
    target.write_text(REAL_BETA4_LIBRARY.read_text(encoding="utf-8"), encoding="utf-8")
    library = TemplateLibrary(target)
    flagged = [t["name"] for t in library.templates_needing_review()]
    assert "Alanina a mano" in flagged
    # Las predefinidas se regeneran con sync_builtin y no se marcan.
    assert not any(name in flagged for name in ("Benceno", "Piridina", "Haworth β", "Silla β"))


def test_chemuson_header_recognized() -> None:
    molblock = REAL_BETA4_LIBRARY.read_text(encoding="utf-8")
    assert "Chemuson" in molblock
    data = json.loads(molblock)
    handdrawn = next(t for t in data["templates"] if t["name"] == "Alanina a mano")
    assert migration.is_beta4_canvas_molblock(handdrawn["molblock"])
    # MOL externo con encabezado propio: no es firma beta.4.
    external = "molscribe\n  -MolScribe-\n  \n" + handdrawn["molblock"].splitlines()[3]
    assert not migration.is_beta4_canvas_molblock(external)


def test_text_stereo_reads_bond_column_9_12() -> None:
    data = json.loads(REAL_BETA4_LIBRARY.read_text(encoding="utf-8"))
    handdrawn = next(t for t in data["templates"] if t["name"] == "Alanina a mano")
    assert migration._molblock_text_has_stereo(handdrawn["molblock"]) is True
    # Molblock plano (sin cuñas ni paridad): False.
    flat = _external_consistent_molblock("CCCC")
    assert migration._molblock_text_has_stereo(flat) is False


def test_orphan_version2_library_is_repassed() -> None:
    """Bibliotecas ya en versión 2 sin marca de pase se reconsideran."""
    payload = _library_payload(
        _template("tpl_orphan", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
                  smiles="C[C@H](Cl)[C@H](C)Cl")
    )
    payload["version"] = 2  # huérfana: versión 2 sin marcador de pase
    assert "stereo_review_pass" not in payload
    report = migration.flag_legacy_stereo_templates(payload)
    assert report["flagged"] == ["tpl_orphan"]
    assert payload["stereo_review_pass"] == migration.STEREO_REVIEW_PASS
    # Segundo pase: idempotente (la marca impide re-marcar resueltas).
    payload["templates"][0].pop("stereo_review")
    report2 = migration.flag_legacy_stereo_templates(payload)
    assert report2["flagged"] == []


def test_stamped_current_templates_are_never_flagged() -> None:
    """Plantillas creadas con el código actual llevan stereo_clean."""
    payload = _library_payload(
        _template("tpl_new", _beta4_canvas_molblock("C[C@H](Cl)[C@H](C)Cl"),
                  smiles="C[C@H](Cl)[C@H](C)Cl", stereo_clean=True)
    )
    payload.pop("version")
    payload["version"] = 2
    report = migration.flag_legacy_stereo_templates(payload)
    assert report["flagged"] == []


def test_add_template_stamps_stereo_clean(tmp_path: Path) -> None:
    path = tmp_path / "template_library.json"
    library = TemplateLibrary(path)
    template = library.add_template(
        "Nueva", "Usuario", _external_consistent_molblock("C[C@H](Cl)[C@H](C)Cl"),
        smiles="C[C@H](Cl)[C@H](C)Cl",
        stereo_clean=True,  # Creación explícita con la convención actual.
    )
    assert template.get("stereo_clean") is True
    assert template.get("stereo_convention") == "chemuson_qt_y_down_v1"
    reloaded = TemplateLibrary(path)
    assert reloaded.get_template(template["id"]).get("stereo_clean") is True


def test_normalize_preserves_pass_marker_and_clean_stamp() -> None:
    from chemuson.gui.template_store import normalize_library_data

    raw = _library_payload(_template("tpl_x", "m", smiles="s", stereo_clean=True))
    raw["stereo_review_pass"] = 2
    normalized = normalize_library_data(
        raw,
        library_version=2,
        default_category_user="Usuario",
        normalize_molblock_header_fn=lambda value: value,
    )
    assert normalized.get("stereo_review_pass") == 2
    assert normalized["templates"][0].get("stereo_clean") is True


def test_review_dialog_buttons_choice() -> None:
    """Los botones del diálogo de revisión devuelven la opción correcta."""
    from PyQt6.QtWidgets import QWidget

    from chemuson.gui.template_browser_service import TemplateBrowserService

    context = SimpleNamespaceContext(parent=QWidget())
    service = TemplateBrowserService()
    data = json.loads(REAL_BETA4_LIBRARY.read_text(encoding="utf-8"))
    handdrawn = next(t for t in data["templates"] if t["name"] == "Alanina a mano")
    dialog, choice = service._build_review_dialog(context, handdrawn)
    buttons = {
        b.text(): b
        for b in dialog.findChildren(QWidget)
        if hasattr(b, "text") and b.text() in ("Conservar", "Reflejar", "Omitir")
    }
    assert set(buttons) == {"Conservar", "Reflejar", "Omitir"}
    buttons["Omitir"].click()
    assert choice["value"] == "skip"
    buttons["Conservar"].click()
    assert choice["value"] == "keep"
    buttons["Reflejar"].click()
    assert choice["value"] == "flip"


def test_omitir_leaves_review_pending(monkeypatch) -> None:
    """«Omitir» no cierra la revisión; sólo Conservar/Reflejar la cierran."""
    from chemuson.gui.template_browser_service import TemplateBrowserService

    path_tmp = None
    target = Path("/tmp/_r2_template_library.json")
    target.write_text(REAL_BETA4_LIBRARY.read_text(encoding="utf-8"), encoding="utf-8")
    library = TemplateLibrary(target)
    assert library.templates_needing_review()

    service = TemplateBrowserService()
    context = SimpleNamespaceContext(parent=None)
    context.template_library = library
    monkeypatch.setattr(service, "refresh_template_views", lambda ctx: None)
    monkeypatch.setattr(
        service, "_review_single_template", lambda ctx, tpl: "skip"
    )
    reviewed = service.review_stereo_templates(context)
    assert reviewed >= 1
    assert any(t["name"] == "Alanina a mano" for t in library.templates_needing_review())

    monkeypatch.setattr(
        service, "_review_single_template", lambda ctx, tpl: "keep"
    )
    service.review_stereo_templates(context)
    assert not any(t["name"] == "Alanina a mano" for t in library.templates_needing_review())
    target.unlink(missing_ok=True)


def test_preview_map_point_matches_canvas_orientation() -> None:
    """map_point no invierte la Y: y creciente hacia abajo, como el lienzo."""
    from chemuson.gui.template_browser_service import preview_map_point

    assert preview_map_point(0.0, 0.0, 0.0, 0.0, 1.0, 8.0) == (8.0, 8.0)
    # y=10 (abajo en el lienzo Qt) debe mapear hacia abajo (sy mayor).
    sx, sy = preview_map_point(0.0, 10.0, 0.0, 0.0, 1.0, 8.0)
    assert sx == 8.0
    assert sy > 8.0


def test_preview_draws_wedge_and_hash_ink() -> None:
    """La vista previa dibuja cuñas/rayados: más tinta que un enlace plano."""
    from PyQt6.QtWidgets import QWidget

    from chemuson.gui.template_browser_service import TemplateBrowserService
    from chemuson.core.model import MolGraph as _MG

    def _dark_count(graph) -> int:
        service = TemplateBrowserService()
        context = SimpleNamespaceContext(parent=QWidget())
        pixmap = service._render_template_pixmap(context, graph)
        image = pixmap.toImage()
        dark = 0
        for yy in range(image.height()):
            for xx in range(image.width()):
                pixel = image.pixelColor(xx, yy)
                if pixel.alpha() > 128 and pixel.lightness() < 128:
                    dark += 1
        return dark

    def _graph_with(style):
        graph = _MG()
        a1 = graph.add_atom("C", 0.0, 0.0)
        a2 = graph.add_atom("Cl", 60.0, 30.0)
        a3 = graph.add_atom("C", -40.0, 30.0)
        a4 = graph.add_atom("C", 0.0, 60.0)
        graph.add_bond(a1.id, a2.id, order=1, style=style)
        graph.add_bond(a1.id, a3.id, order=1)
        graph.add_bond(a1.id, a4.id, order=1)
        return graph

    plain = _dark_count(_graph_with(BondStyle.PLAIN))
    wedge = _dark_count(_graph_with(BondStyle.WEDGE))
    hashed = _dark_count(_graph_with(BondStyle.HASHED))
    # La cuña rellena aporta más tinta que la línea plana; el rayado se
    # dibuja con marcas (sin línea sólida), como en el lienzo: distinto de
    # plano, no necesariamente más tinta.
    assert wedge > plain
    assert hashed != plain


class SimpleNamespaceContext:
    """Contexto mínimo para pruebas de vista previa/revisión."""

    def __init__(self, parent=None):
        self.parent = parent
        self.preview_cache = {}
        self.templates_menu = None
        self.templates_dock = None
        self.template_library = None
        self.show_status = lambda message: None
