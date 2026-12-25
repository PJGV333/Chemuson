"""Ronda 3: sello de convención sólo para creación actual en plantillas."""

from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path

from chemuson.chemio.rdkit_io import molgraph_to_molfile, smiles_to_molgraph
from chemuson.gui.template_library import TemplateLibrary


FIXTURES = Path(__file__).parent / "fixtures"
REAL_BETA4 = FIXTURES / "template_library_beta4_handdrawn.json"
CURRENT = "chemuson_qt_y_down_v1"


def _external_molblock() -> str:
    molblock = molgraph_to_molfile(smiles_to_molgraph("C[C@H](Cl)[C@H](C)Cl"))
    lines = molblock.splitlines()
    lines[0] = "externa"
    lines[1] = "  -OEChem-"
    return "\n".join(lines) + "\n"


def _handdrawn_entry() -> dict:
    data = json.loads(REAL_BETA4.read_text(encoding="utf-8"))
    return next(t for t in data["templates"] if t["name"] == "Alanina a mano")


def test_only_current_graph_creation_is_sealed_and_inherited_is_reviewed(tmp_path: Path) -> None:
    path = tmp_path / "templates.json"
    library = TemplateLibrary(path)
    created = library.add_template_from_graph(
        "Actual", "Usuario", smiles_to_molgraph("C[C@H](Cl)[C@H](C)Cl")
    )
    assert created.get("stereo_clean") is True
    assert created.get("stereo_convention") == CURRENT

    inherited = library.add_template(
        "Heredada", "Usuario", _handdrawn_entry()["molblock"],
        smiles=_handdrawn_entry()["smiles"],
    )
    assert not inherited.get("stereo_clean")
    reloaded = TemplateLibrary(path)
    assert inherited["id"] in {t["id"] for t in reloaded.templates_needing_review()}


def test_unsealed_external_legacy_template_is_reviewed(tmp_path: Path) -> None:
    path = tmp_path / "templates.json"
    payload = {
        "version": 1,
        "categories": ["Usuario"],
        "templates": [{
            "id": "external-old",
            "name": "Externa antigua",
            "category": "Usuario",
            "molblock": _external_molblock(),
            "smiles": "C[C@H](Cl)[C@H](C)Cl",
        }],
    }
    path.write_text(json.dumps(payload), encoding="utf-8")
    library = TemplateLibrary(path)
    assert "external-old" in {t["id"] for t in library.templates_needing_review()}


def test_first_stereo_migration_backup_is_never_overwritten(tmp_path: Path) -> None:
    path = tmp_path / "templates.json"
    original = REAL_BETA4.read_bytes()
    path.write_bytes(original)
    library = TemplateLibrary(path)
    backup = path.with_name(path.name + ".pre-stereo-migration.bak")
    assert backup.read_bytes() == original

    # Una segunda biblioteca heredada genera otra migración; el backup debe
    # seguir siendo la copia del primer estado, no el archivo intermedio.
    second = deepcopy(json.loads(original))
    for template in second["templates"]:
        if template.get("name") == "Alanina a mano":
            template["id"] = "second-handdrawn"
            template["name"] = "Alanina a mano segunda"
    second_path = tmp_path / "second.json"
    second_path.write_text(json.dumps(second), encoding="utf-8")
    library.import_from_file(second_path, merge=True)
    assert backup.read_bytes() == original


def test_keeping_inherited_review_does_not_create_a_current_seal(tmp_path: Path) -> None:
    path = tmp_path / "templates.json"
    path.write_bytes(REAL_BETA4.read_bytes())
    library = TemplateLibrary(path)
    template = next(t for t in library.templates_needing_review() if t["name"] == "Alanina a mano")
    library.dismiss_stereo_review(template["id"])
    kept = library.get_template(template["id"])
    assert not kept.get("stereo_review")
    assert not kept.get("stereo_clean")
    assert kept.get("stereo_convention") != CURRENT
