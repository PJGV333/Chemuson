"""Source-side ChemName package and GUI-path regression coverage."""

from __future__ import annotations

import re
import shutil
import sys
from contextlib import contextmanager
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from chemuson.chemname.packaged_smoke import (
    EXPECTED_MOLECULE_NAMES,
    EXPECTED_TEMPLATE_NAMES,
    run_smoke,
)
from tools.chemname_acceptance import DEFAULT_CASES_PATH, load_cases

ROOT = Path(__file__).resolve().parents[1]


def test_source_smoke_names_all_templates_and_representative_molecules() -> None:
    report = run_smoke(require_frozen=False)

    assert report["ok"] is True, report["failures"]
    assert len(report["template_resources"]) == 9
    assert {
        item["relative_path"]: item["name"] for item in report["template_resources"]
    } == EXPECTED_TEMPLATE_NAMES
    assert {item["id"]: item["name"] for item in report["molecule_results"]} == EXPECTED_MOLECULE_NAMES
    assert all(item["exists"] and item["size_bytes"] > 0 for item in report["template_resources"])


def test_acceptance_harness_includes_the_frozen_name_regressions() -> None:
    cases = {case["id"]: case for case in load_cases(DEFAULT_CASES_PATH)}
    smoke = run_smoke(require_frozen=False)
    expected_harness_names = {
        "ethanol": "smiles_ethanol",
        "acetamide": "smiles_acetamide",
        "ethane": "smiles_ethane",
        "cyclohexane": "smiles_cyclohexane",
    }

    assert all(case_id in cases for case_id in expected_harness_names.values())
    for smoke_id, harness_id in expected_harness_names.items():
        regex = re.compile(str(cases[harness_id]["expect"]), re.IGNORECASE)
        result = next(item for item in smoke["molecule_results"] if item["id"] == smoke_id)
        assert regex.search(result["name"]), (harness_id, result["name"])


def test_missing_template_is_reported_with_the_original_exception_cause(
    monkeypatch,
) -> None:
    import chemuson.chemname.special as special

    template_cache = dict(special._TEMPLATE_CACHE)
    molblock_cache = dict(special._TEMPLATE_MOLBLOCK_CACHE)

    @contextmanager
    def missing_template(*_parts: str, **_kwargs: str):
        raise FileNotFoundError("frozen template missing")
        yield Path("unused")

    special._TEMPLATE_CACHE.clear()
    special._TEMPLATE_MOLBLOCK_CACHE.clear()
    monkeypatch.setattr(special, "open_resource_path", missing_template)
    try:
        report = run_smoke(require_frozen=False)
    finally:
        special._TEMPLATE_CACHE.update(template_cache)
        special._TEMPLATE_MOLBLOCK_CACHE.update(molblock_cache)

    assert report["ok"] is False
    first_error = next(
        item for item in report["template_resources"] if item["status"] == "error"
    )
    assert first_error["exception_type"] == "ChemNameInternalError"
    assert first_error["cause_type"] == "FileNotFoundError"
    assert "frozen template missing" in first_error["cause"]


def _run_spec(monkeypatch, root: Path) -> dict[str, object]:
    """Ejecuta ``chemuson.spec`` y devuelve lo que entrega a PyInstaller.

    Sólo se sustituye PyInstaller: la recolección de recursos es la del spec.
    ``collect_all`` devuelve además una copia instalada de los recursos, como hace
    con un paquete editable, para comprobar que no se empaquetan dos veces.
    """
    duplicated = [
        (f"/instalado/{folder}/viejo", folder)
        for folder in (
            "chemuson/gui/theme/icons/",
            "chemuson\\chemname\\templates\\special",
            "chemuson/assets/branding/",
        )
    ]

    def collect_all(package: str):
        extra = duplicated if package == "chemuson" else []
        return [(f"/datos/{package}", package), *extra], [], [f"{package}.oculto"]

    hooks = ModuleType("PyInstaller.utils.hooks")
    hooks.collect_all = collect_all
    hooks.collect_dynamic_libs = lambda _package: []
    monkeypatch.setitem(sys.modules, "PyInstaller", ModuleType("PyInstaller"))
    monkeypatch.setitem(sys.modules, "PyInstaller.utils", ModuleType("PyInstaller.utils"))
    monkeypatch.setitem(sys.modules, "PyInstaller.utils.hooks", hooks)
    monkeypatch.setattr(sys, "path", list(sys.path))
    received: dict[str, object] = {}

    def analysis(scripts, **options):
        received.update(options, scripts=scripts)
        return SimpleNamespace(
            binaries=list(options["binaries"]), datas=options["datas"], pure=[], scripts=[]
        )

    names = {
        "SPECPATH": str(root),
        "Analysis": analysis,
        "PYZ": lambda *_a, **_k: None,
        "EXE": lambda *_a, **_k: None,
    }
    spec = ROOT / "chemuson.spec"
    exec(compile(spec.read_text(encoding="utf-8"), str(spec), "exec"), names)
    return received


def _copy_packaging_sources(target: Path) -> Path:
    for relative in (
        "src/chemuson/gui/theme/icons",
        "src/chemuson/assets/branding",
        "src/chemuson/chemname/templates",
        "assets/branding",
        "packaging/pyinstaller",
    ):
        shutil.copytree(ROOT / relative, target / relative)
    return target


def test_pyinstaller_spec_requires_and_collects_all_nine_templates(monkeypatch) -> None:
    received = _run_spec(monkeypatch, ROOT)
    datas = [(Path(source), target.replace("\\", "/")) for source, target in received["datas"]]

    # Las plantillas que comprueba el ejecutable son las que recoge el spec.
    templates = {
        f"{target.removeprefix('chemuson/chemname/')}/{source.name}": source
        for source, target in datas
        if target.startswith("chemuson/chemname/templates/")
    }
    assert set(templates) == set(EXPECTED_TEMPLATE_NAMES)
    assert len(templates) == 9
    assert all(source.stat().st_size > 0 for source in templates.values())

    icons = ROOT / "src/chemuson/gui/theme/icons"
    assert {source for source, target in datas if target == "chemuson/gui/theme/icons"} == {
        *icons.glob("i-*.svg"),
        icons / "LICENSE.txt",
    }
    branding = [source for source, target in datas if target == "chemuson/assets/branding"]
    assert branding == [ROOT / "src/chemuson/assets/branding/chemuson-icon-512.png"]
    assert branding[0].stat().st_size > 0

    # Los datos recogidos por PyInstaller se conservan y ningún recurso se repite.
    assert {(Path("/datos/chemuson"), "chemuson"), (Path("/datos/PyQt6"), "PyQt6")} <= set(datas)
    assert len(datas) == len(set(datas))
    assert not any(str(source).startswith("/instalado/") for source, _target in datas)

    assert {
        "chemuson.chemname.packaged_smoke",
        "chemuson.chemio._rdkit_worker",
        "chemuson.chemio.rdkit_packaged_smoke",
        "chemuson.geometry3d.flow_smoke",
        "chemuson.oculto",
        "PyQt6.oculto",
    } <= set(received["hiddenimports"])
    assert received["excludes"] == ["PIL"]


@pytest.mark.parametrize("damage", ["missing", "empty", "unexpected"])
def test_pyinstaller_spec_refuses_an_incomplete_template_inventory(
    monkeypatch, tmp_path, damage
) -> None:
    root = _copy_packaging_sources(tmp_path)
    template = root / "src/chemuson/chemname/templates/special/d_ribose.mol"
    if damage == "missing":
        template.unlink()
    elif damage == "empty":
        template.write_bytes(b"")
    else:
        shutil.copy(template, template.with_name("sin_registrar.mol"))
    with pytest.raises(SystemExit, match="template inventory"):
        _run_spec(monkeypatch, root)


@pytest.mark.parametrize(
    ("resource", "message"),
    [
        ("src/chemuson/assets/branding/chemuson-icon-512.png", "logo"),
        ("assets/branding/chemuson.ico", "Windows icon"),
        ("src/chemuson/gui/theme/icons/LICENSE.txt", "license"),
    ],
)
def test_pyinstaller_spec_refuses_missing_branding_and_icons(
    monkeypatch, tmp_path, resource, message
) -> None:
    root = _copy_packaging_sources(tmp_path)
    (root / resource).unlink()
    with pytest.raises(SystemExit, match=message):
        _run_spec(monkeypatch, root)


def test_flatpak_manifest_smokes_the_installed_package_data_from_app() -> None:
    root = Path(__file__).resolve().parents[1]
    manifest = (root / "packaging/flatpak/io.github.PJGV333.Chemuson.yml").read_text(
        encoding="utf-8"
    )
    pyproject = (root / "pyproject.toml").read_text(encoding="utf-8")

    assert '"**/*.mol"' in pyproject
    assert "pip3 install --prefix=/app --no-build-isolation --no-deps ." in manifest
    assert "packaged_smoke import run_smoke" in manifest
    assert "expected_package_root='/app'" in manifest

    finish_args = manifest.split("finish-args:", 1)[1].split("cleanup:", 1)[0]
    assert "  - --share=network" in finish_args
    assert "  - --filesystem=home\n" not in finish_args
    assert "  - --filesystem=home/.chemuson:create" in finish_args
    assert "  - --filesystem=home/.config/Chemuson:create" in finish_args
    assert "pillow" not in manifest.lower()
