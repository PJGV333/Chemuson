"""PyInstaller spec para Chemuson con recolección automática de Qt/RDKit."""

import importlib.util
import os
from pathlib import Path
import sys

from PyInstaller.utils.hooks import collect_all, collect_dynamic_libs

PROJECT_ROOT = Path(SPECPATH).resolve()
sys.path.insert(0, str(PROJECT_ROOT / "packaging" / "pyinstaller"))
from runtime_filter import exclude_host_runtime_binaries  # noqa: E402

STATIC_ICON_DIR = PROJECT_ROOT / "src" / "chemuson" / "gui" / "theme" / "icons"
APP_BRANDING_ICON = (
    PROJECT_ROOT / "src" / "chemuson" / "assets" / "branding" / "chemuson-icon-512.png"
)
WINDOWS_BRANDING_ICON = PROJECT_ROOT / "assets" / "branding" / "chemuson.ico"
STATIC_ICON_FILES = sorted(STATIC_ICON_DIR.glob("i-*.svg"))
if len(STATIC_ICON_FILES) != 69 or any(path.stat().st_size == 0 for path in STATIC_ICON_FILES):
    raise SystemExit(
        f"Expected 69 nonempty ChemUSON static SVG icons in {STATIC_ICON_DIR}; "
        f"found {len(STATIC_ICON_FILES)}."
    )
if not (STATIC_ICON_DIR / "LICENSE.txt").is_file():
    raise SystemExit(f"ChemUSON static icon license is missing: {STATIC_ICON_DIR}")
if not APP_BRANDING_ICON.is_file() or APP_BRANDING_ICON.stat().st_size == 0:
    raise SystemExit(f"ChemUSON project logo resource is missing: {APP_BRANDING_ICON}")
if not WINDOWS_BRANDING_ICON.is_file() or WINDOWS_BRANDING_ICON.stat().st_size == 0:
    raise SystemExit(f"ChemUSON Windows icon resource is missing: {WINDOWS_BRANDING_ICON}")

datas_c, binaries_c, hidden_c = collect_all("chemuson")
# These entries are enumerated explicitly below, even when collect_all can see
# an installed/editable copy of the source package.
datas_c = [
    (source, destination)
    for source, destination in datas_c
    if not destination.replace(chr(92), "/").startswith(
        (
            "chemuson/gui/theme/icons/",
            "chemuson/chemname/templates/",
            "chemuson/assets/branding/",
        )
    )
]
datas_icons = [
    (str(path), "chemuson/gui/theme/icons") for path in STATIC_ICON_FILES
]
datas_icons.append((str(STATIC_ICON_DIR / "LICENSE.txt"), "chemuson/gui/theme/icons"))
datas_branding = [(str(APP_BRANDING_ICON), "chemuson/assets/branding")]
CHEMNAME_TEMPLATE_DIR = PROJECT_ROOT / "src" / "chemuson" / "chemname" / "templates"
EXPECTED_CHEMNAME_TEMPLATES = {
    "fused/pyrene_cas.mol",
    "fused/pyrene_iupac2004.mol",
    "simple/benzene.mol",
    "special/alpha_d_glucopyranose.mol",
    "special/androstane_core.mol",
    "special/beta_d_fructofuranose.mol",
    "special/beta_d_glucopyranose.mol",
    "special/cholestane_core.mol",
    "special/d_ribose.mol",
}
CHEMNAME_TEMPLATE_FILES = sorted(CHEMNAME_TEMPLATE_DIR.glob("*/*.mol"))
CHEMNAME_TEMPLATE_INVENTORY = {
    path.relative_to(CHEMNAME_TEMPLATE_DIR).as_posix() for path in CHEMNAME_TEMPLATE_FILES
}
if CHEMNAME_TEMPLATE_INVENTORY != EXPECTED_CHEMNAME_TEMPLATES or any(
    path.stat().st_size == 0 for path in CHEMNAME_TEMPLATE_FILES
):
    raise SystemExit(
        "ChemName template inventory is incomplete or unexpected: "
        f"{sorted(CHEMNAME_TEMPLATE_INVENTORY)}"
    )
datas_chemname_templates = [
    (str(path), f"chemuson/chemname/templates/{path.parent.name}")
    for path in CHEMNAME_TEMPLATE_FILES
]
datas_qt, binaries_qt, hidden_qt = collect_all("PyQt6")
binaries_rdkit = collect_dynamic_libs("rdkit")

datas = datas_c + datas_chemname_templates + datas_icons + datas_branding + datas_qt
binaries = binaries_c + binaries_qt + binaries_rdkit
hiddenimports = sorted(
    set(
        hidden_c
        + hidden_qt
        + [
            "PyQt6.QtSvg",
            "PyQt6.QtPrintSupport",
            "chemuson.chemio._rdkit_worker",
            "chemuson.chemio.rdkit_packaged_smoke",
            "chemuson.chemname.packaged_smoke",
            "chemuson.gui.packaged_graphics_smoke",
            "chemuson.geometry3d.flow_smoke",
            "rdkit",
            "rdkit.Chem.AllChem",
            "rdkit.Chem.rdchem",
            "rdkit.Chem.rdDistGeom",
            "rdkit.Chem.rdMolDescriptors",
            "rdkit.Chem.rdForceFieldHelpers",
        ]
    )
)

# La extensión Rust es opcional: sin ella se usa el backend Python. Un paquete que
# deba llevarla se construye con CHEMUSON_REQUIRE_NATIVE=1.
if importlib.util.find_spec("chemuson_native") is not None:
    hiddenimports.append("chemuson_native")
elif os.environ.get("CHEMUSON_REQUIRE_NATIVE") == "1":
    raise SystemExit("CHEMUSON_REQUIRE_NATIVE=1, but chemuson_native is not installed.")

entry_script = str(Path("src") / "chemuson" / "__main__.py")

a = Analysis(
    [entry_script],
    pathex=["src"],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    runtime_hooks=["packaging/pyinstaller/rthook_qt.py"],
    # RDKit's wheel declares Pillow transitively; ChemUSON does not use PIL.
    excludes=["PIL"],
    noarchive=False,
)
# Mesa, Fontconfig, and FreeType are host integrations. Keeping these runtime
# ABIs bundled can shadow newer system versions required by the active driver
# or host font configuration. Filter after Analysis, which recursively adds
# transitive dependencies to the binary TOC.
EXCLUDED_HOST_RUNTIME_BINARIES = exclude_host_runtime_binaries(a.binaries)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="Chemuson",
    console=False,
    debug=False,
    strip=False,
    upx=False,
    disable_windowed_traceback=False,
    icon=str(WINDOWS_BRANDING_ICON) if sys.platform == "win32" else None,
)
