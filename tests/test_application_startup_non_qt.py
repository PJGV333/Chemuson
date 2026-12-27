"""Caracterización no Qt del entry point y del ciclo de arranque."""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from unittest.mock import ANY

import pytest


ROOT = Path(__file__).resolve().parents[1]
BOOTSTRAP = ROOT / "src" / "chemuson" / "app" / "bootstrap.py"
MAIN_WINDOW = ROOT / "src" / "chemuson" / "gui" / "main_window.py"


def _run_isolated(code: str, *args: str) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT / "src")
    return subprocess.run(
        [sys.executable, "-c", code, *args],
        cwd=ROOT,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize("argument", ["--version", "--help"])
def test_non_graphical_cli_actions_do_not_load_gui(argument: str) -> None:
    result = _run_isolated(
        """
import sys
from chemuson.__main__ import main

sys.argv = ["chemuson", sys.argv[1]]
try:
    main()
except SystemExit as exc:
    if exc.code not in (0, None):
        raise

forbidden = sorted(
    name
    for name in sys.modules
    if name == "PyQt6"
    or name.startswith("PyQt6.")
    or name == "chemuson.app.bootstrap"
    or name == "chemuson.gui"
    or name.startswith("chemuson.gui.")
)
if forbidden:
    raise AssertionError(forbidden)
""",
        argument,
    )

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip()


def test_importing_entry_point_does_not_load_gui() -> None:
    result = _run_isolated(
        """
import sys
import chemuson.__main__

forbidden = sorted(
    name
    for name in sys.modules
    if name == "PyQt6"
    or name.startswith("PyQt6.")
    or name == "chemuson.app.bootstrap"
    or name == "chemuson.gui"
    or name.startswith("chemuson.gui.")
)
if forbidden:
    raise AssertionError(forbidden)
"""
    )

    assert result.returncode == 0, result.stderr


def test_chemname_packaged_smoke_cli_is_not_available_in_source_mode() -> None:
    result = _run_isolated(
        """
import sys
from chemuson.__main__ import main
sys.argv = ["chemuson", "--chemname-packaged-smoke-test", "--chemname-smoke-report", "report.json"]
try:
    main()
except SystemExit as exc:
    if exc.code != 2:
        raise AssertionError(exc.code)
else:
    raise AssertionError("source process accepted the private frozen smoke mode")
if "chemuson.gui" in sys.modules or "chemuson.app.bootstrap" in sys.modules:
    raise AssertionError("private smoke guard loaded the GUI")
"""
    )
    assert result.returncode == 0, result.stderr


def test_frozen_internal_worker_dispatch_uses_json_files_without_gui_or_rdkit(tmp_path: Path) -> None:
    request = tmp_path / "request.json"
    response = tmp_path / "response.json"
    request.write_text("{", encoding="utf-8")
    result = _run_isolated(
        """
import json
import os
import sys
from pathlib import Path
from chemuson.__main__ import main
sys.frozen = True
os.environ["CHEMUSON_INTERNAL_RDKIT_WORKER"] = "1"
sys.argv = ["Chemuson", "--chemuson-internal-rdkit-worker", sys.argv[1], sys.argv[2]]
code = main()
if code != 0:
    raise AssertionError(code)
response = json.loads(Path(sys.argv[3]).read_text(encoding="utf-8"))
if response != {"ok": False, "error": "invalid_json"}:
    raise AssertionError(response)
forbidden = sorted(
    name for name in sys.modules
    if name == "PyQt6" or name.startswith("PyQt6.")
    or name == "chemuson.gui" or name.startswith("chemuson.gui.")
    or name == "rdkit" or name.startswith("rdkit.")
)
if forbidden:
    raise AssertionError(forbidden)
""",
        str(request),
        str(response),
    )
    assert result.returncode == 0, result.stderr


def test_frozen_internal_worker_dispatch_requires_frozen_handshake(tmp_path: Path) -> None:
    response = tmp_path / "response.json"
    result = _run_isolated(
        """
import os
import sys
from chemuson.__main__ import main
os.environ["CHEMUSON_INTERNAL_RDKIT_WORKER"] = "1"
sys.argv = ["chemuson", "--chemuson-internal-rdkit-worker", "missing.json", sys.argv[1]]
if main() != 64:
    raise AssertionError("source process accepted internal frozen mode")
if "chemuson.gui" in sys.modules or "rdkit" in sys.modules:
    raise AssertionError("worker guard imported GUI or RDKit")
""",
        str(response),
    )
    assert result.returncode == 0, result.stderr


def test_default_cli_invocation_delegates_once() -> None:
    result = _run_isolated(
        """
import sys
from types import ModuleType

calls = []
app = ModuleType("chemuson.app")
bootstrap = ModuleType("chemuson.app.bootstrap")
bootstrap.run_app = lambda: calls.append("run_app")
sys.modules["chemuson.app"] = app
sys.modules["chemuson.app.bootstrap"] = bootstrap

from chemuson.__main__ import main

sys.argv = ["chemuson"]
main()
if calls != ["run_app"]:
    raise AssertionError(calls)
"""
    )

    assert result.returncode == 0, result.stderr


def _load_run_app(namespace: dict[str, Any]) -> Any:
    tree = ast.parse(BOOTSTRAP.read_text(encoding="utf-8"))
    function = next(
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == "run_app"
    )
    module = ast.Module(body=[function], type_ignores=[])
    ast.fix_missing_locations(module)
    exec(compile(module, BOOTSTRAP, "exec"), namespace)
    return namespace["run_app"]


class _ExitObserved(Exception):
    def __init__(self, code: int) -> None:
        self.code = code


def test_startup_success_order(tmp_path: Path) -> None:
    events: list[Any] = []
    icon_path = tmp_path / "chemuson-icon-512.png"
    icon_path.write_bytes(b"test image resource")
    loaded_icons: list[Any] = []

    class FakeIcon:
        def __init__(self, path: str) -> None:
            assert path == str(icon_path)
            assert Path(path).is_file()
            self.path = path
            loaded_icons.append(self)
            events.append(("load_icon", path))

        def isNull(self) -> bool:
            events.append("check_icon_loaded")
            return False

    class FakeApplication:
        _instance: FakeApplication | None = None

        def __init__(self, argv: list[str]) -> None:
            type(self)._instance = self
            events.append(("create_application", argv))

        @classmethod
        def instance(cls) -> FakeApplication | None:
            return cls._instance

        def setApplicationName(self, name: str) -> None:
            events.append(("set_name", name))

        def setApplicationDisplayName(self, name: str) -> None:
            events.append(("set_display_name", name))

        def setApplicationVersion(self, version: str) -> None:
            events.append(("set_version", version))

        def setWindowIcon(self, icon: FakeIcon) -> None:
            events.append(("set_application_icon", icon))

        def exec(self) -> int:
            events.append("event_loop")
            return 23

    class FakeWindow:
        def __init__(self) -> None:
            events.append("create_window")

        def setWindowIcon(self, icon: FakeIcon) -> None:
            events.append(("set_window_icon", icon))

        @staticmethod
        def check_autosaves(window: FakeWindow) -> None:
            events.append(("check_autosaves", window))

        def show(self) -> None:
            events.append("show_window")

    namespace = {
        "QApplication": FakeApplication,
        "ChemusonWindow": FakeWindow,
        "QIcon": FakeIcon,
        "QMessageBox": SimpleNamespace(
            critical=lambda *args: events.append(("critical", args))
        ),
        "_application_icon_path": lambda: events.append("resolve_icon_path")
        or icon_path,
        "crash_reporter": SimpleNamespace(
            install=lambda: events.append("install_crash_reporter"),
            write_crash_log=lambda exc: events.append(("write_log", str(exc)))
            or tmp_path / "unexpected-crash.log",
        ),
        "get_app_version": lambda: "1.2.3",
        "sip": SimpleNamespace(delete=lambda item: events.append(("destroy", type(item)))),
        "sys": SimpleNamespace(
            argv=["chemuson"],
            exit=lambda code: (_ for _ in ()).throw(_ExitObserved(code)),
        ),
    }
    run_app = _load_run_app(namespace)

    with pytest.raises(_ExitObserved) as observed:
        run_app()

    assert observed.value.code == 23
    assert events == [
        "install_crash_reporter",
        ("create_application", ["chemuson"]),
        ("set_name", "Chemuson"),
        ("set_display_name", "ChemUSON"),
        ("set_version", "1.2.3"),
        "resolve_icon_path",
        ("load_icon", str(icon_path)),
        "check_icon_loaded",
        ("set_application_icon", ANY),
        "create_window",
        ("set_window_icon", ANY),
        ("check_autosaves", ANY),
        "show_window",
        "event_loop",
        ("destroy", FakeWindow),
    ]
    assert len(loaded_icons) == 1
    assert events[8][1] is loaded_icons[0]
    assert events[10][1] is loaded_icons[0]


def test_startup_missing_application_icon_is_reported(tmp_path: Path) -> None:
    events: list[Any] = []
    missing_icon = tmp_path / "missing-chemuson-icon.png"
    crash_log = tmp_path / "startup-crash.log"

    class FakeApplication:
        _instance: FakeApplication | None = None

        def __init__(self, argv: list[str]) -> None:
            type(self)._instance = self
            events.append(("create_application", argv))

        @classmethod
        def instance(cls) -> FakeApplication | None:
            return cls._instance

        def setApplicationName(self, name: str) -> None:
            events.append(("set_name", name))

        def setApplicationDisplayName(self, name: str) -> None:
            events.append(("set_display_name", name))

        def setApplicationVersion(self, version: str) -> None:
            events.append(("set_version", version))

    class FakeIcon:
        def __init__(self, path: str) -> None:
            events.append(("unexpected_icon_load", path))

    class FakeWindow:
        def __init__(self) -> None:
            events.append("unexpected_window_creation")

    def write_crash_log(exc: Exception) -> Path:
        events.append(("write_crash_log", type(exc).__name__, str(exc)))
        return crash_log

    namespace = {
        "QApplication": FakeApplication,
        "ChemusonWindow": FakeWindow,
        "QIcon": FakeIcon,
        "QMessageBox": SimpleNamespace(
            critical=lambda *args: events.append(("critical", args))
        ),
        "_application_icon_path": lambda: events.append("resolve_icon_path")
        or missing_icon,
        "crash_reporter": SimpleNamespace(
            install=lambda: events.append("install_crash_reporter"),
            write_crash_log=write_crash_log,
        ),
        "get_app_version": lambda: "1.2.3",
        "sys": SimpleNamespace(
            argv=["chemuson"],
            stderr=SimpleNamespace(write=lambda text: events.append(("stderr", text))),
            exit=lambda code: events.append(("exit", code)),
        ),
    }
    run_app = _load_run_app(namespace)

    run_app()

    assert events == [
        "install_crash_reporter",
        ("create_application", ["chemuson"]),
        ("set_name", "Chemuson"),
        ("set_display_name", "ChemUSON"),
        ("set_version", "1.2.3"),
        "resolve_icon_path",
        (
            "write_crash_log",
            "FileNotFoundError",
            f"ChemUSON application icon is missing: {missing_icon}",
        ),
        (
            "critical",
            (
                None,
                "ChemUSON - Error crítico",
                f"No se pudo iniciar la aplicación.\n"
                f"Se guardó un reporte en:\n{crash_log}",
            ),
        ),
    ]


@pytest.mark.parametrize("application_exists", [False, True])
def test_startup_failure_reporting(application_exists: bool) -> None:
    events: list[Any] = []
    stderr: list[str] = []
    application = object() if application_exists else None

    class FakeApplication:
        def __init__(self, argv: list[str]) -> None:
            raise RuntimeError("startup failed")

        @staticmethod
        def instance() -> object | None:
            return application

    namespace = {
        "QApplication": FakeApplication,
        "ChemusonWindow": object,
        "QMessageBox": SimpleNamespace(
            critical=lambda *args: events.append(("critical", args))
        ),
        "crash_reporter": SimpleNamespace(
            install=lambda: events.append("install_crash_reporter"),
            write_crash_log=lambda exc: events.append(("write_log", str(exc)))
            or Path("/tmp/chemuson-crash.log"),
        ),
        "get_app_version": lambda: "1.2.3",
        "sys": SimpleNamespace(
            argv=["chemuson"],
            stderr=SimpleNamespace(write=stderr.append),
            exit=lambda code: events.append(("exit", code)),
        ),
    }
    run_app = _load_run_app(namespace)

    run_app()

    assert events[:2] == [
        "install_crash_reporter",
        ("write_log", "startup failed"),
    ]
    if application_exists:
        assert events[2][0] == "critical"
        assert "No se pudo iniciar la aplicación." in events[2][1][2]
        assert stderr == []
    else:
        assert events == events[:2]
        assert "".join(stderr) == (
            "No se pudo iniciar la aplicación.\n"
            "Se guardó un reporte en: /tmp/chemuson-crash.log\n"
        )


def test_bootstrap_ownership_and_lightweight_package() -> None:
    main_window_tree = ast.parse(MAIN_WINDOW.read_text(encoding="utf-8"))
    assert not any(
        isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        and node.name == "run_app"
        for node in main_window_tree.body
    )

    package = ROOT / "src" / "chemuson" / "app" / "__init__.py"
    package_tree = ast.parse(package.read_text(encoding="utf-8"))
    assert not any(isinstance(node, (ast.Import, ast.ImportFrom)) for node in package_tree.body)
