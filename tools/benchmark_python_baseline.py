#!/usr/bin/env python3
"""Mide la aplicación: arranque, memoria, portapapeles y edición.

    python tools/benchmark_python_baseline.py --output resultados.json
    python tools/benchmark_python_baseline.py --quick --backend rust
    python tools/benchmark_python_baseline.py --compare antes.json después.json

Cada estructura y modo de RDKit usa su propio proceso, uno tras otro. No hay
umbrales: los tiempos dependen del equipo y sólo se comparan en el mismo. Las
etapas de Ctrl+C se cronometran dentro de la operación real, sin reproducirla.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODES = {"directo": "1", "aislado": "0"}
PEPTIDE = "N[C@@H](Cc1ccccc1)C(=O)"
CASES = {
    "benceno": "c1ccccc1",
    "láctico": "C[C@@H](C(=O)O)O",
    "mentol": "C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C",
    "colesterol": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "morfina": "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
    "artemisinina": "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C",
    # Oligómeros de L-fenilalanina: 11 átomos pesados por unidad, con centros y anillos.
    # El mayor tiene 914 átomos y 996 enlaces: desde 1000, RDKit escribe MOL V3000,
    # que ChemUSON no lee.
    "100 átomos": PEPTIDE * 9 + "O",
    "500 átomos": PEPTIDE * 45 + "O",
    "900 átomos": PEPTIDE * 83 + "O",
    "documento mixto": None,
}
LARGE = ("500 átomos", "900 átomos")
DIRECT = ("láctico", "colesterol", "morfina", "documento mixto")  # También en proceso.
QUICK = ("láctico", "colesterol", "100 átomos", "500 átomos")
MIXED = ("colesterol", "morfina", "artemisinina", "láctico")
SAMPLE_LIMIT, SAMPLE_BUDGET_S, SLOW_BUDGET_S = 15, 0.5, 4.0


# --- Muestras ----------------------------------------------------------------------


def _children_cpu() -> float:
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def _summary(samples: list[tuple[float, float, float]]) -> dict:
    """Primera ejecución aparte; el resto, en caliente. Milisegundos."""
    wall = [item[0] * 1e3 for item in samples]
    hot = sorted(wall[1:] or wall)
    result = {
        "n": len(samples),
        "first_ms": round(wall[0], 3),
        "median_ms": round(statistics.median(hot), 3),
        "cpu_ms": round(statistics.median(item[1] for item in samples[1:] or samples) * 1e3, 3),
        "children_cpu_ms": round(statistics.median(item[2] for item in samples[1:] or samples) * 1e3, 3),
    }
    if len(hot) >= 10:
        result["p90_ms"] = round(hot[math.ceil(0.9 * len(hot)) - 1], 3)
    return result


def _once(begin: float) -> dict:
    """Una sola ejecución, sólo tiempo transcurrido."""
    return {"n": 1, "first_ms": round((time.perf_counter() - begin) * 1e3, 1)}


def measure(operation, reset=None) -> dict:
    """Hasta 15 veces o 0,5 s, con un mínimo de tres (una si es muy lenta).

    ``reset`` prepara la repetición siguiente y no se cronometra.
    """
    samples = []
    started = time.perf_counter()
    while len(samples) < SAMPLE_LIMIT:
        if len(samples) >= 3 and time.perf_counter() - started > SAMPLE_BUDGET_S:
            break
        if samples and time.perf_counter() - started > SLOW_BUDGET_S:
            break
        children, cpu, wall = _children_cpu(), time.process_time(), time.perf_counter()
        operation()
        samples.append((
            time.perf_counter() - wall, time.process_time() - cpu, _children_cpu() - children
        ))
        if reset is not None:
            reset()
    return _summary(samples)


def _memory() -> dict:
    """RSS y PSS del proceso en MiB; ``None`` donde no hay ``/proc``."""
    try:
        text = Path("/proc/self/smaps_rollup").read_text(encoding="ascii")
    except OSError:
        return {"rss_mib": None, "pss_mib": None}
    values = {line.split(":")[0]: int(line.split()[1]) for line in text.splitlines()[1:]}
    return {key: round(values[name] / 1024, 1) for key, name in (("rss_mib", "Rss"), ("pss_mib", "Pss"))}


# --- Procesos hijo -------------------------------------------------------------------


_ALIVE: list = []


def _window():
    """La aplicación y su ventana viven hasta ``os._exit``: no se mide su cierre."""
    from PyQt6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    from chemuson.gui.main_window import ChemusonWindow

    window = ChemusonWindow()
    window._confirm_discard_changes = lambda _canvas: True
    window.resize(1400, 900)
    window.show()
    app.processEvents()
    _ALIVE.extend((app, window))
    return app, window


def startup_child() -> dict:
    begin = time.perf_counter()
    marks = {}

    def mark(name: str) -> None:
        marks[name] = {"ms": round((time.perf_counter() - begin) * 1e3, 1), **_memory()}

    mark("intérprete")
    import PyQt6.QtWidgets  # noqa: F401

    mark("PyQt6 importado")
    import chemuson.app.bootstrap  # noqa: F401

    mark("módulos de ChemUSON importados")
    app, window = _window()
    mark("ventana creada y visible")
    window.canvas.viewport().repaint()
    app.processEvents()
    mark("lista para editar")
    return marks


def memory_child() -> dict:
    """Abre y cierra cincuenta veces un documento con cuatro moléculas."""
    from PyQt6.QtCore import QEvent
    from PyQt6.QtWidgets import QApplication

    app, window = _window()
    result = {"ventana vacía": _memory()}
    for cycle in range(1, 51):
        canvas = window._create_document_tab(make_current=True)
        _fill(canvas, "documento mixto")
        app.processEvents()
        if cycle == 1:
            result["un documento abierto"] = _memory()
        canvas.undo_stack.setClean()
        window._close_canvas_tab(canvas)
        del canvas
        QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        app.processEvents()
        if cycle in {1, 5, 10, 25, 50}:
            result[f"tras {cycle} aperturas y cierres"] = _memory()
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    result["proceso auxiliar de RDKit, máximo"] = {"rss_mib": round(peak / 1024, 1)}
    return result


def _graph(name: str):
    from chemuson.chemio.rdkit_safe import smiles_to_molgraph_isolated

    graph, error = smiles_to_molgraph_isolated(CASES[name], timeout_s=60.0)
    if graph is None:
        raise RuntimeError(f"{name}: {error}")
    return graph


def _fill(canvas, name: str) -> None:
    from PyQt6.QtCore import QPointF

    from chemuson.gui.items import TextAnnotationItem

    if name != "documento mixto":
        canvas._insert_molgraph(_graph(name))
        return
    for index, molecule in enumerate(MIXED):
        x = 200.0 + 260.0 * (index % 2)
        y = 220.0 + 300.0 * (index // 2)
        canvas._insert_molgraph_at(_graph(molecule), QPointF(x, y))
        label = TextAnnotationItem(molecule, x, y + 120.0)
        canvas.add_text_item(label)
        canvas.add_arrow_item(QPointF(x - 40.0, y + 140.0), QPointF(x + 40.0, y + 140.0), "forward")


def _select_all(canvas) -> None:
    canvas.scene.blockSignals(True)
    for item in (*canvas.atom_items.values(), *canvas.bond_items.values(),
                 *canvas._all_scalable_text_items(), *getattr(canvas, "arrow_items", [])):
        item.setSelected(True)
    canvas.scene.blockSignals(False)
    canvas._sync_selection_from_scene()


class _CopyStages:
    """Cronometra las etapas de ``copy_to_clipboard`` mientras se ejecuta de verdad."""

    def __init__(self, canvas) -> None:
        from PyQt6.QtCore import QMimeData
        from PyQt6.QtGui import QImage

        from chemuson.gui import canvas as canvas_api
        from chemuson.gui import stereo_resolution
        from chemuson.gui.canvas import canvas_selection as module

        self.times: dict[str, float] = {}
        self._inner: list[float] = []
        stages = self

        class TimedImage(QImage):
            def save(self, *args):
                return stages._run("compresión PNG", super().save, *args)

        class TimedMime(QMimeData):
            def setHtml(self, html):
                stages._run("HTML", super().setHtml, html)

            def setImageData(self, image):
                stages._run("imagen en QMimeData", super().setImageData, image)

        class TimedBase64:
            @staticmethod
            def b64encode(data):
                import base64

                return stages._run("Base64", base64.b64encode, data)

        render = canvas._render_scene_image
        self._patches = [
            (canvas, "_selected_structure_ids", self._wrap("selección", canvas._selected_structure_ids)),
            (canvas, "_build_selection_payload",
             self._wrap("instantánea interna", canvas._build_selection_payload)),
            (module, "encode_selection_payload",
             self._wrap("JSON interno", module.encode_selection_payload)),
            (canvas, "_build_selection_graph", self._wrap("subgrafo", canvas._build_selection_graph)),
            (canvas_api, "molgraph_to_molfile", self._wrap("MOL", canvas_api.molgraph_to_molfile)),
            (canvas_api, "molgraph_to_smiles", self._wrap("SMILES", canvas_api.molgraph_to_smiles)),
            (stereo_resolution, "stereo_copy_notice",
             self._wrap("comprobación estereoquímica", stereo_resolution.stereo_copy_notice)),
            (canvas, "_render_scene_image",
             self._wrap("dibujo raster", lambda **options: self._timed(TimedImage, render(**options)))),
            (canvas, "_trim_transparent_image",
             self._wrap("recorte de bordes", canvas._trim_transparent_image)),
            (canvas, "_encode_qimage_png",
             self._wrap("compresión PNG", canvas._encode_qimage_png)),
            (canvas, "_render_scene_svg", self._wrap("SVG", canvas._render_scene_svg)),
            (module, "QMimeData", TimedMime),
            (module, "base64", TimedBase64),
        ]

    @staticmethod
    def _timed(kind, image):
        return None if image is None else kind(image)

    def _run(self, name, function, *args, **options):
        """Tiempo propio: lo que tarda una etapa interior se descuenta de la exterior."""
        self._inner.append(0.0)
        begin = time.perf_counter()
        try:
            return function(*args, **options)
        finally:
            elapsed = time.perf_counter() - begin
            self.times[name] = self.times.get(name, 0.0) + elapsed - self._inner.pop()
            if self._inner:
                self._inner[-1] += elapsed

    def _wrap(self, name, function):
        return lambda *args, **options: self._run(name, function, *args, **options)

    def __enter__(self):
        self._saved = [(target, name, getattr(target, name)) for target, name, _new in self._patches]
        for target, name, new in self._patches:
            setattr(target, name, new)
        return self

    def __exit__(self, *_error) -> None:
        for target, name, old in self._saved:
            setattr(target, name, old)


def _copy(canvas) -> dict:
    """Ctrl+C completo y su desglose, de la misma ejecución."""
    from PyQt6.QtWidgets import QApplication

    runs = []

    def copy_once():
        with _CopyStages(canvas) as stages:
            begin = time.perf_counter()
            canvas.copy_to_clipboard()
            stages.times["total"] = time.perf_counter() - begin
        runs.append(stages.times)

    result = measure(copy_once)
    if not runs:
        return result
    hot = runs[1:] or runs
    names = {name for run in runs for name in run} - {"total"}
    result["stages_ms"] = {
        name: round(statistics.median(run.get(name, 0.0) for run in hot) * 1e3, 3) for name in names
    }
    result["stages_ms"]["resto y registro"] = round(
        statistics.median(run["total"] - sum(v for k, v in run.items() if k != "total") for run in hot) * 1e3, 3
    )
    mime = QApplication.clipboard().mimeData()
    result["bytes"] = {
        name: len(bytes(mime.data(name))) for name in mime.formats() if not name.startswith("application/x-qt")
    }
    return result


def _drag(canvas, atom_ids: set[int], steps: int = 20) -> dict:
    """Arrastre con eventos de ratón reales; devuelve el tiempo por paso."""
    from PyQt6.QtCore import QEvent, QPointF, Qt
    from PyQt6.QtGui import QMouseEvent
    from PyQt6.QtWidgets import QApplication

    view = canvas.viewport()
    atom = canvas.model.atoms[min(atom_ids)]
    start = QPointF(atom.x, atom.y)
    canvas._begin_drag(start)

    def send(kind, scene_pos, button, buttons):
        local = QPointF(canvas.mapFromScene(scene_pos))
        event = QMouseEvent(kind, local, QPointF(view.mapToGlobal(local.toPoint())), button, buttons,
                            Qt.KeyboardModifier.NoModifier)
        QApplication.sendEvent(view, event)

    left, none = Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton
    moves, paints = [], []
    for step in range(1, steps + 1):
        begin = time.perf_counter()
        send(QEvent.Type.MouseMove, start + QPointF(step, step), none, left)
        moved = time.perf_counter()
        view.repaint()
        moves.append((moved - begin, 0.0, 0.0))
        paints.append((time.perf_counter() - moved, 0.0, 0.0))
    begin = time.perf_counter()
    send(QEvent.Type.MouseButtonRelease, start + QPointF(steps, steps), left, none)
    release = time.perf_counter() - begin
    result = {"paso": _summary(moves), "repintado": _summary(paints), "soltar": _summary([(release, 0.0, 0.0)])}
    for value in result.values():  # Sólo se midió el tiempo transcurrido.
        value.pop("cpu_ms"), value.pop("children_cpu_ms")
    return result


class _Report(dict):
    """Emite cada resultado al obtenerlo: si se agota el tiempo, no se pierde."""

    def __setitem__(self, name, value) -> None:
        super().__setitem__(name, value)
        print(json.dumps({name: value}, ensure_ascii=False), flush=True)


def case_child(name: str) -> dict:
    """Primero las lecturas y al final las ediciones, que en documentos grandes no terminan."""
    from PyQt6.QtCore import QPointF, Qt

    from chemuson.chemio import rdkit_io, rdkit_safe, stereo_sync
    from chemuson.chemio.persistence import PersistenceManager
    from chemuson.gui.canvas import ChemusonCanvas

    app, window = _window()
    canvas = window.canvas
    results = _Report()

    def undo() -> None:
        canvas.undo_stack.undo()

    def reselect() -> None:
        canvas.scene.clearSelection()
        _select_all(canvas)

    if name != "documento mixto":
        source = _graph(name)
        if name in LARGE:  # Deshacer una inserción grande tarda más de un minuto.
            begin = time.perf_counter()
            canvas._insert_molgraph(source)
            results["insertar"] = _once(begin)
        else:
            results["insertar"] = measure(lambda: canvas._insert_molgraph(source), undo)
            canvas._insert_molgraph(source)
    else:
        _fill(canvas, name)
    canvas.undo_stack.setClean()
    app.processEvents()
    model = canvas.model
    everything = set(model.atoms)
    results["tamaño"] = {"atoms": len(model.atoms), "bonds": len(model.bonds)}

    results["repintar la vista"] = measure(lambda: canvas.viewport().repaint())
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder) / "medida.cmsn")
        results["guardar CMSN"] = measure(lambda: PersistenceManager.save_to_file(path, canvas))
        other = ChemusonCanvas()
        results["abrir CMSN"] = measure(
            lambda: PersistenceManager.load_from_file(path, other), other.clear_canvas
        )
    results["nombre IUPAC"] = measure(canvas.current_iupac_name)
    results["validar valencias"] = measure(canvas.validate_structure)
    results["anillos del dibujo"] = measure(canvas._compute_ring_bond_pairs)
    pairs = [(bond.a1_id, bond.a2_id) for bond in model.bonds.values()]
    results["buscar cada enlace por sus átomos"] = measure(
        lambda: [model.find_bond_between(*pair) for pair in pairs]
    )
    if name != "documento mixto":
        anchor = max(everything)
        point = QPointF(model.atoms[anchor].x, model.atoms[anchor].y)
        results["dirección de un enlace nuevo"] = measure(
            lambda: canvas._compute_default_bond_endpoint(point, anchor)
        )
        results["MOL"] = measure(lambda: rdkit_io.molgraph_to_molfile(model))
        results["SMILES"] = measure(lambda: rdkit_io.molgraph_to_smiles(model))
        results["percepción estereoquímica"] = measure(
            lambda: stereo_sync.derive_drawing_descriptors(model)
        )
        molfile = rdkit_io.molgraph_to_molfile(model)
        results["identidad del MOL"] = measure(
            lambda: rdkit_safe.compare_stereo(model, "mol", molfile, timeout_s=20.0)
        )
        results["SVG"] = measure(canvas._render_scene_svg)
        results["raster ×5"] = measure(
            lambda: canvas._render_scene_image(scale=5.0, background=Qt.GlobalColor.white)
        )

    canvas.scene.clearSelection()
    results["Ctrl+C sin selección"] = _copy(canvas)
    results["seleccionar todo"] = measure(lambda: _select_all(canvas), canvas.scene.clearSelection)
    reselect()
    results["Ctrl+C con todo seleccionado"] = _copy(canvas)

    # Con flechas o textos una rotación ocupa varias órdenes: se vuelve por posición.
    index = canvas.undo_stack.index()

    def back() -> None:
        canvas.undo_stack.setIndex(index)

    results["rotar 15°"] = measure(lambda: canvas.rotate_selection_degrees(15.0), back)
    canvas.rotate_selection_degrees(15.0)
    rotated = canvas.undo_stack.index()

    def forward() -> None:
        canvas.undo_stack.setIndex(rotated)

    results["deshacer rotación"] = measure(back, forward)
    back()
    results["rehacer rotación"] = measure(forward, back)
    back()
    results["reflejar"] = measure(canvas.flip_selection_horizontal, back)
    results["Clean 2D"] = measure(window._on_clean_2d, lambda: canvas.undo_stack.setIndex(index))
    canvas.scene.clearSelection()
    vertex = min(everything)
    canvas.atom_items[vertex].setSelected(True)
    results["arrastrar un vértice"] = _drag(canvas, {vertex})
    undo()
    reselect()
    results["arrastrar todo"] = _drag(canvas, everything)
    undo()
    reselect()

    def paste_undone() -> None:
        undo()
        reselect()

    canvas.copy_to_clipboard()
    results["Ctrl+V interno"] = measure(canvas.paste_from_clipboard, paste_undone)
    results["duplicar"] = measure(canvas.duplicate_selection, paste_undone)
    index = canvas.undo_stack.index()
    begin = time.perf_counter()
    for _ in range(5):
        canvas.copy_to_clipboard()
        canvas.paste_from_clipboard()
    results["cinco copias y pegados"] = _once(begin)
    canvas.undo_stack.setIndex(index)
    results["memoria"] = _memory()
    if name != "documento mixto":
        results["deshacer la inserción"] = measure(undo, canvas.undo_stack.redo)
    return results


# --- Coordinación -----------------------------------------------------------------------


def _spawn(arguments: list[str], mode: str, home: Path, timeout: int = 75) -> dict:
    environment = dict(
        os.environ,
        CHEMUSON_ENABLE_DIRECT_RDKIT=MODES[mode],
        XDG_CONFIG_HOME=str(home),
        PYTHONPATH=os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")]),
    )
    environment.setdefault("QT_QPA_PLATFORM", "offscreen")
    result: dict = {}
    with tempfile.TemporaryFile("w+", encoding="utf-8") as output, tempfile.TemporaryFile("w+") as errors:
        try:
            code = subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), *arguments],
                stdout=output, stderr=errors, timeout=timeout, env=environment, cwd=ROOT,
            ).returncode
        except subprocess.TimeoutExpired:
            code = None
        output.seek(0)
        for line in output:
            if line.startswith("{") and line.endswith("}\n"):
                result.update(json.loads(line))
        if code is None:
            result["incompleto"] = f"detenido a los {timeout} s, después de «{next(reversed(result), 'arrancar')}»"
        elif code != 0:
            errors.seek(0)
            result["error"] = f"código {code}: {errors.read()[-1500:]}"
    return result


def _median_startup(home: Path, repetitions: int = 5) -> dict:
    runs = [_spawn(["--child", "startup"], "aislado", home) for _ in range(repetitions)]
    failed = next((run for run in runs if "error" in run), None)
    if failed is not None:
        return failed
    stages = list(runs[0])
    result = {"primera": {name: runs[0][name] for name in stages}, "n": repetitions}
    result["mediana"] = {
        name: {
            key: round(statistics.median(run[name][key] for run in runs[1:]), 1)
            for key in runs[0][name] if runs[0][name][key] is not None
        }
        for name in stages
    }
    return result


def _worker_overhead(home: Path) -> dict:
    """Coste fijo de cada llamada aislada: proceso, importación de RDKit y JSON."""
    code = (
        "import json,sys,time;sys.path.insert(0,'src');"
        "import subprocess;"
        "t=lambda c:(lambda a:(subprocess.run(c,capture_output=True),(time.perf_counter()-a)*1e3)[1])"
        "(time.perf_counter());"
        "m=lambda c:round(sorted(t(c) for _ in range(9))[4],1);"
        "p=sys.executable;"
        "print(json.dumps({'python vacío':m([p,'-c','pass']),"
        "'python + import rdkit.Chem':m([p,'-c','from rdkit import Chem'])}))"
    )
    process = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT)
    return json.loads(process.stdout)


def _backend() -> dict | None:
    sys.path.insert(0, str(ROOT / "src"))
    try:
        from chemuson.core import backend
    except ImportError:  # Versiones anteriores a la extensión.
        return None
    return backend.diagnostics()


def _environment() -> dict:
    import rdkit
    from PyQt6.QtCore import qVersion

    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=ROOT)
    dirty = subprocess.run(
        ["git", "status", "--porcelain", "--", "src"], capture_output=True, text=True, cwd=ROOT
    )
    cpu = next(
        (line.split(":")[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
         if line.startswith("model name")), platform.processor(),
    ) if Path("/proc/cpuinfo").exists() else platform.processor()
    return {
        "commit": commit.stdout.strip(), "src_modificado": bool(dirty.stdout.strip()),
        "python": platform.python_version(), "qt": qVersion(), "rdkit": rdkit.__version__,
        "sistema": platform.platform(), "procesador": cpu,
        "backend": _backend(),
        "plataforma_qt": os.environ.get("QT_QPA_PLATFORM", "offscreen"),
    }


def compare(paths: list[Path]) -> None:
    """Tabla Markdown con el tiempo de cada operación en cada archivo."""
    reports = [json.loads(path.read_text(encoding="utf-8"))["casos"] for path in paths]
    names = [path.stem for path in paths]
    for mode in MODES:
        for case in CASES:
            columns = [report.get(mode, {}).get(case, {}) for report in reports]
            if sum(bool(column) for column in columns) < 2:
                continue
            print(f"\n### {case} ({mode})\n\n| Operación (ms) | {' | '.join(names)} |")
            print("| --- |" + " ---: |" * len(names))
            for operation in dict.fromkeys(name for column in columns for name in column):
                times = [_time(column.get(operation)) for column in columns]
                if any(time is not None for time in times):
                    cells = ["—" if time is None else f"{time:,.1f}" for time in times]
                    print(f"| {operation} | {' | '.join(cells)} |")


def _time(value) -> float | None:
    """Mediana o tiempo único; de un arrastre, el de cada paso."""
    if not isinstance(value, dict):
        return None
    return value.get("median_ms", value.get("first_ms", _time(value.get("paso"))))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--case", action="append", choices=list(CASES), help="por defecto, todas")
    parser.add_argument("--mode", action="append", choices=list(MODES), help="por defecto, ambos")
    parser.add_argument("--quick", action="store_true",
                        help="cuatro estructuras aisladas, sin arranque ni memoria; unos 3 minutos")
    parser.add_argument("--backend", choices=["auto", "python", "rust"], help="CHEMUSON_BACKEND")
    parser.add_argument("--time-limit", type=int, default=75, metavar="S",
                        help="segundos por estructura; al agotarse conserva lo medido y continúa")
    parser.add_argument("--compare", type=Path, nargs="+", metavar="JSON",
                        help="sólo compara resultados guardados")
    parser.add_argument("--child", choices=["startup", "memory", "case"], help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        sys.path.insert(0, str(ROOT / "src"))
        result = {
            "startup": startup_child, "memory": memory_child, "case": lambda: case_child(args.case[0])
        }[args.child]()
        print(json.dumps(result, ensure_ascii=False), flush=True)
        os._exit(0)  # Sin medir ni depender del cierre de Qt.

    if args.compare:
        compare(args.compare)
        return 0
    if args.backend:
        os.environ["CHEMUSON_BACKEND"] = args.backend
    if args.quick:
        args.case = args.case or list(QUICK)
        args.mode = args.mode or ["aislado"]

    begin = time.perf_counter()
    with tempfile.TemporaryDirectory() as folder:
        home = Path(folder)
        report = {"entorno": _environment()}
        if not args.quick:
            report.update({"arranque": _median_startup(home), "proceso auxiliar": _worker_overhead(home),
                           "memoria": _spawn(["--child", "memory"], "aislado", home)})
        report["casos"] = {}

        def save() -> None:
            report["duración_s"] = round(time.perf_counter() - begin, 1)
            if args.output:
                text = json.dumps(report, ensure_ascii=False, indent=1) + "\n"
                args.output.write_text(text, encoding="utf-8")

        for mode in args.mode or MODES:
            for name in args.case or CASES:
                if mode == "directo" and not args.mode and name not in DIRECT:
                    continue
                print(f"{time.perf_counter() - begin:6.1f} s  {mode}: {name}", file=sys.stderr)
                report["casos"].setdefault(mode, {})[name] = _spawn(
                    ["--child", "case", "--case", name], mode, home, args.time_limit
                )
                save()
    if not args.output:
        print(json.dumps(report, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
