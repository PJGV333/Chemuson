from __future__ import annotations

import math
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from PyQt6.QtCore import QPointF
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

from chemuson.chemio import rdkit_io
from chemuson.chemio.rdkit_io import (
    molfile_to_molgraph,
    molgraph_to_molfile,
    molgraph_to_smiles,
    smiles_to_molgraph,
)
from chemuson.core.model import BondStereo, BondStyle, MolGraph
from chemuson.gui.controllers import file_controller as file_controller_module
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.annotation_commands import AddArrowCommand
from chemuson.gui.commands.text_commands import AddTextItemCommand
from chemuson.gui.controllers.file_controller import FileController
from chemuson.gui.items import TextAnnotationItem


S_SMILES = "C[C@H](F)CO"
R_SMILES = "C[C@@H](F)CO"
MOL_FILTER = "Archivo MOL (*.mol)"


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def _cip(smiles: str) -> tuple[str, ...]:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return tuple(
        sorted(
            label
            for _index, label in Chem.FindMolChiralCenters(
                molecule,
                includeUnassigned=False,
                useLegacyImplementation=False,
            )
        )
    )


def _molblock_geometry(molblock: str) -> tuple[list[tuple[float, float]], list[float]]:
    lines = molblock.splitlines()
    counts_index = next(index for index, line in enumerate(lines) if "V2000" in line)
    atom_count = int(lines[counts_index][:3])
    bond_count = int(lines[counts_index][3:6])
    atom_lines = lines[counts_index + 1 : counts_index + 1 + atom_count]
    coordinates = [(float(line.split()[0]), float(line.split()[1])) for line in atom_lines]
    bond_lines = lines[counts_index + 1 + atom_count :][:bond_count]
    lengths = []
    for line in bond_lines:
        tokens = line.split()
        first, second = int(tokens[0]) - 1, int(tokens[1]) - 1
        lengths.append(math.dist(coordinates[first], coordinates[second]))
    return coordinates, lengths


def _geometry_graph() -> MolGraph:
    graph = MolGraph()
    atoms = [
        graph.add_atom("C", 100.0, 200.0),
        graph.add_atom("C", 140.0, 200.0),
        graph.add_atom("O", 160.0, 230.0, is_explicit=True),
        graph.add_atom("F", 190.0, 230.0, is_explicit=True),
    ]
    for first, second in zip(atoms, atoms[1:], strict=False):
        graph.add_bond(first.id, second.id)
    return graph


def _save_context(tmp_path: Path):
    class UndoStack:
        def __init__(self) -> None:
            self.clean = False

        def setClean(self) -> None:
            self.clean = True

    class Autosave:
        def __init__(self) -> None:
            self.cleaned = False

        def cleanup_after_save(self) -> None:
            self.cleaned = True

    class TabManager:
        def __init__(self) -> None:
            self.path = None
            self.autosave = Autosave()

        def file_path_for(self, _canvas):
            return self.path

        def autosave_manager_for(self, _canvas):
            return self.autosave

        def set_canvas_file_path(self, _canvas, path):
            self.path = path

    canvas = SimpleNamespace(graph=_geometry_graph(), undo_stack=UndoStack())
    tab_manager = TabManager()
    recent: list[str] = []
    statuses: list[str] = []
    context = SimpleNamespace(
        parent=None,
        canvas=canvas,
        tab_manager=tab_manager,
        add_recent_file=recent.append,
        show_status=statuses.append,
    )
    return context, tab_manager, recent, statuses


def _run_open_probe(path: Path, expected_smiles: str, tmp_path: Path) -> dict[str, str]:
    probe = Path(__file__).parent / "probes" / "p0_open_mol.py"
    env = os.environ.copy()
    project_paths = [str(Path(__file__).resolve().parents[1] / "src")]
    chem_packages = Path(__file__).resolve().parents[1] / "chem/lib/python3.14/site-packages"
    if chem_packages.is_dir():
        project_paths.insert(0, str(chem_packages))
    if env.get("PYTHONPATH"):
        project_paths.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(project_paths)
    env["QT_QPA_PLATFORM"] = "offscreen"
    env["XDG_CONFIG_HOME"] = str(tmp_path / "config")
    result = subprocess.run(
        [sys.executable, str(probe), str(path), expected_smiles],
        capture_output=True,
        text=True,
        timeout=30.0,
        env=env,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return {"stdout": result.stdout, "stderr": result.stderr}


def test_mol_export_uses_same_uniform_scale_in_rdkit_and_fallback(monkeypatch) -> None:
    for backend in ("fallback", "rdkit"):
        graph = _geometry_graph()
        original_coordinates = {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}
        original_lengths = [
            math.dist(
                original_coordinates[bond.a1_id],
                original_coordinates[bond.a2_id],
            )
            for bond in graph.bonds.values()
        ]
        original_area = (
            (graph.atoms[2].x - graph.atoms[1].x) * (graph.atoms[3].y - graph.atoms[1].y)
            - (graph.atoms[2].y - graph.atoms[1].y) * (graph.atoms[3].x - graph.atoms[1].x)
        )
        if backend == "fallback":
            monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: False)
        else:
            monkeypatch.setattr(rdkit_io, "Chem", Chem)
            monkeypatch.setattr(rdkit_io, "AllChem", AllChem)
            monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: True)

        molblock = molgraph_to_molfile(graph)
        coordinates, lengths = _molblock_geometry(molblock)
        assert sorted(lengths)[len(lengths) // 2] == pytest.approx(1.5, abs=2e-4)
        assert graph.atoms[1].x == original_coordinates[1][0]
        assert graph.atoms[1].y == original_coordinates[1][1]
        assert {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()} == original_coordinates
        assert original_area > 0
        exported_area = (
            (coordinates[1][0] - coordinates[0][0]) * (coordinates[2][1] - coordinates[0][1])
            - (coordinates[1][1] - coordinates[0][1]) * (coordinates[2][0] - coordinates[0][0])
        )
        assert exported_area < 0, (
            "Qt Y-down canvas coords must flip Y to MOL V2000 Y-up to preserve visual chirality"
        )
        ratios = [new / old for new, old in zip(lengths, original_lengths, strict=True)]
        assert max(ratios) - min(ratios) < 2e-5


def test_s_r_mol_roundtrip_preserves_identity_cip_and_graph_data() -> None:
    expected_formula = "C3H7FO"
    observed_canonical = []
    for smiles, expected_cip in ((S_SMILES, ("S",)), (R_SMILES, ("R",))):
        graph = smiles_to_molgraph(smiles)
        source_coordinates = {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}
        molblock = molgraph_to_molfile(graph)
        _coordinates, bond_lengths = _molblock_geometry(molblock)
        assert len(graph.atoms) == 5
        assert len(graph.bonds) == 4
        assert sorted(bond_lengths)[len(bond_lengths) // 2] == pytest.approx(1.5, abs=2e-4)
        assert {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()} == source_coordinates

        restored = molfile_to_molgraph(molblock)
        assert len(restored.atoms) == 5
        assert len(restored.bonds) == 4
        assert sorted(atom.element for atom in restored.atoms.values()) == ["C", "C", "C", "F", "O"]
        assert all(atom.charge == 0 for atom in restored.atoms.values())
        assert all(atom.isotope in (None, 0) for atom in restored.atoms.values())
        restored_smiles = molgraph_to_smiles(restored)
        restored_molecule = Chem.MolFromSmiles(restored_smiles)
        assert restored_molecule is not None
        assert rdMolDescriptors.CalcMolFormula(restored_molecule) == expected_formula
        assert Chem.MolToSmiles(restored_molecule, canonical=True, isomericSmiles=True) == _canonical(smiles)
        graph_cip = tuple(sorted(atom.stereo_cip for atom in restored.atoms.values() if atom.stereo_cip))
        assert graph_cip == expected_cip
        assert _cip(restored_smiles) == expected_cip
        observed_canonical.append(_canonical(restored_smiles))
    assert observed_canonical[0] != observed_canonical[1]


def test_fallback_wedge_roundtrip_recovers_cip_without_mutating_source(monkeypatch) -> None:
    monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: False)
    for smiles, expected_cip in ((S_SMILES, ("S",)), (R_SMILES, ("R",))):
        graph = smiles_to_molgraph(smiles)
        for atom in graph.atoms.values():
            atom.stereo_cip = None
        source_coordinates = {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()}

        molblock = molgraph_to_molfile(graph)
        restored = molfile_to_molgraph(molblock)

        assert {atom.id: (atom.x, atom.y) for atom in graph.atoms.values()} == source_coordinates
        assert tuple(sorted(atom.stereo_cip for atom in restored.atoms.values() if atom.stereo_cip)) == expected_cip
        assert _canonical(molgraph_to_smiles(restored)) == _canonical(smiles)


def test_rdkit_generated_mol_opens_through_chemuson_file_controller(tmp_path) -> None:
    molecule = Chem.MolFromSmiles(S_SMILES)
    assert molecule is not None
    AllChem.Compute2DCoords(molecule)
    rdkit_path = tmp_path / "rdkit-generated.mol"
    rdkit_path.write_text(Chem.MolToMolBlock(molecule), encoding="utf-8")

    _run_open_probe(rdkit_path, S_SMILES, tmp_path)


def test_chemuson_exported_mol_opens_through_chemuson_file_controller(tmp_path) -> None:
    molblock = molgraph_to_molfile(smiles_to_molgraph(S_SMILES))
    chemuson_path = tmp_path / "chemuson-export.mol"
    chemuson_path.write_text(molblock, encoding="utf-8")

    _run_open_probe(chemuson_path, S_SMILES, tmp_path)


def test_mol_export_preserves_dirty_native_document_and_autosave(
    tmp_path,
    monkeypatch,
) -> None:
    canvas = ChemusonCanvas()
    atom_a = canvas.model.add_atom("C", 100.0, 100.0)
    atom_b = canvas.model.add_atom("O", 140.0, 100.0, is_explicit=True)
    canvas.model.add_bond(atom_a.id, atom_b.id)
    canvas._rebuild_items_from_model()
    annotation = TextAnnotationItem("nota importante", 200.0, 100.0)
    canvas.undo_stack.push(AddTextItemCommand(canvas, annotation))
    canvas.undo_stack.push(
        AddArrowCommand(canvas, QPointF(220.0, 100.0), QPointF(280.0, 100.0), "forward")
    )

    native_path = str(tmp_path / "documento-completo.cmsn")
    class Autosave:
        def __init__(self):
            self.cleaned = False
            self.original_paths: list[str | None] = []

        def cleanup_after_save(self):
            self.cleaned = True

        def set_original_path(self, path):
            self.original_paths.append(path)

    class TabManager:
        def __init__(self):
            self.path = native_path
            self.autosave = Autosave()
            self.path_updates = []

        def file_path_for(self, _canvas):
            return self.path

        def autosave_manager_for(self, _canvas):
            return self.autosave

        def set_canvas_file_path(self, _canvas, path):
            self.path_updates.append(path)
            self.path = path

    tab_manager = TabManager()
    recent: list[str] = []
    statuses: list[str] = []
    context = SimpleNamespace(
        parent=None,
        canvas=canvas,
        tab_manager=tab_manager,
        add_recent_file=recent.append,
        show_status=statuses.append,
    )
    selected_path = tmp_path / "estructura"
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *_args, **_kwargs: (str(selected_path), "Molfile (*.mol)"),
    )

    FileController().export_mol(context)

    exported_path = tmp_path / "estructura.mol"
    exported = exported_path.read_text(encoding="utf-8")
    restored = molfile_to_molgraph(exported)
    assert len(restored.atoms) == 2
    assert len(restored.bonds) == 1
    assert "nota importante" not in exported
    assert annotation.scene() is canvas.scene
    assert len(canvas.arrow_items) == 1
    assert canvas.arrow_items[0].scene() is canvas.scene
    assert canvas.undo_stack.isClean() is False
    assert tab_manager.path == native_path
    assert tab_manager.path_updates == []
    assert tab_manager.autosave.cleaned is False
    assert tab_manager.autosave.original_paths == []
    assert recent == []
    assert len(statuses) == 1
    assert "no incluye texto ni flechas" in statuses[0]
    assert "no se modificaron" in statuses[0]


def test_save_file_rejects_mol_as_a_native_document(monkeypatch, tmp_path) -> None:
    context, tab_manager, recent, statuses = _save_context(tmp_path)
    selected_path = tmp_path / "incomplete-copy.mol"
    errors: list[str] = []
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *_args, **_kwargs: (str(selected_path), "Todos los archivos (*.*)"),
    )
    monkeypatch.setattr(
        file_controller_module.QMessageBox,
        "critical",
        lambda _parent, _title, message: errors.append(message),
    )

    FileController().save_file(context)

    assert errors and "no incluye anotaciones de texto ni flechas" in errors[0]
    assert not selected_path.exists()
    assert tab_manager.path is None
    assert context.canvas.undo_stack.clean is False
    assert tab_manager.autosave.cleaned is False
    assert recent == []
    assert statuses == []


def test_save_on_imported_mol_prompts_for_native_save_without_discarding_state(
    monkeypatch,
    tmp_path,
) -> None:
    context, tab_manager, recent, statuses = _save_context(tmp_path)
    imported_mol_path = str(tmp_path / "imported.mol")
    tab_manager.path = imported_mol_path
    dialog_args: list[tuple[object, ...]] = []
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *args, **_kwargs: (dialog_args.append(args) or "", ""),
    )

    FileController().save_file(context)

    assert dialog_args
    assert dialog_args[0][1] == "Guardar documento nativo"
    assert "*.mol" not in dialog_args[0][3]
    assert tab_manager.path == imported_mol_path
    assert context.canvas.undo_stack.clean is False
    assert tab_manager.autosave.cleaned is False
    assert recent == []
    assert statuses == []


def test_save_as_cmsn_keeps_native_extension_and_writer(monkeypatch, tmp_path) -> None:
    context, tab_manager, recent, _statuses = _save_context(tmp_path)
    selected_path = tmp_path / "native-document"
    writes: list[str] = []

    def fake_save(path, _canvas):
        writes.append(path)
        Path(path).write_text("native cmsn payload", encoding="utf-8")

    monkeypatch.setattr(file_controller_module.PersistenceManager, "save_to_file", fake_save)
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *_args, **_kwargs: (str(selected_path), "Archivo de ChemUSON (*.cmsn)"),
    )

    FileController().save_file(context)

    expected_path = tmp_path / "native-document.cmsn"
    assert writes == [str(expected_path)]
    assert expected_path.read_text(encoding="utf-8") == "native cmsn payload"
    assert tab_manager.path == str(expected_path)
    assert context.canvas.undo_stack.clean
    assert recent == [str(expected_path)]


def test_mol_export_failure_is_reported_without_changing_document_state(monkeypatch, tmp_path) -> None:
    context, tab_manager, recent, statuses = _save_context(tmp_path)
    selected_path = tmp_path / "not-written"
    errors: list[str] = []
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *_args, **_kwargs: (str(selected_path), MOL_FILTER),
    )
    monkeypatch.setattr(
        file_controller_module,
        "molgraph_to_molfile",
        lambda _graph: (_ for _ in ()).throw(OSError("disk full")),
    )
    monkeypatch.setattr(
        file_controller_module.QMessageBox,
        "critical",
        lambda _parent, _title, message: errors.append(message),
    )

    FileController().export_mol(context)

    assert errors == ["No se pudo exportar el MOL:\ndisk full"]
    assert not selected_path.with_suffix(".mol").exists()
    assert tab_manager.path is None
    assert not context.canvas.undo_stack.clean
    assert not tab_manager.autosave.cleaned
    assert recent == []
    assert statuses == []


def test_sdf_is_rejected_instead_of_saving_a_mol_block(monkeypatch, tmp_path) -> None:
    context, tab_manager, recent, statuses = _save_context(tmp_path)
    selected_path = tmp_path / "misleading.sdf"
    errors: list[str] = []
    monkeypatch.setattr(
        file_controller_module.QFileDialog,
        "getSaveFileName",
        lambda *_args, **_kwargs: (str(selected_path), "Todos los archivos (*.*)"),
    )
    monkeypatch.setattr(
        file_controller_module.QMessageBox,
        "critical",
        lambda _parent, _title, message: errors.append(message),
    )

    FileController().save_file(context)

    assert errors == [
        "SDF multi-registro no está soportado. Exporta la estructura como MOL (.mol)."
    ]
    assert not selected_path.exists()
    assert tab_manager.path is None
    assert not context.canvas.undo_stack.clean
    assert recent == []
    assert statuses == []


def test_mol_open_filter_does_not_advertise_unimplemented_sdf() -> None:
    source = (Path(__file__).resolve().parents[1] / "src/chemuson/gui/main_window.py").read_text(
        encoding="utf-8"
    )
    open_handler = source.split("def _on_file_open(self)", maxsplit=1)[1].split(
        "def _load_file_into_canvas", maxsplit=1
    )[0]
    assert "Archivos MOL (*.mol)" in open_handler
    assert "*.sdf" not in open_handler


def test_sdf_import_is_rejected_before_clearing_canvas(tmp_path) -> None:
    path = tmp_path / "multi-record.sdf"
    path.write_text("not an SDF", encoding="utf-8")

    class Canvas:
        cleared = False

        def clear_canvas(self):
            self.cleared = True

    canvas = Canvas()
    with pytest.raises(ValueError, match="SDF multi-registro no está soportado"):
        FileController().load_file_into_canvas(str(path), canvas)
    assert not canvas.cleared


def test_mol_read_failure_is_shown_by_open_file_workflow(monkeypatch, tmp_path) -> None:
    path = tmp_path / "invalid.mol"
    path.write_text("not a CTAB", encoding="utf-8")
    errors: list[str] = []

    class UndoStack:
        def setClean(self) -> None:
            pass

    class Canvas:
        undo_stack = UndoStack()

        def clear_canvas(self) -> None:
            pass

        def _insert_molgraph(self, _graph) -> None:
            pass

    class Tabs:
        def count(self) -> int:
            return 1

    class TabManager:
        def set_canvas_file_path(self, _canvas, _path) -> None:
            pass

        def discard_canvas(self, _canvas) -> bool:
            return True

    canvas = Canvas()
    context = SimpleNamespace(
        parent=None,
        canvas=canvas,
        tabs=Tabs(),
        tab_manager=TabManager(),
        create_document_tab=lambda _make_current: canvas,
        apply_toolbar_defaults=lambda _canvas: None,
        set_active_canvas=lambda _canvas: None,
        before_canvas_discard=lambda _canvas: None,
        add_recent_file=lambda _path: None,
        refresh_recent_menu=lambda: None,
        update_total_charge_indicator=lambda: None,
        show_status=lambda _message: None,
    )
    monkeypatch.setattr(
        file_controller_module.QMessageBox,
        "critical",
        lambda _parent, _title, message: errors.append(message),
    )

    FileController().open_file_path(context, str(path))

    assert errors and errors[0].startswith("No se pudo abrir el archivo:")
    assert "Mol inválido" in errors[0]


def _hand_drawn_2r3r_dichlorobutane_qt() -> MolGraph:
    """(2R,3R)-2,3-dichlorobutane drawn in Qt screen coords (+Y downward)."""
    graph = MolGraph()
    c1 = graph.add_atom("C", 100.0, 120.0)
    c2 = graph.add_atom("C", 134.64, 100.0)
    c3 = graph.add_atom("C", 169.28, 120.0)
    c4 = graph.add_atom("C", 203.92, 100.0)
    cl2 = graph.add_atom("Cl", 134.64, 60.0, is_explicit=True)
    cl3 = graph.add_atom("Cl", 169.28, 160.0, is_explicit=True)
    graph.add_bond(c1.id, c2.id, 1)
    graph.add_bond(c2.id, c3.id, 1)
    graph.add_bond(c3.id, c4.id, 1)
    graph.add_bond(c2.id, cl2.id, 1, style=BondStyle.WEDGE, stereo=BondStereo.UP)
    graph.add_bond(c3.id, cl3.id, 1, style=BondStyle.WEDGE, stereo=BondStereo.UP)
    return graph


def _hand_drawn_2s3s_tartaric_acid_qt() -> MolGraph:
    """(2S,3S)-tartaric acid drawn in Qt screen coords (+Y downward)."""
    graph = MolGraph()
    c1 = graph.add_atom("C", 100.0, 120.0)
    o1a = graph.add_atom("O", 65.36, 100.0, is_explicit=True)
    o1b = graph.add_atom("O", 100.0, 160.0, is_explicit=True)
    c2 = graph.add_atom("C", 134.64, 100.0)
    oh2 = graph.add_atom("O", 134.64, 60.0, is_explicit=True)
    c3 = graph.add_atom("C", 169.28, 120.0)
    oh3 = graph.add_atom("O", 169.28, 160.0, is_explicit=True)
    c4 = graph.add_atom("C", 203.92, 100.0)
    o4a = graph.add_atom("O", 238.56, 120.0, is_explicit=True)
    o4b = graph.add_atom("O", 203.92, 60.0, is_explicit=True)
    graph.add_bond(c1.id, o1a.id, 2)
    graph.add_bond(c1.id, o1b.id, 1)
    graph.add_bond(c1.id, c2.id, 1)
    graph.add_bond(c2.id, oh2.id, 1, style=BondStyle.WEDGE, stereo=BondStereo.UP)
    graph.add_bond(c2.id, c3.id, 1)
    graph.add_bond(c3.id, oh3.id, 1, style=BondStyle.WEDGE, stereo=BondStereo.UP)
    graph.add_bond(c3.id, c4.id, 1)
    graph.add_bond(c4.id, o4a.id, 2)
    graph.add_bond(c4.id, o4b.id, 1)
    return graph


@pytest.mark.parametrize(
    ("factory", "expected_cip"),
    [
        (_hand_drawn_2r3r_dichlorobutane_qt, ("R", "R")),
        (_hand_drawn_2s3s_tartaric_acid_qt, ("S", "S")),
    ],
)
def test_hand_drawn_double_chiral_mol_export_preserves_visual_cip(
    monkeypatch,
    factory,
    expected_cip,
) -> None:
    for backend in ("fallback", "rdkit"):
        graph = factory()
        if backend == "fallback":
            monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: False)
        else:
            monkeypatch.setattr(rdkit_io, "Chem", Chem)
            monkeypatch.setattr(rdkit_io, "AllChem", AllChem)
            monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: True)

        molblock = molgraph_to_molfile(graph)
        lines = molblock.splitlines()
        assert len(lines) >= 4 and "V2000" in lines[3]

        parsed = Chem.MolFromMolBlock(molblock)
        assert parsed is not None
        Chem.AssignStereochemistry(parsed, cleanIt=True, force=True)
        exported_cip = tuple(cip for _idx, cip in Chem.FindMolChiralCenters(parsed))
        assert exported_cip == expected_cip

        smiles = molgraph_to_smiles(graph)
        assert _cip(smiles) == expected_cip

        restored = molfile_to_molgraph(molblock)
        restored_cip = tuple(
            atom.stereo_cip
            for atom in sorted(restored.atoms.values(), key=lambda a: a.id)
            if atom.stereo_cip
        )
        assert restored_cip == expected_cip
        # Verify vertical orientation matches original Qt canvas (not reflected).
        orig_y = [atom.y for atom in sorted(graph.atoms.values(), key=lambda a: a.id)]
        rest_y = [atom.y for atom in sorted(restored.atoms.values(), key=lambda a: a.id)]
        assert [a - orig_y[0] for a in orig_y] == pytest.approx(
            [b - rest_y[0] for b in rest_y], abs=0.05
        )


def test_isolated_worker_mol_export_preserves_v2000_header(monkeypatch) -> None:
    monkeypatch.setattr(rdkit_io, "_rdkit_available", lambda: False)
    smiles = "C[C@H](Cl)[C@H](C)Cl"
    graph = smiles_to_molgraph(smiles)
    assert any(atom.stereo_cip for atom in graph.atoms.values())

    molblock = molgraph_to_molfile(graph)
    lines = molblock.splitlines()
    assert len(lines) >= 4
    assert "V2000" in lines[3]

    parsed = Chem.MolFromMolBlock(molblock)
    assert parsed is not None
    Chem.AssignStereochemistry(parsed, cleanIt=True, force=True)
    assert _cip(Chem.MolToSmiles(parsed, isomericSmiles=True)) == _cip(smiles)


def test_smiles_import_flips_y_to_match_qt_canvas_and_roundtrips() -> None:
    smiles = "C[C@H](Cl)[C@H](C)Cl"
    ref = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(ref)
    ref_conf = ref.GetConformer()
    ref_ys = [ref_conf.GetAtomPosition(i).y for i in range(ref.GetNumAtoms())]

    graph = smiles_to_molgraph(smiles)
    graph_ys = [graph.atoms[aid].y for aid in sorted(graph.atoms)]
    # Imported Y-down coords must mirror RDKit's Y-up conformer signs.
    for ref_y, graph_y in zip(ref_ys, graph_ys, strict=True):
        if abs(ref_y) > 1e-3:
            assert (ref_y > 0) != (graph_y > 0)

    molblock = molgraph_to_molfile(graph)
    parsed = Chem.MolFromMolBlock(molblock)
    assert parsed is not None
    out_conf = parsed.GetConformer()
    out_ys = [out_conf.GetAtomPosition(i).y for i in range(parsed.GetNumAtoms())]
    assert out_ys == pytest.approx(ref_ys, abs=2e-3)
    assert _cip(Chem.MolToSmiles(parsed, isomericSmiles=True)) == _cip(smiles)
