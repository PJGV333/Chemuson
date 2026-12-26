"""Ronda 4, sección 2: la decisión estereoquímica pendiente es por molécula.

`cmsn_r4s2_base_two_smiles.cmsn` se creó con `94d13645` importando A y B con
«Importar SMILES» y separando B con un movimiento. El dibujo guardado es, por
tanto, el enantiómero contrario: reflejar cada molécula recupera su SMILES.
`cmsn_r4s2_branch_pending_b.cmsn` lo guardó `ff971d72` tras reflejar A y
aplazar B.
"""

from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest
from PyQt6.QtWidgets import QApplication, QInputDialog
from rdkit import Chem

from chemuson.chemio import stereo_sync
from chemuson.chemio.persistence import PersistenceManager
from chemuson.core.model import BondStereo, BondStyle, MolGraph
from chemuson.gui import stereo_resolution
from chemuson.gui.canvas import ChemusonCanvas
from chemuson.gui.commands.bond_commands import ChangeBondCommand
from chemuson.gui.controllers import file_controller as file_module
from chemuson.gui.controllers import recovery_controller as recovery_module
from chemuson.gui.controllers.template_controller import TemplateController
from test_stereo_cip_round4 import _outputs
from tools.stereo_oracle_round3 import independent_smiles

FIXTURES = Path(__file__).parent / "fixtures"
LEGACY = FIXTURES / "cmsn_r4s2_base_two_smiles.cmsn"
BRANCH_PENDING = FIXTURES / "cmsn_r4s2_branch_pending_b.cmsn"
BETA4_TWO = FIXTURES / "cmsn_beta4_two_molecules.cmsn"
A = "C[C@H](Cl)[C@H](C)Cl"
B = "C[C@H](N)C(=O)O"
NEW = "C[C@H](F)Br"
CURRENT = stereo_sync.CURRENT_STEREO_CONVENTION
MODES = ["direct", "isolated"]
# Elemento que identifica a cada molécula, aunque cambien sus IDs.
MARK = {"A": "Cl", "B": "N", "NEW": "F"}


@pytest.fixture(autouse=True)
def _qt():
    yield QApplication.instance() or QApplication([])


def _canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None, smiles
    return Chem.MolToSmiles(molecule)


def _mirror(smiles: str) -> str:
    return _canonical(smiles.replace("@", "?").replace("??", "@").replace("?", "@@"))


def _molecules(canvas, name: str) -> list[frozenset]:
    model = canvas.model
    return [
        component
        for component in stereo_sync.connected_components(model)
        if any(model.atoms[a].element == MARK[name] for a in component)
    ]


def _molecule(canvas, name: str) -> frozenset:
    (component,) = _molecules(canvas, name)
    return component


def _subgraph(canvas, component) -> MolGraph:
    graph = deepcopy(canvas.model)
    for atom_id in set(graph.atoms) - set(component):
        graph.remove_atom(atom_id)
    return graph


def _drawn(canvas, name: str) -> str:
    """Lo que dice el dibujo según el oráculo, sin usar el código de ChemUSON."""
    return _canonical(independent_smiles(_subgraph(canvas, _molecule(canvas, name))))


def _assert_molecule(canvas, name: str, smiles: str, mode: str) -> None:
    """Dibujo, MOL y SMILES de una molécula coinciden con el oráculo."""
    expected = _canonical(smiles)
    assert _drawn(canvas, name) == expected
    outputs = _outputs(_subgraph(canvas, _molecule(canvas, name)), mode)
    assert _canonical(outputs["smiles"]) == expected
    assert Chem.MolToSmiles(Chem.MolFromMolBlock(outputs["mol"])) == expected


def _state(canvas):
    return (
        {key: repr(atom) for key, atom in canvas.model.atoms.items()},
        {key: repr(bond) for key, bond in canvas.model.bonds.items()},
        canvas._capture_stereo_document_state(),
    )


def _names(canvas, reviews) -> list[str]:
    result = []
    for review in reviews:
        elements = {canvas.model.atoms[a].element for a in review["component"]}
        result.append(next((name for name, mark in MARK.items() if mark in elements), "?"))
    return result


class _User:
    """Responde a los diálogos y anota por qué moléculas se preguntó."""

    def __init__(self, monkeypatch) -> None:
        self.answers: dict[str, str] = {}
        self.asked: list[str] = []
        self.contradictions: list = []
        for module in (file_module, recovery_module, stereo_resolution):
            monkeypatch.setattr(module, "present_stereo_convention_reviews", self._reviews)
            monkeypatch.setattr(module, "present_stereo_contradictions", self._contradictions)

    def _reviews(self, _parent, canvas, reviews):
        names = _names(canvas, reviews)
        self.asked += names
        return [self.answers.get(name, "defer") for name in names]

    def _contradictions(self, _parent, canvas, entries):
        self.contradictions.append(deepcopy(entries))
        return self.answers.get("contradicción", "defer")

    def open(self, path, how: str = "archivo", **answers) -> ChemusonCanvas:
        self.answers, self.asked, self.contradictions = answers, [], []
        canvas = ChemusonCanvas()
        if how == "archivo":
            file_module.FileController().load_file_into_canvas(str(path), canvas)
            return canvas
        window = SimpleNamespace(
            _create_document_tab=lambda make_current=True: canvas,
            _apply_toolbar_defaults_to_canvas=lambda _canvas: None,
            tabs=SimpleNamespace(setCurrentWidget=lambda _canvas: None, count=lambda: 1),
            _set_canvas_file_path=lambda _canvas, _path: None,
            _set_active_canvas=lambda _canvas: None,
            _update_total_charge_indicator=lambda: None,
        )
        assert recovery_module.RecoveryController().open_autosave_document(window, str(path))
        return canvas


@pytest.fixture
def user(monkeypatch) -> _User:
    return _User(monkeypatch)


def _save(canvas, path: Path) -> Path:
    PersistenceManager.save_to_file(str(path), canvas)
    return path


def _import_smiles(canvas, smiles: str, monkeypatch) -> None:
    monkeypatch.setattr(QInputDialog, "getText", staticmethod(lambda *_a, **_k: (smiles, True)))
    context = SimpleNamespace(parent=None, canvas=canvas, show_status=lambda _message: None)
    TemplateController().on_import_smiles(context)


def _select(canvas, atoms) -> None:
    canvas.scene.clearSelection()
    for atom_id in atoms:
        canvas.atom_items[atom_id].setSelected(True)
    for bond in canvas.model.bonds.values():
        if bond.a1_id in atoms and bond.a2_id in atoms:
            canvas.bond_items[bond.id].setSelected(True)
    canvas._sync_selection_from_scene()


def _assert_undo_redo(canvas, before, after, steps: int = 1) -> None:
    for _repeat in range(2):
        for _ in range(steps):
            canvas.undo_stack.undo()
        assert _state(canvas) == before
        for _ in range(steps):
            canvas.undo_stack.redo()
        assert _state(canvas) == after


# --- Abrir, decidir una parte, guardar y reabrir -----------------------------


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("how", ["archivo", "recuperación"])
@pytest.mark.parametrize("choice", ["reflect", "keep"])
@pytest.mark.parametrize("first", ["A", "B"])
def test_r4s2_reopening_asks_only_for_the_deferred_molecule(
    first, choice, how, mode, user, tmp_path
) -> None:
    second = "B" if first == "A" else "A"
    original = {"A": A, "B": B}
    canvas = user.open(LEGACY, how, **{first: choice, second: "defer"})
    assert sorted(user.asked) == ["A", "B"]
    decided = original[first] if choice == "reflect" else _mirror(original[first])
    _assert_molecule(canvas, first, decided, mode)
    path = _save(canvas, tmp_path / "parcial.cmsn")
    assert "stereo_convention" not in json.loads(path.read_text(encoding="utf-8"))

    reopened = user.open(path, how, A="reflect", B="reflect")
    assert user.asked == [second]
    assert user.contradictions == []
    _assert_molecule(reopened, first, decided, mode)
    _assert_molecule(reopened, second, original[second], mode)
    sealed = _save(reopened, tmp_path / "final.cmsn")
    data = json.loads(sealed.read_text(encoding="utf-8"))
    assert data["stereo_convention"] == CURRENT
    assert "stereo_pending" not in data

    user.open(sealed, how)
    assert user.asked == []


@pytest.mark.parametrize("how", ["archivo", "recuperación"])
def test_r4s2_reopening_three_times_without_deciding_changes_nothing(how, user, tmp_path) -> None:
    canvas = user.open(LEGACY, how)
    path = _save(canvas, tmp_path / "vuelta0.cmsn")
    first = json.loads(path.read_text(encoding="utf-8"))
    assert first["model"]["atoms"] == json.loads(_save(canvas, path).read_text())["model"]["atoms"]
    for turn in range(1, 4):
        canvas = user.open(path, how)
        assert sorted(user.asked) == ["A", "B"]
        path = _save(canvas, tmp_path / f"vuelta{turn}.cmsn")
        assert json.loads(path.read_text(encoding="utf-8")) == first
    assert _drawn(canvas, "A") == _mirror(A)
    assert _drawn(canvas, "B") == _mirror(B)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("how", ["archivo", "recuperación"])
def test_r4s2_new_molecule_in_a_pending_document_is_not_asked(
    how, mode, user, tmp_path, monkeypatch
) -> None:
    canvas = user.open(LEGACY, how, A="reflect")
    _import_smiles(canvas, NEW, monkeypatch)
    _assert_molecule(canvas, "NEW", NEW, mode)
    path = _save(canvas, tmp_path / "con_nueva.cmsn")
    reopened = user.open(path, how, B="reflect", NEW="reflect")
    assert user.asked == ["B"]
    for name, smiles in (("A", A), ("B", B), ("NEW", NEW)):
        _assert_molecule(reopened, name, smiles, mode)
    assert reopened.stereo_convention == CURRENT


def test_r4s2_document_from_an_intermediate_version(user) -> None:
    canvas = user.open(BRANCH_PENDING, A="reflect", B="reflect")
    assert user.asked == ["B"]
    assert _drawn(canvas, "A") == _canonical(A)
    assert _drawn(canvas, "B") == _canonical(B)


@pytest.mark.parametrize("choice", ["reflect", "recalculate"])
def test_r4s2_resolving_a_beta4_contradiction_also_closes_its_review(
    choice, user, tmp_path
) -> None:
    """Las dos preguntas tratan del mismo dibujo: responder una cierra la otra."""
    canvas = user.open(BETA4_TWO, **{"contradicción": choice})
    assert canvas.stereo_pending_reviews == []
    assert canvas.stereo_convention == CURRENT
    drawn = _canonical(independent_smiles(canvas.model))
    reopened = user.open(_save(canvas, tmp_path / "beta4.cmsn"), A="reflect", B="reflect")
    assert user.asked == [] and user.contradictions == []
    assert _canonical(independent_smiles(reopened.model)) == drawn


def test_r4s2_beta4_document_still_reports_every_molecule(user, tmp_path) -> None:
    canvas = user.open(BETA4_TWO)
    assert len(user.asked) == 2
    assert [{e["id"] for e in entries} for entries in user.contradictions] == [{4, 6}, {12}]
    reopened = user.open(_save(canvas, tmp_path / "beta4.cmsn"))
    assert len(user.asked) == 2
    assert [{e["id"] for e in entries} for entries in user.contradictions] == [{4, 6}, {12}]
    assert _state(reopened)[:2] == _state(canvas)[:2]


# --- Unir --------------------------------------------------------------------


def _far_atom(canvas, name):
    """Carbono terminal: unir ahí no rompe valencias."""
    model = canvas.model
    return next(
        a for a in sorted(_molecule(canvas, name))
        if model.atoms[a].element == "C"
        and sum(a in (b.a1_id, b.a2_id) for b in model.bonds.values()) == 1
    )


def _join(canvas, how: str, name: str, other: str) -> None:
    """Unión con las mismas operaciones que usan las herramientas del lienzo."""
    anchor = _far_atom(canvas, name)
    if how == "enlace":
        canvas._add_bond_between(anchor, _far_atom(canvas, other))
    elif how == "enlace en macro":
        canvas.undo_stack.beginMacro("Unir")
        canvas._add_bond_between(anchor, _far_atom(canvas, other))
        canvas.undo_stack.endMacro()
    elif how == "átomo nuevo":
        canvas.undo_stack.beginMacro("Add bond")
        canvas._add_bond_with_new_atom(anchor, 0.5)
        canvas.undo_stack.endMacro()
    elif how == "cadena":
        canvas._create_chain_hotkey(anchor, 3)
    else:
        canvas._create_ring_hotkey(anchor, 6)


@pytest.mark.parametrize("how", ["enlace", "enlace en macro", "átomo nuevo", "cadena", "anillo"])
def test_r4s2_joining_a_pending_molecule_asks_first(how, user) -> None:
    canvas = user.open(LEGACY, A="reflect")
    before = _state(canvas)
    index = canvas.undo_stack.index()
    user.asked = []
    _join(canvas, how, "B", "A")
    assert _state(canvas) == before
    assert canvas.undo_stack.index() == index
    assert not canvas.undo_stack.canRedo()
    QApplication.processEvents()
    assert user.asked == ["B"]
    assert _state(canvas) == before
    if canvas.bond_anchor_id is not None:
        assert canvas.bond_anchor_id in canvas.model.atoms


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("other", ["A", "NEW"])
def test_r4s2_joining_works_after_deciding(other, mode, user, tmp_path, monkeypatch) -> None:
    canvas = user.open(LEGACY, A="reflect")
    if other == "NEW":
        _import_smiles(canvas, NEW, monkeypatch)
    positions = {
        a: (canvas.model.atoms[a].x, canvas.model.atoms[a].y) for a in _molecule(canvas, other)
    }
    user.answers, user.asked = {"B": "reflect"}, []
    _join(canvas, "enlace", "B", other)
    QApplication.processEvents()
    assert user.asked == ["B"]
    _assert_molecule(canvas, "B", B, mode)
    assert canvas.stereo_convention == CURRENT

    before = _state(canvas)
    _join(canvas, "enlace", "B", other)
    after = _state(canvas)
    assert _molecule(canvas, "B") == _molecule(canvas, other)
    # Lo que ya estaba bien no se ha movido.
    assert positions == {a: (canvas.model.atoms[a].x, canvas.model.atoms[a].y) for a in positions}
    outputs = _outputs(_subgraph(canvas, _molecule(canvas, "B")), mode)
    assert _canonical(outputs["smiles"]) == _drawn(canvas, "B")
    _assert_undo_redo(canvas, before, after)
    user.open(_save(canvas, tmp_path / "unida.cmsn"))
    assert user.asked == []


def test_r4s2_joining_two_resolved_molecules_is_not_blocked(user, monkeypatch) -> None:
    canvas = user.open(LEGACY, A="reflect")
    _import_smiles(canvas, NEW, monkeypatch)
    user.asked = []
    _join(canvas, "enlace", "A", "NEW")
    QApplication.processEvents()
    assert _molecule(canvas, "A") == _molecule(canvas, "NEW")
    assert user.asked == []
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]


def test_r4s2_new_wedge_on_a_pending_molecule_asks_first(user) -> None:
    """Una cuña dibujada hoy no puede compartir reflexión con las antiguas."""
    canvas = user.open(LEGACY, A="reflect")
    plain = next(
        b for b in canvas.model.bonds.values()
        if b.a1_id in _molecule(canvas, "B") and b.style == BondStyle.PLAIN and b.order == 1
    )
    before = _state(canvas)
    user.asked = []
    canvas.undo_stack.push(
        ChangeBondCommand(
            canvas.model, canvas, plain.id,
            new_style=BondStyle.HASHED, new_stereo=BondStereo.DOWN,
        )
    )
    QApplication.processEvents()
    assert user.asked == ["B"]
    assert _state(canvas) == before


def test_r4s2_flipping_a_pending_molecule_is_allowed(user) -> None:
    canvas = user.open(LEGACY)
    drawn = _drawn(canvas, "B")
    _select(canvas, _molecule(canvas, "B"))
    user.asked = []
    index = canvas.undo_stack.index()
    canvas.flip_selection_horizontal()
    QApplication.processEvents()
    assert canvas.undo_stack.index() == index + 1
    assert user.asked == []
    assert _drawn(canvas, "B") == drawn
    assert sorted(_names(canvas, canvas.stereo_pending_reviews)) == ["A", "B"]


# --- Dividir -----------------------------------------------------------------


def _split_a(canvas) -> None:
    centers = [b.a1_id for b in canvas.model.bonds.values()
               if b.style == BondStyle.WEDGE and b.a1_id in _molecule(canvas, "A")]
    _select(canvas, [])
    canvas.bond_items[canvas.model.find_bond_between(*centers).id].setSelected(True)
    canvas._sync_selection_from_scene()
    canvas.delete_selection()


def test_r4s2_each_wedged_fragment_stays_pending(user, tmp_path) -> None:
    canvas = user.open(LEGACY, B="reflect")
    before = _state(canvas)
    _split_a(canvas)
    after = _state(canvas)
    fragments = _molecules(canvas, "A")
    assert len(fragments) == 2
    pending = [frozenset(r["component"]) for r in canvas.stereo_pending_reviews]
    assert sorted(pending, key=min) == sorted(fragments, key=min)
    assert len({r["id"] for r in canvas.stereo_pending_reviews}) == 2
    _assert_undo_redo(canvas, before, after)

    path = _save(canvas, tmp_path / "dividida.cmsn")
    kept = {a: (canvas.model.atoms[a].x, canvas.model.atoms[a].y) for a in fragments[1]}
    # Se decide un fragmento y el otro se aplaza: siguen siendo independientes.
    seen = []
    user_choices = ["reflect", "defer"]
    file_module.present_stereo_convention_reviews = lambda _p, _c, reviews: (
        seen.append(len(reviews)) or user_choices[: len(reviews)]
    )
    reopened = ChemusonCanvas()
    file_module.FileController().load_file_into_canvas(str(path), reopened)
    assert seen == [2]
    assert kept == {a: (reopened.model.atoms[a].x, reopened.model.atoms[a].y) for a in kept}
    assert [frozenset(r["component"]) for r in reopened.stereo_pending_reviews] == [fragments[1]]


def test_r4s2_fragment_without_wedges_is_not_pending(user) -> None:
    canvas = user.open(LEGACY, A="reflect")
    model = canvas.model
    molecule = _molecule(canvas, "B")
    acid = next(a for a in molecule if model.atoms[a].element == "C"
                and any(b.order == 2 and a in (b.a1_id, b.a2_id) for b in model.bonds.values()))
    center = next(b.a1_id for b in model.bonds.values()
                  if b.style == BondStyle.WEDGE and b.a1_id in molecule)
    before = _state(canvas)
    _select(canvas, [])
    canvas.bond_items[model.find_bond_between(center, acid).id].setSelected(True)
    canvas._sync_selection_from_scene()
    canvas.delete_selection()
    after = _state(canvas)
    (review,) = canvas.stereo_pending_reviews
    assert center in review["component"] and acid not in review["component"]
    _assert_undo_redo(canvas, before, after)


# --- Borrar y quitar cuñas ----------------------------------------------------


@pytest.mark.parametrize("how", ["archivo", "recuperación"])
def test_r4s2_deleted_molecule_leaves_the_list_and_undo_restores_it(how, user, tmp_path) -> None:
    canvas = user.open(LEGACY, A="reflect")
    before = _state(canvas)
    _select(canvas, _molecule(canvas, "B"))
    canvas.delete_selection()
    after = _state(canvas)
    assert canvas.stereo_pending_reviews == []
    assert canvas.stereo_convention == CURRENT
    data = json.loads(_save(canvas, tmp_path / "borrada.cmsn").read_text(encoding="utf-8"))
    assert data["stereo_convention"] == CURRENT and "stereo_pending" not in data
    _assert_undo_redo(canvas, before, after)
    canvas.undo_stack.undo()
    user.open(_save(canvas, tmp_path / "restaurada.cmsn"), how)
    assert user.asked == ["B"]


def test_r4s2_deleting_a_contradictory_molecule_clears_its_entries(user) -> None:
    canvas = user.open(BETA4_TWO)
    before = _state(canvas)
    _select(canvas, next(c for c in stereo_sync.connected_components(canvas.model) if 12 in c))
    canvas.delete_selection()
    assert {entry["id"] for entry in canvas.stereo_pending_contradictions} == {4, 6}
    _assert_undo_redo(canvas, before, _state(canvas))


@pytest.mark.parametrize("target", ["simple", "borrar enlace"])
def test_r4s2_losing_every_wedge_keeps_the_decision_open(target, user, tmp_path) -> None:
    canvas = user.open(LEGACY, A="reflect")
    molecule = _molecule(canvas, "B")
    wedge = next(b for b in canvas.model.bonds.values()
                 if b.style == BondStyle.WEDGE and b.a1_id in molecule)
    center = wedge.a1_id
    before = _state(canvas)
    if target == "simple":
        canvas.undo_stack.push(
            ChangeBondCommand(canvas.model, canvas, wedge.id,
                              new_style=BondStyle.PLAIN, new_stereo=BondStereo.NONE)
        )
    else:
        _select(canvas, [])
        canvas.bond_items[wedge.id].setSelected(True)
        canvas._sync_selection_from_scene()
        canvas.delete_selection()
    after = _state(canvas)
    (review,) = canvas.stereo_pending_reviews
    assert center in review["component"]
    _assert_undo_redo(canvas, before, after)
    path = _save(canvas, tmp_path / "sin_cuñas.cmsn")
    user.open(path)
    assert user.asked == ["B"]
    reopened = user.open(path, B="keep")
    assert _names(reopened, reopened.stereo_pending_reviews) == []
    assert reopened.stereo_convention == CURRENT


# --- Copiar y pegar ----------------------------------------------------------


def _copy(canvas, atoms) -> None:
    _select(canvas, atoms)
    canvas.copy_to_clipboard()


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("target", ["mismo", "otro"])
def test_r4s2_copy_of_a_pending_molecule_is_pending(target, mode, user, tmp_path) -> None:
    source = user.open(LEGACY, A="reflect")
    _copy(source, _molecule(source, "B"))
    canvas = source if target == "mismo" else ChemusonCanvas()
    before = _state(canvas)
    canvas.paste_from_clipboard()
    after = _state(canvas)
    copies = 2 if target == "mismo" else 1
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"] * copies
    assert canvas.stereo_convention is None
    _assert_undo_redo(canvas, before, after)

    reopened = user.open(_save(canvas, tmp_path / "pegada.cmsn"), B="reflect")
    assert user.asked == ["B"] * copies
    assert reopened.stereo_convention == CURRENT
    for component in _molecules(reopened, "B"):
        graph = _subgraph(reopened, component)
        assert _canonical(independent_smiles(graph)) == _canonical(B)
        outputs = _outputs(graph, mode)
        assert _canonical(outputs["smiles"]) == _canonical(B)
        assert Chem.MolToSmiles(Chem.MolFromMolBlock(outputs["mol"])) == _canonical(B)


@pytest.mark.parametrize("target", ["mismo", "otro"])
def test_r4s2_copy_of_a_resolved_molecule_is_not_pending(target, user, tmp_path) -> None:
    source = user.open(LEGACY, A="reflect")
    _copy(source, _molecule(source, "A"))
    canvas = source if target == "mismo" else user.open(LEGACY, A="reflect")
    canvas.paste_from_clipboard()
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]
    user.open(_save(canvas, tmp_path / "pegada.cmsn"))
    assert user.asked == ["B"]


def test_r4s2_copy_of_a_beta4_molecule_keeps_cip_and_contradiction(user, tmp_path) -> None:
    source = user.open(BETA4_TWO)
    _copy(source, next(c for c in stereo_sync.connected_components(source.model) if 12 in c))
    canvas = ChemusonCanvas()
    before = _state(canvas)
    canvas.paste_from_clipboard()
    after = _state(canvas)
    (center,) = [a for a in canvas.model.atoms.values() if a.stereo_cip]
    assert center.stereo_cip == source.model.atoms[12].stereo_cip
    assert [e["id"] for e in canvas.stereo_pending_contradictions] == [center.id]
    _assert_undo_redo(canvas, before, after)
    user.open(_save(canvas, tmp_path / "pegada.cmsn"))
    assert user.asked == ["B"] and len(user.contradictions) == 1


def test_r4s2_cut_and_paste_moves_the_pending_decision(user) -> None:
    canvas = user.open(LEGACY, A="reflect")
    _select(canvas, _molecule(canvas, "B"))
    canvas.cut_to_clipboard()
    assert canvas.stereo_pending_reviews == []
    canvas.paste_from_clipboard()
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]


def test_r4s2_partial_copy_without_the_wedge_is_not_pending(user) -> None:
    source = user.open(LEGACY, A="reflect")
    model = source.model
    molecule = _molecule(source, "B")
    wedge = next(b for b in model.bonds.values()
                 if b.style == BondStyle.WEDGE and b.a1_id in molecule)
    _copy(source, molecule - {wedge.a2_id})
    canvas = ChemusonCanvas()
    canvas.paste_from_clipboard()
    assert canvas.model.atoms
    assert canvas.stereo_pending_reviews == []
    assert canvas.stereo_convention == CURRENT


def test_r4s2_template_from_a_pending_molecule_is_not_sealed(user, monkeypatch) -> None:
    canvas = user.open(LEGACY, A="reflect")
    sealed = []

    class Library:
        def add_template_from_graph(self, _name, _category, _graph, **options):
            sealed.append(not options.get("stereo_pending", False))

    controller = TemplateController()
    monkeypatch.setattr(controller, "prompt_template_destination", lambda _context: ("x", "y"))
    context = SimpleNamespace(
        parent=None, canvas=canvas, template_library=Library(),
        refresh_template_views=lambda: None, show_status=lambda _message: None,
    )
    for name in ("A", "B"):
        _select(canvas, _molecule(canvas, name))
        controller.on_save_template(context)
    assert sealed == [True, False]


# --- Documentos intermedios con una unión ya hecha ---------------------------


@pytest.mark.parametrize("wedged", [False, True], ids=["ampliación simple", "molécula quiral"])
def test_r4s2_intermediate_document_with_a_joined_pending(wedged, user, tmp_path) -> None:
    """Las versiones intermedias dejaban unir sin decidir."""
    data = json.loads(BRANCH_PENDING.read_text(encoding="utf-8"))
    (review,) = data["stereo_pending"]
    model = data["model"]
    methyl = max(review["component"])
    if wedged:
        other = next(a["id"] for a in model["atoms"] if a["element"] == "C")
    else:
        other = 900
        model["atoms"].append({**model["atoms"][0], "id": other, "x": 900.0, "y": 640.0})
    model["bonds"].append(
        {**model["bonds"][1], "id": 900, "a1_id": methyl, "a2_id": other}
    )
    path = tmp_path / "intermedio.cmsn"
    path.write_text(json.dumps(data), encoding="utf-8")

    canvas = user.open(path, B="reflect", A="reflect")
    assert len(user.asked) == 1
    outside = {a["id"]: (a["x"], a["y"]) for a in model["atoms"]}
    if wedged:
        # No separable: no se refleja nada y la decisión sigue abierta.
        assert {a.id: (a.x, a.y) for a in canvas.model.atoms.values()} == outside
        assert canvas.stereo_pending_reviews
    else:
        assert canvas.stereo_convention == CURRENT
        center = next(b.a1_id for b in canvas.model.bonds.values()
                      if b.style == BondStyle.WEDGE and b.a1_id in review["component"])
        assert canvas.model.atoms[center].stereo_cip == "S"


# --- Gestos y diálogos auténticos --------------------------------------------


def _drag(canvas, start, end) -> None:
    from PyQt6.QtCore import QEvent, QPointF, Qt
    from PyQt6.QtGui import QMouseEvent

    left, none = Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton
    for kind, point, button, buttons, handler in (
        (QEvent.Type.MouseButtonPress, start, left, left, canvas.mousePressEvent),
        (QEvent.Type.MouseMove, end, none, left, canvas.mouseMoveEvent),
        (QEvent.Type.MouseButtonRelease, end, left, none, canvas.mouseReleaseEvent),
    ):
        position = QPointF(canvas.mapFromScene(QPointF(*point)))
        handler(QMouseEvent(kind, position, position, button, buttons,
                            Qt.KeyboardModifier.NoModifier))


def test_r4s2_dragging_a_bond_with_the_mouse_asks_after_the_gesture(user) -> None:
    canvas = user.open(LEGACY, A="reflect")
    canvas.resize(1400, 1000)
    canvas.set_current_tool("tool_bond")
    model = canvas.model
    start, end = (
        (model.atoms[a].x, model.atoms[a].y)
        for a in (_far_atom(canvas, "B"), _far_atom(canvas, "A"))
    )
    before = _state(canvas)
    user.asked, user.answers = [], {"B": "keep"}
    _drag(canvas, start, end)
    assert user.asked == [], "no se abre un diálogo en mitad del gesto"
    assert _state(canvas) == before
    QApplication.processEvents()
    assert user.asked == ["B"]
    _drag(canvas, start, end)
    assert _molecule(canvas, "B") == _molecule(canvas, "A")
    QApplication.processEvents()
    assert user.asked == ["B"]


def test_r4s2_real_dialog_explains_why_the_edit_was_not_applied(monkeypatch) -> None:
    from PyQt6.QtWidgets import QDialog, QLabel, QPushButton

    texts = []

    def press(dialog, label):
        texts.append(" ".join(item.text() for item in dialog.findChildren(QLabel)))
        next(b for b in dialog.findChildren(QPushButton) if b.text().startswith(label)).click()
        return 0

    answers = iter(["La importé", "Decidir", "La importé"])
    monkeypatch.setattr(QDialog, "exec", lambda self: press(self, next(answers)))
    canvas = ChemusonCanvas()
    file_module.FileController().load_file_into_canvas(str(LEGACY), canvas)
    assert _names(canvas, canvas.stereo_pending_reviews) == ["B"]
    assert not any("no se ha aplicado" in text for text in texts)
    assert "¿Cómo se creó esta molécula?" in texts[0]
    _join(canvas, "enlace", "B", "A")
    QApplication.processEvents()
    assert "no se ha aplicado" in texts[-1]
    assert _drawn(canvas, "B") == _canonical(B)
    assert canvas.stereo_convention == CURRENT
