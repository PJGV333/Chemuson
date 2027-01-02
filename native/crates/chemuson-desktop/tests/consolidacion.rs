//! Lo que una persona hace con el editor, por las mismas órdenes, y lo que la molécula sigue siendo
//! después. Cada gesto se comprueba igual: configuración, SMILES, deshacer, rehacer, guardar y abrir.

#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::Arc;

use chemuson_chemistry::{formats, worker, Cancel, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::templates;
use chemuson_document::{
    perception, Atom, AtomId, Bond, BondId, BondStereo, BondStyle, Document, Point, Selection,
};
use chemuson_editor::tool::{
    BondSpec, ChargeMode, Placement, RingSpec, Symbol, Tool, ARROWS, BONDS, BRACKETS,
};
use chemuson_render::{diagram, orbital};
use egui::vec2;

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-consolida-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let mut b = Bench { h: Harness::new(app, 1600.0, 900.0, 1.0), folder };
    b.run("file.new");
    b
}

/// Todo lo que el dibujo dice: lo que lee el CPE y lo que se copiaría.
#[derive(Clone, Debug, PartialEq)]
struct Said {
    letters: Vec<String>,
    smiles: String,
}

type Places = Vec<(AtomId, i64, i64)>;

fn letters(document: &Document) -> Vec<String> {
    let graph = document.graph();
    let m = perception::structural(graph);
    let mut out: Vec<String> = perception::assign(graph, &m, 0)
        .iter()
        .filter(|a| a.hand.is_some() || a.side.is_some() || a.turn.is_some())
        .map(|a| format!("{:?}{:?}{:?}", a.hand, a.side, a.turn))
        .collect();
    out.sort();
    out
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn insert(&mut self, text: &str) -> Vec<AtomId> {
        let before = self.ids();
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
        self.ids().into_iter().filter(|id| !before.contains(id)).collect()
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().unwrap().editor.document
    }

    fn ids(&self) -> Vec<AtomId> {
        self.document().graph().atoms().map(|a| a.id).collect()
    }

    fn places(&self) -> Places {
        let at = |v: f64| (v * 100.0).round() as i64;
        self.document().graph().atoms().map(|a| (a.id, at(a.x), at(a.y))).collect()
    }

    fn select(&mut self, atoms: &[AtomId]) {
        let atoms = atoms.iter().copied().collect();
        self.h.app.editor(|e| e.select(Selection { atoms, ..Selection::default() }));
        self.settle();
    }

    fn select_bond(&mut self, bond: BondId) {
        self.h.app.editor(|e| e.select(Selection { bonds: [bond].into(), ..Selection::default() }));
        self.settle();
    }

    fn said(&mut self) -> Said {
        let kept = self.h.app.tab().unwrap().editor.selection.clone();
        self.h.app.editor(|e| e.select(Selection::default()));
        self.run("copy.smi");
        let smiles = self.h.app.clip_text().unwrap_or_default().trim().to_owned();
        self.h.app.editor(|e| e.select(kept));
        Said { letters: letters(self.document()), smiles }
    }

    fn at(&self, atom: AtomId) -> egui::Pos2 {
        let atom = self.document().graph().atom(atom).unwrap();
        self.h.at(atom.x, atom.y)
    }

    fn tool(&mut self, tool: Tool) {
        self.h.app.set_tool(tool);
        self.settle();
    }

    /// Un gesto entero. Devuelve lo que decía antes y lo que dice después, y comprueba que
    /// deshacer, rehacer, guardar y abrir no pierden nada por el camino.
    fn gesture(&mut self, name: &str, act: impl FnOnce(&mut Bench)) -> (Said, Said) {
        let (before, from) = (self.said(), self.places());
        act(self);
        self.settle();
        let (after, to) = (self.said(), self.places());
        if to != from || after != before {
            self.run("edit.undo");
            assert_eq!(self.places(), from, "{name}: deshacer no devuelve el dibujo");
            assert_eq!(self.said(), before, "{name}: deshacer no devuelve la molécula");
            self.run("edit.redo");
            assert_eq!(self.places(), to, "{name}: rehacer no repite el dibujo");
            assert_eq!(self.said(), after, "{name}: rehacer no repite la molécula");
        }
        let path = self.folder.join("vuelta.cmsn");
        chemuson_document::save_file(&path, self.document()).unwrap();
        let again = chemuson_document::load_file(&path).unwrap();
        assert_eq!(letters(&again), after.letters, "{name}: guardar y abrir cambia la molécula");
        assert_eq!(again.graph().atoms().count(), to.len(), "{name}: guardar y abrir pierde átomos");
        (before, after)
    }

    /// Un gesto que coloca y no debe cambiar qué molécula es.
    fn keeps(&mut self, name: &str, act: impl FnOnce(&mut Bench)) -> bool {
        let from = self.places();
        let (before, after) = self.gesture(name, act);
        assert_eq!(before, after, "{name}: la molécula ha cambiado");
        self.places() != from
    }
}

const CHIRAL: &str = "C[C@H](O)[C@@H](N)C(=O)O";
const ORDERS: [&str; 6] = [
    "arrange.align_left",
    "arrange.align_center",
    "arrange.align_right",
    "arrange.align_top",
    "arrange.align_middle",
    "arrange.align_bottom",
];
const TURNS: [&str; 4] = ["arrange.left_90", "arrange.right_90", "arrange.flip_h", "arrange.flip_v"];

/// A y B: alinear y repartir moléculas enteras las mueve y no las cambia.
#[test]
fn whole_molecules_are_aligned_and_distributed_without_changing() {
    let mut b = bench();
    for (n, smiles) in [CHIRAL, "C/C=C\\C[C@@H](F)Cl", "C[C@@H]1CCCC[C@H]1O", "CC=[C@]=CC"].iter().enumerate()
    {
        let new = b.insert(smiles);
        b.select(&new);
        // En escalera y sin compartir ni fila ni columna: juntas se montarían al alinearlas.
        for _ in 0..n * 20 {
            b.h.key("Shift+Down");
            b.h.key("Shift+Right");
        }
    }
    for order in ORDERS.iter().chain(&["arrange.distribute_h", "arrange.distribute_v"]) {
        b.run("edit.select_all");
        assert!(b.keeps(order, |b| b.run(order)), "{order}: no ha hecho nada");
        b.run("edit.undo");
    }
}

/// A: con trozos sueltos de una molécula, o se hace sin cambiarla o no se hace.
#[test]
fn pieces_of_a_molecule_are_never_arranged_into_another_one() {
    for smiles in [CHIRAL, "C/C=C\\CC", "C/C=C/C=C\\C", "O[C@H]1CC[C@@H](N)CC1", "CC=[C@]=CC"] {
        let mut b = bench();
        let ids = b.insert(smiles);
        let (first, last) = (ids[0], *ids.last().unwrap());
        for order in ORDERS.iter().chain(&TURNS) {
            for piece in [&[first, last][..], &[first], &ids[..2], &ids[ids.len() - 2..], &ids[..3]] {
                b.select(piece);
                b.keeps(&format!("{smiles} {order}"), |b| b.run(order));
            }
        }
    }
}

#[test]
fn turning_mirroring_and_moving_the_whole_drawing_keep_it() {
    for smiles in [CHIRAL, "C/C=C\\C[C@@H](F)Cl", "CC=[C@]=CC", "C[S@](=O)c1ccccc1"] {
        let mut b = bench();
        b.insert(smiles);
        b.run("edit.select_all");
        for order in TURNS {
            assert!(b.keeps(&format!("{smiles} {order}"), |b| b.run(order)));
        }
        assert!(b.keeps("flechas", |b| b.h.key("Shift+Right")));
        b.run("edit.select_all");
        let first = b.ids()[0];
        let from = b.at(first);
        assert!(b.keeps("arrastrar", |b| b.h.drag(&[from, from + vec2(40.0, 25.0)])));
    }
}

/// La rama gira, se refleja o se coloca; lo que cuelga de ella sigue siendo lo mismo.
#[test]
fn branches_turn_without_changing_the_molecule() {
    for smiles in [CHIRAL, "C/C=C\\C[C@@H](F)CC", "CC(C)[C@H](O)c1ccccc1"] {
        let mut b = bench();
        b.insert(smiles);
        let bonds: Vec<BondId> = b.document().graph().bonds().map(|bond| bond.id).collect();
        let mut moved = 0;
        for order in ["branch.left", "branch.right", "branch.invert", "branch.arrange"] {
            for bond in &bonds {
                b.select_bond(*bond);
                moved += usize::from(b.keeps(&format!("{smiles} {order}"), |b| b.run(order)));
            }
        }
        assert!(moved > 0, "{smiles}: ninguna rama ha girado");
    }
}

fn template(name: &str) -> Placement {
    let found = templates::included().iter().find(|t| t.name == name).expect(name);
    Placement { name: name.into(), fragment: (*found.fragment).clone(), once: true }
}

fn projection(name: &str) -> Bench {
    let mut b = bench();
    b.tool(Tool::Place(Arc::new(template(name))));
    let at = b.h.at(300.0, 300.0);
    b.h.click(at);
    b.settle();
    assert!(!b.ids().is_empty(), "{name}: no se ha colocado");
    b
}

/// C y D: inclinar y reflejar proyecciones. Un reflejo de Fischer sería su enantiómero.
#[test]
fn projections_are_not_turned_into_their_mirror_image() {
    for name in ["α-D-Glucosa, Haworth", "β-D-Glucosa, Haworth", "D-Glucosa, Fischer"] {
        let mut b = projection(name);
        let said = b.said();
        assert!(said.smiles.matches('@').count() >= 4, "{name}: {said:?}");
        for order in TURNS {
            b.run("edit.select_all");
            b.keeps(&format!("{name} {order}"), |b| b.run(order));
        }
        let first = b.ids()[0];
        b.tool(Tool::Tilt);
        for way in [vec2(60.0, 0.0), vec2(0.0, 80.0), vec2(-90.0, 50.0)] {
            let from = b.at(first);
            b.keeps(&format!("{name} inclinar"), |b| b.h.drag(&[from, from + way]));
        }
    }
}

#[test]
fn a_drawn_molecule_is_tilted_and_stays_itself() {
    for smiles in [CHIRAL, "C/C=C\\C[C@@H](F)Cl", "C[C@@H]1CCCC[C@H]1O"] {
        let mut b = bench();
        let first = b.insert(smiles)[0];
        b.h.app.editor(|e| e.select(Selection::default()));
        b.tool(Tool::Tilt);
        for way in [vec2(60.0, 0.0), vec2(0.0, 80.0), vec2(-90.0, 50.0)] {
            let from = b.at(first);
            b.keeps(&format!("{smiles} inclinar"), |b| b.h.drag(&[from, from + way]));
        }
    }
}

/// E: arrastrar un grupo al otro lado sí puede cambiar la molécula. Entonces se dice.
#[test]
fn moving_a_part_across_says_that_it_changed_the_molecule() {
    let mut b = bench();
    let ids = b.insert("C/C=C\\C");
    let (a, z) = (ids[1], ids[2]);
    let (p, q, r) = (b.at(a), b.at(z), b.at(ids[3]));
    // El reflejo del último carbono sobre la recta del doble enlace.
    let (d, v) = ((q - p).normalized(), r - p);
    let mirrored = p + d * (2.0 * v.dot(d)) - v;
    b.h.app.editor(|e| e.select(Selection::default()));
    let mut said = String::new();
    let (before, after) = b.gesture("cruzar", |b| {
        b.h.drag(&[r, mirrored]);
        b.h.frame();
        said = b.h.app.toast.as_ref().map(|toast| toast.text.clone()).unwrap_or_default();
    });
    assert_ne!(before.letters, after.letters);
    assert_ne!(before.smiles, after.smiles);
    assert!(said.contains("ha cambiado una configuración"), "no se avisa: {said}");
}

/// F, G y H: la copia es otra molécula: cambiarla no toca el original, ni aquí ni en otra hoja.
#[test]
fn copies_are_independent_of_what_they_were_copied_from() {
    let mut b = bench();
    let ids = b.insert(CHIRAL);
    let original = b.said();
    b.run("edit.select_all");
    b.run("edit.duplicate");
    let copy: Vec<AtomId> = b.ids().into_iter().filter(|id| !ids.contains(id)).collect();
    assert_eq!(copy.len(), ids.len());
    let doubled = b.said();
    assert_eq!(doubled.letters.len(), 2 * original.letters.len());
    let first: Places = b.places().into_iter().filter(|p| ids.contains(&p.0)).collect();
    // En la copia se da la vuelta a una cuña: cambia ella y sólo ella.
    let wedge = b.document().graph().bonds().find(|bond| {
        copy.contains(&bond.a1_id) && matches!(bond.style, BondStyle::Wedge | BondStyle::Hashed)
    });
    let (wedge, style) = wedge.map(|w| (w.id, w.style)).unwrap();
    b.gesture("cuña de la copia", |b| {
        let spec = if style == BondStyle::Wedge {
            BondSpec::styled(BondStyle::Hashed, BondStereo::Down)
        } else {
            BondSpec::styled(BondStyle::Wedge, BondStereo::Up)
        };
        b.h.app.change(|d, _| chemuson_editor::drawing::restyle(d, wedge, &spec, None));
    });
    let changed = b.said();
    assert_ne!(changed.letters, doubled.letters);
    b.select(&copy);
    b.run("edit.cut");
    assert_eq!(b.places(), first);
    // En otra hoja, y movida después de pegarla.
    b.run("file.new");
    b.run("edit.paste");
    b.run("tab.previous");
    assert_eq!(b.said(), original, "el original ha cambiado");
    b.run("tab.next");
    let pasted = b.said();
    assert_eq!(pasted.letters.len(), original.letters.len());
    assert_ne!(pasted, original);
    b.run("edit.select_all");
    assert!(b.keeps("mover lo pegado", |b| b.h.key("Shift+Left")));
}

/// K: una plantilla junto a lo que ya hay no lo toca; sobre un átomo, se une con un enlace.
#[test]
fn a_template_touches_only_what_it_is_joined_to() {
    let mut b = bench();
    let ids = b.insert(CHIRAL);
    let before = b.places();
    let old = b.said();
    b.tool(Tool::Place(Arc::new(template("Ciclohexano en silla"))));
    let beside = b.at(*ids.last().unwrap()) + vec2(12.0, 90.0);
    b.gesture("plantilla al lado", |b| b.h.click(beside));
    assert_eq!(&b.places()[..ids.len()], &before[..], "lo que había se ha movido");
    assert_eq!(b.said().letters, old.letters);
    assert_eq!(b.document().graph().component(ids[0]).len(), ids.len(), "se ha unido sin pedirlo");
    b.run("edit.undo");
    b.tool(Tool::Place(Arc::new(template("Ciclohexano en silla"))));
    let on = b.at(ids[0]);
    b.gesture("plantilla en un átomo", |b| b.h.click(on));
    assert_eq!(b.document().graph().component(ids[0]).len(), ids.len() + 6);
    assert!(b.document().graph().valence_issues().is_empty(), "{:?}", b.document().graph().valence_issues());
}

/// L: un anillo sobre cada enlace de un heterociclo no deja valencias imposibles.
#[test]
fn rings_fused_to_a_heterocycle_keep_its_valences() {
    for smiles in ["c1ccncc1", "c1cc[nH]c1", "c1ccoc1", "C1CCNCC1"] {
        for size in [5, 6] {
            for aromatic in [false, true] {
                let mut b = bench();
                b.insert(smiles);
                let bonds: Vec<BondId> = b.document().graph().bonds().map(|x| x.id).collect();
                for bond in bonds {
                    let atoms = b.ids().len();
                    b.h.app.options.ring = RingSpec { size, aromatic };
                    b.tool(Tool::Ring);
                    let at = {
                        let graph = b.document().graph();
                        let x = graph.bond(bond).unwrap();
                        b.at(x.a1_id) + (b.at(x.a2_id) - b.at(x.a1_id)) * 0.5
                    };
                    b.gesture("fusionar", |b| b.h.click(at));
                    assert!(b.ids().len() > atoms, "{smiles} {size} {aromatic} {bond}: no se ha fusionado");
                    // Un N piridínico o un O de furano no admiten otro anillo sin carga, y un anillo
                    // aromático con un número impar de carbonos no se reparte en dobles. Se dibuja
                    // lo pedido y se avisa; en lo demás no puede sobrar nada.
                    let bad = b.document().graph().valence_issues();
                    let known = aromatic || matches!(smiles, "c1ccncc1" | "c1ccoc1");
                    assert!(known || bad.is_empty(), "{smiles} {size} {aromatic}: {bad:?}");
                    if bad.is_empty() {
                        assert!(!b.said().smiles.is_empty(), "{smiles} {size} {aromatic}: no se lee");
                    }
                    b.run("edit.undo");
                }
            }
        }
    }
}

/// M: quitar un enlace de un aromático deja otra molécula que se puede leer.
#[test]
fn bonds_leave_a_polycycle_one_by_one() {
    let mut b = bench();
    b.insert("c1ccc2cc3ccccc3cc2c1");
    let bonds: Vec<BondId> = b.document().graph().bonds().map(|x| x.id).collect();
    for bond in bonds {
        b.select_bond(bond);
        let (before, after) = b.gesture("borrar enlace", |b| b.run("edit.delete"));
        assert_ne!(before.smiles, after.smiles);
        assert!(!after.smiles.is_empty(), "no se lee después de borrar");
        assert!(b.document().graph().valence_issues().is_empty());
        b.run("edit.undo");
    }
}

/// Las herramientas que se usan con un clic sobre un átomo, y lo que cada una declara.
#[test]
fn each_drawing_tool_does_what_it_says_and_is_undone() {
    let mut b = bench();
    let ids = b.insert("CCC");
    let end = ids[2];
    let mut on = |tool: Tool, element: &str| {
        b.h.app.options.element = element.into();
        b.tool(tool.clone());
        let at = b.at(end);
        let (_, after) = b.gesture(&format!("{tool:?}"), |b| b.h.click(at));
        let marks = b.document().annotations().len();
        b.run("edit.undo");
        (after.smiles, marks)
    };
    assert_eq!(on(Tool::Atom, "N").0, "CCN");
    assert_eq!(on(Tool::Charge(ChargeMode::Plus), "C").0, "[CH2+]CC");
    assert_eq!(on(Tool::Charge(ChargeMode::Minus), "C").0, "[CH2-]CC");
    assert_eq!(on(Tool::Symbol(Symbol::Radical), "C").0, "[CH2]CC");
    assert_eq!(on(Tool::Erase, "C").0, "CC");
    for quiet in [Symbol::LonePair, Symbol::PartialPlus, Symbol::PartialMinus] {
        assert_eq!(on(Tool::Symbol(quiet), "C").0, "CCC", "{quiet:?}");
    }
    let (smiles, marks) = on(Tool::Wavy, "C");
    assert_eq!((smiles.as_str(), marks), ("CCC", 1));
    assert_eq!(on(Tool::Sphere, "C").0, "CCC");
}

/// Cada estilo, con la herramienta y un clic en el enlace.
#[test]
fn every_bond_style_is_drawn_read_and_undone() {
    for (spec, name) in BONDS {
        let mut b = bench();
        b.insert("CC");
        b.h.app.options.bond = spec;
        b.tool(Tool::Bond);
        let ids = b.ids();
        let middle = b.at(ids[0]) + (b.at(ids[1]) - b.at(ids[0])) * 0.5;
        let (_, after) = b.gesture(name, |b| b.h.click(middle));
        let smiles = match (spec.style, spec.order, spec.cycles) {
            // Un clic con el sencillo recorre los órdenes.
            (BondStyle::Plain, 1, true) | (BondStyle::Plain, 2, _) => "C=C",
            (BondStyle::Plain, 3, _) => "C#C",
            // Un puente de hidrógeno no une los trozos.
            (BondStyle::Interaction, ..) => "C.C",
            (BondStyle::Coordination, ..) => "C<-C",
            _ => "CC",
        };
        let style = b.document().graph().bonds().next().unwrap().style;
        assert_eq!(style, spec.style, "{name}");
        assert_eq!(after.smiles, smiles, "{name}");
    }
}

/// Lo que acompaña a la molécula se dibuja, se deshace y no la cambia.
#[test]
fn what_goes_with_a_molecule_never_changes_it() {
    let mut b = bench();
    b.insert(CHIRAL);
    let arrows = ARROWS.iter().map(|(kind, _)| Tool::Arrow((*kind).into()));
    let brackets = BRACKETS.iter().map(|(kind, _)| Tool::Bracket((*kind).into()));
    let orbitals =
        orbital::PALETTE.iter().flat_map(|row| row.iter()).map(|kind| Tool::Orbital((*kind).into()));
    let energies = diagram::PRESETS.iter().map(|preset| Tool::Energy(preset.kind.into()));
    let tools: Vec<Tool> = arrows.chain(brackets).chain(orbitals).chain(energies).collect();
    for tool in tools {
        let name = format!("{tool:?}");
        let before = b.document().annotations().len();
        b.tool(tool);
        let (one, two) = (b.h.at(120.0, 120.0), b.h.at(220.0, 180.0));
        b.keeps(&name, |b| {
            b.h.drag(&[one, two]);
            // Las de curva se terminan con otro clic.
            if b.h.app.tab().unwrap().editor.is_busy() {
                b.h.click(two + vec2(10.0, 30.0));
            }
        });
        assert!(b.document().annotations().len() > before, "{name}: no ha dibujado nada");
        b.run("edit.undo");
        assert_eq!(b.document().annotations().len(), before, "{name}: no se deshace");
    }
}

/// I y J: con el análisis y el visor abiertos, lo que enseñan sigue al dibujo, también al deshacer.
#[test]
fn the_analysis_and_the_viewer_follow_every_step() {
    let mut b = bench();
    let ids = b.insert(CHIRAL);
    let shown = |b: &mut Bench| {
        // Con algo elegido, el panel habla de lo elegido.
        b.h.app.editor(|e| e.select(Selection::default()));
        b.settle();
        assert_eq!(b.h.app.analysis_freshness(), chemuson_desktop::analysis::Freshness::Current);
        let result = b.h.app.analysis.result().expect("hay análisis").as_ref().expect("sin error");
        result["smiles"].as_str().unwrap_or_default().to_owned()
    };
    b.run("panel.analysis");
    let first = shown(&mut b);
    let (_, after) = b.gesture("quitar", |b| {
        b.select(&ids[ids.len() - 1..]);
        b.run("edit.delete");
    });
    assert_ne!(shown(&mut b), first);
    assert_eq!(shown(&mut b), after.smiles);
    b.run("edit.undo");
    assert_eq!(shown(&mut b), first);
    b.run("panel.model");
    b.settle();
    assert!(b.h.app.model_is_current());
    let places = b.places();
    b.select(&ids[ids.len() - 1..]);
    b.run("edit.delete");
    b.run("edit.undo");
    b.settle();
    assert_eq!(b.places(), places);
    assert!(b.h.app.model_is_current(), "el visor se ha quedado con otro dibujo");
}

/// O: con cientos de átomos, todo lo anterior sigue siendo verdad.
#[test]
fn hundreds_of_atoms_are_arranged_without_changing() {
    let mut b = bench();
    for _ in 0..12 {
        b.insert("C[C@@H]1CC[C@H]2[C@@H](C1)OC(=O)[C@H](N)CC2/C=C\\C[C@@H](F)Cl");
    }
    assert!(b.ids().len() > 200);
    for order in ["arrange.align_left", "arrange.distribute_v", "arrange.flip_h", "arrange.right_90"] {
        b.run("edit.select_all");
        b.keeps(order, |b| b.run(order));
    }
}

/// Escalar por el diálogo y por la esquina: toda la molécula sí, media sin cambiarla.
#[test]
fn scaling_keeps_the_molecule() {
    let mut b = bench();
    let ids = b.insert(CHIRAL);
    for (piece, factor) in [(&ids[..], 2.0), (&ids[..], 0.5), (&ids[..3], 1.8), (&ids[2..5], 0.4)] {
        b.select(piece);
        let center = Point::new(0.0, 0.0);
        b.keeps("escala", |b| {
            b.h.app.attempt(|d, s| {
                let bounds = chemuson_editor::transform::skeleton_bounds(d, s).map_or(center, |r| r.center());
                chemuson_editor::transform::keeping(d, "Cambiar tamaño", |d| {
                    chemuson_editor::transform::scale(d, s, bounds, factor, false);
                    true
                })
            });
        });
    }
}

/// D-glucopiranosa: C1 es S en la α y R en la β; C2 R, C3 S, C4 S y C5 R en las dos.
#[test]
fn a_haworth_ring_reads_like_the_book() {
    for (beta, anomer) in [(false, "S"), (true, "R")] {
        let mut d = Document::new();
        d.begin("Glucosa");
        chemuson_editor::projections::glucose(&mut d, beta, 40.0);
        // «CH2OH» es una abreviatura: el CPE no la abre, así que se escribe entera.
        let group = d.graph().atoms().find(|a| a.element == "CH2OH").map(|a| (a.id, a.x, a.y)).unwrap();
        chemuson_editor::drawing::relabel(&mut d, group.0, "C", false);
        let oxygen =
            chemuson_editor::drawing::add_atom(&mut d, "O", Point::new(group.1 + 30.0, group.2 - 20.0));
        d.add_bond(Bond::new(group.0, oxygen));
        d.commit();
        let graph = d.graph();
        let m = perception::structural(graph);
        let mut hands: Vec<(AtomId, &str)> = perception::assign(graph, &m, 0)
            .iter()
            .filter_map(|a| Some((m.atom_id(a.site.atom), a.hand?.letter())))
            .collect();
        hands.sort_unstable();
        let hands: Vec<&str> = hands.into_iter().map(|(_, hand)| hand).collect();
        assert_eq!(hands, [anomer, "R", "S", "S", "R"], "β: {beta}");
    }
}

/// Un puente de hidrógeno no es un enlace, y quien acepta un par no pierde hidrógenos por ello.
#[test]
fn weak_and_dative_bonds_count_what_the_sheet_shows() {
    let service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    for (one, two, style, smiles, formula) in [
        ("O", "O", BondStyle::Interaction, "O.O", "H4O2"),
        ("N", "O", BondStyle::Interaction, "N.O", "H5NO"),
        ("N", "B", BondStyle::Coordination, "[BH3-][NH3+]", "H6BN"),
        ("N", "Zn", BondStyle::Coordination, "[NH3]->[Zn]", "H3NZn"),
        // Con un metal, la línea de puntos es un ligando, y el amoniaco sigue teniendo los tres hidrógenos que se ven.
        ("N", "Pd", BondStyle::Interaction, "[NH3]->[Pd]", "H3NPd"),
    ] {
        let mut d = Document::new();
        d.begin("Dos átomos");
        let a = d.add_atom(Atom::new(one, 0.0, 0.0));
        let b = d.add_atom(Atom::new(two, 40.0, 0.0));
        d.add_bond(Bond { style, ..Bond::new(a, b) });
        d.commit();
        let read = formats::summary(&service, d.graph(), &Cancel::default()).unwrap();
        assert_eq!(read["formula"], formula, "{one}{two}");
        assert_eq!(formats::to_smiles(&service, d.graph()).unwrap(), smiles);
    }
    // El ion que aloja un anfitrión no está unido a él, y no le quita nada.
    let mut hosted = formats::from_smiles(&service, "C1COCCOCCO1.[K+]").unwrap();
    let free = formats::summary(&service, &hosted, &Cancel::default()).unwrap();
    let potassium = hosted.atoms().find(|atom| atom.element == "K").unwrap().id;
    let oxygens: Vec<AtomId> =
        hosted.atoms().filter(|atom| atom.element == "O").map(|atom| atom.id).collect();
    for oxygen in oxygens {
        hosted.put_bond(Bond { style: BondStyle::Interaction, ..Bond::new(oxygen, potassium) }).unwrap();
    }
    let held = formats::summary(&service, &hosted, &Cancel::default()).unwrap();
    for what in ["formula", "charge", "smiles", "inchi", "exact_mass"] {
        assert_eq!(held[what], free[what], "{what}");
    }
    // El eterato de trifluoruro de boro, que con la flecha no se podía ni leer.
    let mut d = Document::new();
    d.begin("Eterato");
    let boron = d.add_atom(Atom::new("B", 0.0, 0.0));
    for (x, y) in [(0.0, 40.0), (0.0, -40.0), (40.0, 0.0)] {
        let fluorine = d.add_atom(Atom::new("F", x, y));
        d.add_bond(Bond::new(boron, fluorine));
    }
    let oxygen = d.add_atom(Atom::new("O", -40.0, 0.0));
    for y in [35.0, -35.0] {
        let carbon = d.add_atom(Atom::new("C", -60.0, y));
        d.add_bond(Bond::new(oxygen, carbon));
    }
    d.add_bond(Bond { style: BondStyle::Coordination, ..Bond::new(oxygen, boron) });
    d.commit();
    let read = formats::summary(&service, d.graph(), &Cancel::default()).unwrap();
    assert_eq!(read["formula"], "C2H6BF3O");
}

/// Limpiar dos moléculas unidas por un puente de hidrógeno no las monta ni las aleja.
#[test]
fn cleaning_keeps_a_hydrogen_bond_between_two_molecules() {
    let mut b = bench();
    let one = b.insert("CC(=O)O");
    let two = b.insert("CC(N)=O");
    b.select(&two);
    for _ in 0..12 {
        b.h.key("Shift+Down");
    }
    let (from, to) = (one[3], two[2]);
    b.h.app.change(|d, _| {
        d.begin("Puente");
        d.add_bond(Bond { style: BondStyle::Interaction, ..Bond::new(from, to) });
        d.commit();
    });
    b.run("edit.select_all");
    let far = |b: &Bench| b.at(from).distance(b.at(to));
    b.keeps("limpiar", |b| b.run("structure.clean"));
    b.keeps("limpiar otra vez", |b| b.run("structure.clean"));
    assert!((20.0..200.0).contains(&far(&b)), "{}", far(&b));
}

/// Lo que se une a un metal con puntos o con flecha lleva en la fórmula los hidrógenos que enseña la hoja, ni
/// uno más: un «Cl» unido así es un cloruro y no cloruro de hidrógeno.
#[test]
fn a_ligand_counts_the_hydrogens_the_sheet_shows() {
    let service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let mut wrong = Vec::new();
    for style in [BondStyle::Interaction, BondStyle::Coordination] {
        for donor in ["F", "Cl", "Br", "I", "O", "S", "Se", "Te", "N", "P", "As", "Sb"] {
            for (methyls, metals) in [(0, 1), (1, 1), (2, 1), (3, 1), (0, 2), (1, 2)] {
                let most = match donor {
                    "F" | "Cl" | "Br" | "I" => 0,
                    "O" | "S" | "Se" | "Te" => 2,
                    _ => 3,
                };
                // A un «Se» con huecos la hoja no le pone hidrógenos y la fórmula sí, haya metal o no.
                let gaps = matches!(donor, "Se" | "Te" | "As" | "Sb") && methyls < most;
                if methyls > most || gaps {
                    continue;
                }
                let mut d = Document::new();
                d.begin("Un ligando");
                let center = d.add_atom(Atom::new(donor, 0.0, 0.0));
                for at in 0..methyls {
                    let methyl = d.add_atom(Atom::new("C", -40.0, 40.0 * f64::from(at - 1)));
                    d.add_bond(Bond::new(center, methyl));
                }
                for at in 0..metals {
                    let metal = d.add_atom(Atom::new("Pd", 40.0, 40.0 * f64::from(at)));
                    d.add_bond(Bond { style, donor_atom_id: Some(center), ..Bond::new(center, metal) });
                }
                d.commit();
                let shown: i32 = d.graph().atoms().map(|atom| d.graph().total_hydrogens(atom.id)).sum();
                let told = match formats::summary(&service, d.graph(), &Cancel::default()) {
                    Ok(read) => read["formula"].as_str().unwrap_or_default().to_owned(),
                    Err(error) => format!("{error:?}"),
                };
                let counted = told.split_once('H').map_or(0, |(_, rest)| {
                    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
                    digits.parse().unwrap_or(1)
                });
                if counted != shown {
                    wrong.push(format!(
                        "{style:?} {donor} {methyls}·CH3 {metals}·Pd: {told}, y la hoja, {shown} H"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
