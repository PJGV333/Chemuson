//! La numeración a la vista: la del progenitor, la de cada nivel del nombre y la que se marca a mano.
//!
//! Dos cosas no se pueden romper: lo que se ve encima no cambia el documento, y un número que salió de
//! un nombre no se enseña junto a una molécula que ya no es ésa.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::{export_bytes, App};
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{AtomId, Document, Point, Selection};
use chemuson_render::scene::Color;
use chemuson_render::ObjectRef;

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
    let folder = std::env::temp_dir().join(format!("chemuson-guia-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..6 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn draw(&mut self, smiles: &str) {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().expect("hay documento").editor.document
    }

    /// Los números que se ven encima: el elemento, el número y el nivel, en el orden de los átomos.
    fn seen(&self) -> Vec<(AtomId, String, usize)> {
        let numbers = self.h.app.guide.numbers(self.document(), &self.h.app.prefs.numbers);
        numbers.into_iter().map(|(id, (text, level))| (id, text, level)).collect()
    }

    /// Los números que el documento dibuja de verdad.
    fn painted(&self) -> usize {
        let scene = chemuson_render::build(self.document());
        scene.nodes.iter().filter(|node| matches!(node.object, ObjectRef::Number(_))).count()
    }

    fn png(&mut self, format: &str) -> Vec<u8> {
        let mut out = Vec::new();
        self.h.app.editor(|editor| out = export_bytes(editor, format, 96.0, false, "x").expect("se exporta"));
        out
    }

    /// En qué punto de la ventana está un átomo.
    fn on_screen(&self, id: AtomId) -> egui::Pos2 {
        let atom = self.document().graph().atom(id).expect("existe");
        self.h.at(atom.x, atom.y)
    }

    fn unselect(&mut self) {
        self.h.app.editor(|editor| editor.selection = Default::default());
    }

    fn atoms(&self) -> Vec<AtomId> {
        self.document().graph().atoms().map(|atom| atom.id).collect()
    }
}

/// La molécula del propietario: el carbono del metanol, los dos del etilo, los seis del fenilo y los
/// tres del aminopropilo, cada trozo con su cuenta.
const MAN_01: &str = "OCNC(C)c1ccc(cc1)CCCN";

#[test]
fn every_level_of_the_name_keeps_its_own_numbers() {
    let mut b = bench();
    b.draw(MAN_01);
    b.run("guide.levels");
    let seen = b.seen();
    let of = |level: usize| -> Vec<&str> {
        let mut out: Vec<&str> = seen.iter().filter(|one| one.2 == level).map(|one| one.1.as_str()).collect();
        out.sort();
        out
    };
    assert_eq!(of(0), ["1"]);
    // El nitrógeno de «amino» no lleva número: el nivel está, y vacío.
    assert_eq!(of(1), [""; 0]);
    assert_eq!(of(2), ["1", "2"]);
    assert_eq!(of(3), ["1", "2", "3", "4", "5", "6"]);
    assert_eq!(of(4), ["1", "2", "3"]);
    // Sólo el progenitor, o hasta donde se diga.
    b.h.app.prefs.numbers.depth = 3;
    assert_eq!(b.seen().len(), 3);
    b.run("guide.parent");
    assert_eq!(b.seen().len(), 1);
}

#[test]
fn what_is_seen_on_top_does_not_touch_the_document() {
    let mut b = bench();
    b.draw(MAN_01);
    b.unselect();
    let path = b.folder.join("uno.cmsn");
    b.h.app.tab_mut().expect("hay documento").path = Some(path.clone());
    b.h.key("Ctrl+S");
    b.settle();
    let (saved, drawn, revisions) =
        (std::fs::read(&path).expect("guardado"), b.png("svg"), b.document().revisions());
    let plain = b.h.png();
    let last = b.document().undo_name().map(str::to_owned);
    b.run("guide.levels");
    assert_eq!(b.seen().len(), 12);
    b.settle();
    assert_ne!(b.h.png(), plain, "se tiene que ver");
    assert!(!b.h.app.tab().expect("hay documento").is_modified());
    assert_eq!(b.document().revisions(), revisions);
    assert_eq!(b.document().undo_name(), last.as_deref(), "no entra en el historial");
    assert_eq!(b.png("svg"), drawn, "sin fijarla no se exporta");
    b.h.key("Ctrl+S");
    b.settle();
    assert_eq!(std::fs::read(&path).expect("guardado"), saved);
}

#[test]
fn fixed_numbers_are_part_of_the_drawing() {
    let mut b = bench();
    b.draw(MAN_01);
    b.unselect();
    let bare: Vec<Vec<u8>> = ["svg", "png", "pdf"].map(|format| b.png(format)).into();
    b.run("guide.levels");
    b.run("guide.fix");
    assert!(!b.h.app.guide.on, "lo de encima se quita: ya está en el dibujo");
    assert_eq!(b.painted(), 12);
    for (format, bare) in ["svg", "png", "pdf"].iter().zip(&bare) {
        assert_ne!(&b.png(format), bare, "{format}");
    }
    let svg = String::from_utf8(b.png("svg")).expect("texto");
    assert!(svg.contains("#8e3a80"), "el color del cuarto nivel también se exporta");
    // Un solo paso, de ida y de vuelta.
    b.run("edit.undo");
    assert_eq!((b.painted(), b.document().atom_numbers().len()), (0, 0));
    b.run("edit.redo");
    assert_eq!(b.painted(), 12);
    // Guardar y abrir.
    let path = b.folder.join("fijada.cmsn");
    chemuson_document::save_file(&path, b.document()).expect("se guarda");
    let back = chemuson_document::load_file(&path).expect("se abre");
    assert_eq!(back.atom_numbers(), b.document().atom_numbers());
    assert_eq!(back.number_marks(), b.document().number_marks());
    assert!(back.stale_numbers().is_empty(), "abrir no cambia la molécula");
    // Copiar y pegar la molécula entera se lleva los números; media molécula ya no es la que se numeró.
    b.run("edit.select_all");
    b.run("edit.copy");
    b.run("edit.paste");
    assert_eq!(b.painted(), 24);
    let half: std::collections::BTreeSet<AtomId> = b.atoms().into_iter().take(6).collect();
    let chosen = Selection { atoms: half, ..Selection::default() };
    let part = chemuson_document::Fragment::capture(b.document(), &chosen).expect("se copia");
    assert_eq!(part.document().stale_numbers().len(), part.document().atom_numbers().len());
}

#[test]
fn the_numbers_of_another_molecule_are_not_shown() {
    let mut b = bench();
    b.draw(MAN_01);
    b.unselect();
    b.run("guide.levels");
    b.run("guide.fix");
    b.run("guide.levels");
    let oxygen = b.document().graph().atoms().find(|atom| atom.element == "O").expect("lo lleva").id;
    // Moverla, girarla o deshacer no la cambian.
    b.run("edit.select_all");
    b.h.app.change(|document, chosen| document.translate(chosen, 30.0, -12.0));
    b.h.app.change(|document, chosen| document.rotate(chosen, Point::new(0.0, 0.0), 37.0));
    b.settle();
    assert_eq!((b.painted(), b.seen().len()), (12, 12));
    // Cambiar un átomo, sí: lo fijado deja de verse y lo de encima se rehace.
    b.h.app.change(|document, _| document.edit_atom(oxygen, |atom| atom.element = "S".into()));
    assert_eq!(b.painted(), 0, "esos números eran de otra molécula");
    b.h.frame();
    assert!(b.h.app.guide.read().next().is_none(), "mientras se busca no se enseña lo de antes");
    b.settle();
    let now: Vec<String> =
        b.h.app.guide.read().filter_map(|one| one.name.as_ref()).map(|n| n.text.clone()).collect();
    assert_eq!(now.len(), 1);
    assert!(now[0].contains("methanethiol"), "{now:?}");
    b.run("edit.undo");
    assert_eq!(b.painted(), 12, "al volver la molécula vuelven sus números");
}

#[test]
fn a_custom_numbering_follows_the_clicks() {
    let mut b = bench();
    b.draw("CCO");
    b.unselect();
    let before = b.document().revisions().drawing();
    b.run("view.fit_content");
    b.run("guide.custom");
    let atoms = b.atoms();
    let click = |b: &mut Bench, at: usize| {
        let place = b.on_screen(atoms[at]);
        b.h.click(place);
        b.settle();
    };
    let order = |b: &Bench| -> Vec<String> {
        let seen = b.seen();
        atoms
            .iter()
            .map(|id| seen.iter().find(|one| one.0 == *id).map_or(String::new(), |one| one.1.clone()))
            .collect()
    };
    click(&mut b, 2);
    click(&mut b, 0);
    click(&mut b, 1);
    assert_eq!(order(&b), ["2", "3", "1"]);
    // Pulsar uno numerado lo suelta y los de detrás corren.
    click(&mut b, 2);
    assert_eq!(order(&b), ["1", "2", ""]);
    b.h.key("Backspace");
    b.settle();
    assert_eq!(order(&b), ["1", "", ""]);
    // Escape lo deja como estaba.
    b.h.key("Escape");
    b.settle();
    assert!(!b.h.app.guide.on && b.document().atom_numbers().is_empty());
    b.run("guide.custom");
    click(&mut b, 2);
    click(&mut b, 1);
    b.h.key("Enter");
    b.settle();
    let written: Vec<&str> = b.document().atom_numbers().values().map(String::as_str).collect();
    assert_eq!(written, ["2", "1"]);
    assert!(b.document().number_marks().is_empty(), "no salen del nombre: no caducan con él");
    assert_eq!(b.document().revisions().drawing(), before, "numerar no cambia la molécula");
}

#[test]
fn the_name_and_the_drawing_point_at_each_other() {
    let mut b = bench();
    b.draw(MAN_01);
    b.unselect();
    b.run("view.fit_content");
    b.run("guide.levels");
    let nitrogen = b.document().graph().atoms().rfind(|atom| atom.element == "N").expect("amina").id;
    let place = b.on_screen(nitrogen);
    b.h.move_to(place);
    b.h.frame();
    assert_eq!(b.h.app.guide_lit(), Some("amino"));
    // Y con el ratón fuera, lo seleccionado: la parte más pequeña que lo cuenta entero.
    b.h.move_to(egui::pos2(700.0, 60.0));
    let ring: std::collections::BTreeSet<AtomId> = b.atoms()[5..11].iter().copied().collect();
    b.h.app.editor(|editor| editor.selection = Selection { atoms: ring, ..Selection::default() });
    b.h.frame();
    assert_eq!(b.h.app.guide_lit(), Some("4-(3-aminopropyl)phenyl"));
}

/// Ningún número pisa a otro, ni un rótulo.
#[test]
fn numbers_do_not_cover_each_other() {
    let mut b = bench();
    for smiles in [
        MAN_01,
        "CC(C)Cc1ccc2c(c1)nc(C)c1cc(CC(=O)OCC)ccc12",
        "CC(C)(C)OC(=O)N1CCC(CC1)Nc1ncnc2ccccc12",
        "CC12CCC3C(C1CCC2O)CCC4=CC(=O)CCC34C",
        "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61",
    ] {
        b.draw(smiles);
        b.run("guide.levels");
        let document = b.document();
        let look = &b.h.app.prefs.numbers;
        let tags: Vec<(AtomId, String, Color)> =
            b.seen().into_iter().map(|(id, text, _)| (id, text, Color::BLACK)).collect();
        let nodes = chemuson_render::numbering::nodes(document, &tags, look.size, look.gap);
        assert_eq!(nodes.len(), tags.len());
        for (at, one) in nodes.iter().enumerate() {
            for two in &nodes[at + 1..] {
                let (a, b) = (one.bounds, two.bounds);
                let apart = a.x + a.w <= b.x || b.x + b.w <= a.x || a.y + a.h <= b.y || b.y + b.h <= a.y;
                assert!(apart, "{smiles}: {:?} y {:?}", one.object, two.object);
            }
        }
        b.run("edit.select_all");
        b.run("edit.delete");
        b.run("guide.levels");
    }
}

/// Los números de una hoja, puestos como los pone el lienzo.
fn placed(document: &Document, numbers: &[(AtomId, String, usize)]) -> Vec<chemuson_render::Node> {
    placed_at(document, numbers, 8.0)
}

fn placed_at(
    document: &Document,
    numbers: &[(AtomId, String, usize)],
    size: f64,
) -> Vec<chemuson_render::Node> {
    let ink = chemuson_render::Color::rgb(0, 0, 0);
    let tags: Vec<_> = numbers.iter().map(|(id, text, _)| (*id, text.clone(), ink)).collect();
    chemuson_render::numbering::nodes(document, &tags, size, 0.0)
}

#[test]
fn a_number_stays_off_the_second_line_of_a_double_bond_and_next_to_its_atom() {
    // Un doble cruzado, un triple, unas cuñas y un azúcar: lo que antes se pisaba.
    for smiles in [
        "CC1=C(C=C(C=C1)S(=O)(=O)N(C)C)N=CC2=C(C=CC(=C2)[N+](=O)[O-])O",
        "CN(CC#CCOC)OC",
        "CC(C)[C@@H]1CC2=C(N1)C=C(C=C2)Br",
        "C1=CC(=C(C=C1C(C#N)O)Cl)Cl",
    ] {
        let mut b = bench();
        b.draw(smiles);
        b.run("guide.levels");
        let document = b.document();
        let drawing = chemuson_render::build(document);
        for number in placed(document, &b.seen()) {
            let chemuson_render::ObjectRef::Number(own) = number.object else { panic!("no es un número") };
            let area = number.bounds;
            let center = chemuson_document::Point::new(area.x + area.w / 2.0, area.y + area.h / 2.0);
            // El centro del número, a más de la cuarta parte de su alto de cualquier tinta.
            for node in &drawing.nodes {
                assert!(node.distance(center) > area.h / 4.0, "{smiles}: {own} pisa {:?}", node.object);
            }
            let far = |atom: &chemuson_document::Atom| {
                chemuson_document::Point::new(atom.x, atom.y).distance(center)
            };
            let nearest = document.graph().atoms().min_by(|a, b| far(a).total_cmp(&far(b))).expect("átomos");
            assert_eq!(nearest.id, own, "{smiles}: el número se lee como de otro");
        }
    }
}

#[test]
fn numbers_keep_their_place_when_something_else_is_drawn() {
    let mut b = bench();
    b.draw("OCNC(C)c1ccc(cc1)CCCN");
    b.run("guide.levels");
    let numbers = b.seen();
    let before = placed(b.document(), &numbers);
    let mut document = b.document().clone();
    let right = document.graph().atoms().map(|atom| atom.x).fold(f64::MIN, f64::max);
    let mut other = document.graph().atoms().next().expect("átomos").clone();
    other.x = right + 200.0;
    document.add_atom(other);
    let after = placed(&document, &numbers);
    assert_eq!(before.len(), after.len());
    for (one, other) in before.iter().zip(&after) {
        assert_eq!(one.bounds, other.bounds, "{:?} se ha movido", one.object);
    }
}

/// Dentro de una cuña negra no se toca su contorno, y el número tampoco se lee.
#[test]
fn a_number_does_not_hide_inside_a_wedge() {
    for smiles in ["C1[C@H](C2=C(C=CC(=C2)CO)O[C@@H]1O)C3=CC=CC=C3", "CC([C@H]1C[C@H](C1(C)C)NC(=O)O)N"] {
        let mut b = bench();
        b.draw(smiles);
        b.run("guide.levels");
        let document = b.document();
        let drawing = chemuson_render::build(document);
        for size in [4.0, 8.0, 12.0] {
            for number in placed_at(document, &b.seen(), size) {
                let area = number.bounds;
                let center = chemuson_document::Point::new(area.x + area.w / 2.0, area.y + area.h / 2.0);
                for node in &drawing.nodes {
                    assert!(
                        node.distance(center) > area.h / 4.0,
                        "{smiles} a {size}: pisa {:?}",
                        node.object
                    );
                }
            }
        }
    }
}

/// Cuando el mejor sitio de dos números es el mismo se aparta el que tiene alternativa, aunque llegara antes.
#[test]
fn crowded_numbers_make_room_for_each_other() {
    let cucurbituril = "O=C1N2CN3C(=O)N4CN5C(=O)N6CN7C(=O)N8CN9C(=O)N%10CN1C1C2N2CN%11C(=O)N(CN%12C(=O)N(CN%13C(=O)N(CN%14C(=O)N(CN1C2=O)C%10C9%14)C8C7%13)C6C5%12)C4C3%11";
    let mut b = bench();
    b.draw(cucurbituril);
    b.run("guide.levels");
    let numbers = b.seen();
    assert!(numbers.len() >= 50, "{}", numbers.len());
    for size in [8.0, 10.0] {
        let nodes = placed_at(b.document(), &numbers, size);
        for (at, one) in nodes.iter().enumerate() {
            for two in &nodes[at + 1..] {
                let (a, b) = (one.bounds, two.bounds);
                let apart = a.x + a.w <= b.x || b.x + b.w <= a.x || a.y + a.h <= b.y || b.y + b.h <= a.y;
                assert!(apart, "a {size}: {:?} y {:?}", one.object, two.object);
            }
        }
    }
}

/// «10a^{1}» se dibuja con su superíndice y no con sus llaves.
#[test]
fn an_interior_locant_is_written_with_its_superscript() {
    let mut document = Document::new();
    let atom = document.add_atom(chemuson_document::Atom::new("C", 0.0, 0.0));
    let wide = |text: &str| {
        let nodes =
            chemuson_render::numbering::nodes(&document, &[(atom, text.into(), Color::BLACK)], 8.0, 0.0);
        nodes[0].bounds
    };
    let (plain, raised) = (wide("10a"), wide("10a^{1}"));
    assert!(raised.w > plain.w && raised.w < wide("10a1").w, "{plain:?} {raised:?}");
    assert!(raised.h > plain.h, "el índice sube");
}
