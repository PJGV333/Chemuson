//! Las tres numeraciones: la gráfica, la química y la que se escribe a mano.
//!
//! La gráfica es por posición y no es la de la IUPAC; la química la da el
//! motor de nombres; la propia la escribe quien dibuja. Las tres se guardan
//! en el documento cuando se usan, se copian con lo copiado y se deshacen.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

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
    let folder = std::env::temp_dir().join(format!("chemuson-numeracion-{}-{id}", std::process::id()));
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

    /// Cuántos números pinta el dibujo ahora mismo.
    fn painted(&mut self) -> usize {
        let document = &self.h.app.tab().expect("hay documento").editor.document;
        chemuson_render::build(document)
            .nodes
            .iter()
            .filter(|node| matches!(node.object, chemuson_render::ObjectRef::Number(_)))
            .count()
    }

    /// El SVG de lo dibujado, que es lo que se exporta.
    fn exported(&mut self) -> String {
        let document = &self.h.app.tab().expect("hay documento").editor.document;
        let scene = chemuson_render::build(document);
        let area = scene.bounds().expect("algo ocupa");
        chemuson_render::svg::write(&scene, area, None)
    }

    /// Número escrito de cada átomo, por elemento.
    fn written(&mut self) -> Vec<(String, String)> {
        let mut out = Vec::new();
        self.h.app.editor(|editor| {
            let document = &editor.document;
            for (id, number) in document.atom_numbers() {
                let element = document.graph().atom(*id).map(|a| a.element.clone()).unwrap_or_default();
                out.push((element, number.clone()));
            }
        });
        out.sort();
        out
    }
}

#[test]
fn numbering_by_the_name_puts_the_nitrogen_first() {
    let mut b = bench();
    b.draw("c1ccncc1");
    assert!(b.written().is_empty(), "la piridina no empieza con números escritos");
    b.run("number.chemical");
    // En la piridina el nitrógeno es el uno porque el nombre dice que lo es.
    assert_eq!(b.written().iter().find(|(element, _)| element == "N").map(|(_, n)| n.as_str()), Some("1"));
    let numbers = b.written();
    assert_eq!(numbers.len(), 6, "todos los átomos del anillo llevan número: {numbers:?}");
    // Y se encienden los números, que si no sería trabajar para nada.
    assert!(b.h.app.setting(|s| s.numbering.atoms()));
}

#[test]
fn the_name_and_the_drawing_do_not_agree_and_that_is_the_point() {
    // La numeración gráfica va por posición y la química por el nombre: no
    // tienen por qué coincidir, y por eso no se puede enseñar una como la
    // otra. En el propan-1-ol el carbono del alcohol es el uno en el nombre,
    // y el oxígeno no lleva número porque el nombre no se lo da.
    let mut b = bench();
    b.draw("CCCO");
    let mut spatial: Vec<(u64, usize)> = Vec::new();
    b.h.app.editor(|editor| {
        spatial = editor.document.numbers().atoms.iter().map(|(id, n)| (*id as u64, *n)).collect();
    });
    b.run("number.chemical");
    let mut chemical: Vec<(u64, usize)> = Vec::new();
    b.h.app.editor(|editor| {
        chemical = editor
            .document
            .atom_numbers()
            .iter()
            .filter_map(|(id, text)| Some((*id as u64, text.parse().ok()?)))
            .collect();
    });
    assert_eq!(spatial.len(), 4, "la gráfica numera también el oxígeno");
    assert_eq!(chemical.len(), 3, "la química numera sólo la cadena");
    assert_ne!(spatial, chemical, "si coincidieran, esta prueba no comprobaría nada");
}

#[test]
fn undoing_the_numbering_is_one_step() {
    let mut b = bench();
    b.draw("CCCO");
    b.run("number.chemical");
    // Tres: los carbonos de la cadena. El oxígeno no lleva número porque el
    // nombre no se lo da.
    assert_eq!(b.written().len(), 3, "los carbonos de la cadena llevan número");
    b.run("edit.undo");
    assert!(b.written().is_empty(), "deshacer deja el documento sin números escritos");
    b.run("edit.redo");
    assert_eq!(b.written().len(), 3, "rehacer los devuelve");
}

#[test]
fn the_numbers_survive_saving_and_opening() {
    let mut b = bench();
    b.draw("c1ccncc1");
    b.run("number.chemical");
    let before = b.written();
    let path = b.folder.join("numerada.cmsn");
    b.h.app.tab_mut().expect("hay documento").path = Some(path.clone());
    b.h.key("Ctrl+S");
    b.settle();
    assert!(path.exists(), "no se guardó");
    let reopened = chemuson_document::load_file(&path).expect("se vuelve a abrir");
    let after: Vec<(String, String)> = {
        let mut out: Vec<(String, String)> = reopened
            .atom_numbers()
            .iter()
            .map(|(id, number)| {
                let element = reopened.graph().atom(*id).map(|a| a.element.clone()).unwrap_or_default();
                (element, number.clone())
            })
            .collect();
        out.sort();
        out
    };
    assert_eq!(after, before, "los números no volvieron al abrir");
}

#[test]
fn a_number_written_by_hand_is_kept_as_it_is() {
    // `1'`, `3a`, `Ha`: la numeración propia no son cuentas, es texto.
    let mut b = bench();
    b.draw("CCO");
    let mut first = None;
    b.h.app.editor(|editor| first = editor.document.graph().atoms().next().map(|a| a.id));
    let id = first.expect("hay átomos");
    b.h.app.set_atom_number(id, "1'");
    b.settle();
    assert_eq!(b.written(), vec![("C".to_owned(), "1'".to_owned())]);
    b.run("number.written_off");
    assert!(b.written().is_empty(), "quitar los escritos los quita todos");
}

#[test]
fn a_structure_without_a_name_is_left_without_numbers() {
    // El motor no sabe nombrar dos moléculas juntas como una, pero sí cada
    // una por separado: se numeran las que sepa y se dice cuántas no.
    let mut b = bench();
    b.draw("CCO");
    // Un complejo metálico: la nomenclatura de coordinación no está. (Antes se usaba el coroneno, que
    // ahora tiene nombre y números.)
    b.draw("C[Fe]C");
    // Lo recién insertado queda seleccionado, y numerar respeta la selección:
    // para numerar toda la hoja hay que seleccionarla entera.
    b.run("edit.select_all");
    b.run("number.chemical");
    let numbers = b.written();
    assert_eq!(numbers.len(), 2, "sólo el etanol se numera: {numbers:?}");
    let said = b.h.app.toast.as_ref().map(|toast| toast.text.clone()).unwrap_or_default();
    assert!(said.contains("nombre retenido") || said.contains("sin nombre"), "no lo dijo: {said}");
    assert!(b.h.app.setting(|s| s.numbering.atoms()));
}

/// La numeración gráfica se rehace sola al añadir o quitar átomos: es una
/// cuenta por posición, no algo que se guarde.
#[test]
fn the_graphic_numbering_follows_what_is_drawn() {
    let mut b = bench();
    b.draw("CCO");
    b.run("number.atoms");
    let before = b.painted();
    assert_eq!(before, 3, "{before}");
    // Otra molécula más: los números llegan también a ella.
    b.draw("CCCO");
    b.settle();
    let after = b.painted();
    assert_eq!(after, 7, "{after}");
    // Y al deshacer la inserción vuelven a ser tres.
    b.h.key("Ctrl+Z");
    b.settle();
    assert_eq!(b.painted(), 3);
}

/// Los números salen en lo que se exporta, no sólo en la pantalla: una
/// figura numerada tiene que llegar numerada al artículo. Van como trazos de
/// la letra, no como texto, para que no dependan de la tipografía del lector.
#[test]
fn the_numbers_reach_the_exported_picture() {
    let mut b = bench();
    b.draw("c1ccncc1");
    let plain = b.exported();
    b.run("number.chemical");
    assert_eq!(b.painted(), 6, "los seis localizadores del nombre");
    let numbered = b.exported();
    assert!(numbered.len() > plain.len() + 200, "{} frente a {}", numbered.len(), plain.len());
    // Y al quitarlos, el dibujo vuelve a ser el de antes.
    b.run("number.written_off");
    b.run("number.off");
    assert_eq!(b.painted(), 0);
    assert_eq!(b.exported().len(), plain.len());
}
