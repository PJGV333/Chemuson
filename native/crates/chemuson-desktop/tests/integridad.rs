//! Que una sesión larga no estropee el documento.
//!
//! No se mira una operación aislada —de eso ya hay pruebas—, sino lo que
//! pasa cuando se encadenan: seleccionar, copiar, pegar, duplicar, girar,
//! reflejar, acercar, deshacer, rehacer, guardar y volver a abrir. Lo que
//! tiene que sobrevivir a todo eso es la molécula —su identidad química, sus
//! cargas, sus isótopos, sus radicales y su estereoquímica— y lo que la
//! acompaña: flechas, textos, diagramas y orbitales.
//!
//! La prueba no cuenta cuántas veces hay que deshacer: eso sería suponer qué
//! órdenes dejan paso en el historial. Apunta el documento antes de cada
//! operación, se queda con las que lo cambiaron y comprueba que cada
//! «deshacer» devuelve exactamente el documento que había antes de la suya.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;

use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{persistence, Document, MolGraph, Point};

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn bench() -> Bench {
    static NEXT: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let id = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-integridad-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    let mut app = App::new(folders);
    // El programa de verdad atiende la química: el binario de pruebas no sabe
    // hacerlo y relanzarlo sería una bomba de procesos.
    app.jobs.service = service();
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..40 {
            self.h.settle();
            self.h.app.wait_for_jobs();
            if self.h.app.jobs.running.is_empty() {
                break;
            }
        }
        self.h.settle();
    }

    fn insert(&mut self, text: &str) {
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        for _ in 0..400 {
            self.h.frame();
            self.h.app.wait_for_jobs();
            if self.h.app.tab().is_some_and(|t| !t.editor.document.graph().atoms().count() == 0) {
                break;
            }
        }
        self.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn undo(&mut self) {
        self.h.key("Ctrl+Z");
        self.settle();
    }

    fn redo(&mut self) {
        self.h.key("Ctrl+Y");
        self.settle();
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().expect("hay documento").editor.document
    }

    fn graph(&self) -> MolGraph {
        self.document().graph().clone()
    }

    /// El documento tal como se guardaría, sin los contadores de
    /// identificadores: deshacer devuelve los átomos y los enlaces, pero no
    /// reutiliza sus números, y eso está bien.
    fn text(&self) -> String {
        persistence::to_string(self.document())
            .lines()
            .filter(|line| !line.contains("\"_next_atom_id\"") && !line.contains("\"_next_bond_id\""))
            .collect::<Vec<_>>()
            .join("\n")
    }

    fn objects(&self) -> usize {
        self.document().annotations().count()
    }

    /// Corre las órdenes y devuelve, de las que cambiaron el documento, cómo
    /// estaba antes de cada una.
    fn session(&mut self, steps: &[&str]) -> Vec<(String, String)> {
        let mut done = Vec::new();
        for id in steps {
            let before = self.text();
            self.run(id);
            if self.text() != before {
                done.push(((*id).to_owned(), before));
            }
        }
        done
    }
}

/// Una molécula con de todo: dos centros quirales, una carga, un isótopo y un
/// electrón desapareado.
const RICH: &str = "[13CH3][C@@H](O)[C@H](N)C(=O)[O-].[CH3]";

#[test]
fn a_long_session_leaves_the_molecule_as_it_was() {
    let mut b = bench();
    b.insert(RICH);
    // Y lo que acompaña a la molécula.
    let (from, to) = (Point::new(60.0, 420.0), Point::new(240.0, 420.0));
    b.h.app.editor(|e| {
        e.document.begin("Añadir flecha");
        chemuson_editor::insert::arrow(&mut e.document, "forward", from, to, None);
        e.document.commit();
    });
    b.settle();
    let objects = b.objects();
    assert_eq!(objects, 1, "no se insertó la flecha");

    let service = service();
    // El InChI completo, no sólo su clave: así se comprueban también las
    // capas del isótopo, de la carga y de la estereoquímica, y el radical sale
    // como un componente suelto.
    let before = formats::to_inchi(&service, &b.graph()).expect("el InChI de partida").0;
    for layer in ["/i", "/p", "/t"] {
        assert!(before.contains(layer), "al InChI de partida le falta la capa {layer}: {before}");
    }

    // La sesión: seleccionarlo todo y encadenar lo que no debería cambiar la
    // molécula —girar noventa grados a un lado y al otro, reflejar dos veces,
    // acercar y alejar— y lo que sí, para deshacerlo después.
    b.h.key("Ctrl+A");
    b.settle();
    let steps = [
        "edit.copy",
        "edit.paste",
        "edit.duplicate",
        "arrange.left_90",
        "arrange.right_90",
        "arrange.flip_h",
        "arrange.flip_h",
        "view.zoom_in",
        "view.zoom_out",
    ];
    let done = b.session(&steps);
    assert!(done.len() >= 3, "la sesión apenas cambió nada: {done:?}");

    // Cada «deshacer» devuelve el documento que había antes de su operación.
    for (id, was) in done.iter().rev() {
        b.undo();
        assert_eq!(&b.text(), was, "deshacer «{id}» no dejó el documento como estaba");
    }

    // Y después de todo eso, la molécula es la de partida y la flecha sigue.
    let after = formats::to_inchi(&service, &b.graph()).expect("el InChI del final").0;
    assert_eq!(after, before, "la sesión cambió la molécula");
    assert_eq!(b.objects(), objects, "se perdió lo que acompañaba al dibujo");

    // Guardar, cerrar y volver a abrir tampoco la cambia.
    let path = b.folder.join("sesión.cmsn");
    b.h.app.tab_mut().expect("hay documento").path = Some(path.clone());
    b.h.key("Ctrl+S");
    b.settle();
    assert!(path.exists(), "no se guardó");
    let reopened = chemuson_document::load_file(&path).expect("se vuelve a abrir");
    let again = formats::to_inchi(&service, reopened.graph()).expect("el InChI reabierto").0;
    assert_eq!(again, before, "guardar y abrir cambió la molécula");
    assert_eq!(reopened.annotations().count(), objects, "se perdió un objeto al guardar");

    // Y guardar lo ya guardado da exactamente lo mismo, byte a byte.
    assert_eq!(
        persistence::to_string(&reopened),
        std::fs::read_to_string(&path).expect("se lee"),
        "guardar dos veces no da el mismo archivo"
    );
}

#[test]
fn every_undo_and_redo_lands_on_the_same_document() {
    let mut b = bench();
    b.insert("C[C@H](O)CC=O");
    let start = b.text();

    b.h.key("Ctrl+A");
    b.settle();
    let done = b.session(&["edit.duplicate", "arrange.left_90", "arrange.flip_v", "edit.paste"]);
    assert!(!done.is_empty(), "la sesión no cambió nada y la prueba no diría nada");
    let end = b.text();
    assert_ne!(end, start, "la sesión no cambió nada");

    // Deshacer hasta el principio, paso por paso.
    for (id, was) in done.iter().rev() {
        b.undo();
        assert_eq!(&b.text(), was, "deshacer «{id}» no dejó el documento como estaba");
    }
    assert_eq!(b.text(), start, "deshacerlo todo no deja el documento de partida");

    // Rehacerlo todo vuelve a donde se había llegado.
    for _ in &done {
        b.redo();
    }
    assert_eq!(b.text(), end, "rehacerlo todo no vuelve a donde se había llegado");

    // Y deshacerlo otra vez vuelve al principio: el historial aguanta la ida
    // y la vuelta.
    for _ in &done {
        b.undo();
    }
    assert_eq!(b.text(), start, "la segunda vuelta no deja el documento de partida");
}
