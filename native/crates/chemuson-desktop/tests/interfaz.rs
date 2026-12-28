//! La interfaz: lo que el usuario toca y lo que ve al tocarlo.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Atom, Bond, Document};
use egui::pos2;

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
    let folder = std::env::temp_dir().join(format!("chemuson-interfaz-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    Bench { h: Harness::new(App::new(folders), 1366.0, 768.0, 1.0), folder }
}

/// Varias cadenas en filas: ocupa más de lo que cabe, a lo ancho y a lo alto.
fn block(rows: usize, long: usize) -> Document {
    let mut d = Document::new();
    for row in 0..rows {
        let mut previous = None;
        for i in 0..long {
            let x = 100.0 + i as f64 * 34.6;
            let y = 120.0 + row as f64 * 130.0 + if i % 2 == 0 { 0.0 } else { 20.0 };
            let id = d.add_atom(Atom::new("C", x, y));
            if let Some(before) = previous {
                d.add_bond(Bond::new(before, id));
            }
            previous = Some(id);
        }
    }
    d.clear_history();
    d
}

impl Bench {
    fn open(&mut self, document: Document) {
        self.h.app.add_tab(document, None, "Prueba".into());
        self.h.settle();
    }

    fn origin(&self) -> (f64, f64) {
        let view = self.h.app.tab().unwrap().editor.view;
        (view.origin.x, view.origin.y)
    }

    fn atoms(&self) -> Vec<(f64, f64)> {
        let tab = self.h.app.tab().unwrap();
        tab.editor.document.graph().atoms().map(|a| (a.x, a.y)).collect()
    }

    /// Acerca el dibujo, que es cuando deja de caber.
    fn zoom(&mut self, factor: f64) {
        self.h.app.editor(|e| e.zoom(factor));
        self.h.settle();
    }

    fn canvas(&self) -> egui::Rect {
        self.h.app.tab().unwrap().canvas.rect.expect("el lienzo se ha dibujado")
    }
}

#[test]
fn a_drawing_that_does_not_fit_gets_scrollbars() {
    let mut b = bench();
    b.open(block(8, 20));
    b.zoom(3.0);
    let rect = b.canvas();
    let before = b.origin();
    let drawing = b.atoms();

    // La barra de abajo: se empuja hacia la derecha.
    let y = rect.max.y - 6.0;
    b.h.drag(&[pos2(rect.min.x + 40.0, y), pos2(rect.min.x + 300.0, y)]);
    let after = b.origin();
    assert!(after.0 > before.0 + 10.0, "la barra horizontal no movió la vista: {before:?} → {after:?}");
    assert_eq!(b.atoms(), drawing, "arrastrar la barra movió el dibujo");

    // La de la derecha: se empuja hacia abajo.
    let x = rect.max.x - 6.0;
    b.h.drag(&[pos2(x, rect.min.y + 40.0), pos2(x, rect.min.y + 300.0)]);
    let last = b.origin();
    assert!(last.1 > after.1 + 10.0, "la barra vertical no movió la vista: {after:?} → {last:?}");
    assert_eq!(b.atoms(), drawing, "arrastrar la barra movió el dibujo");
}

#[test]
fn a_drawing_that_fits_keeps_the_whole_canvas() {
    // Sin nada que desplazar no hay barras, y el borde del lienzo sigue
    // sirviendo para dibujar.
    let mut b = bench();
    b.open(block(1, 3));
    let rect = b.canvas();
    let before = b.origin();
    let y = rect.max.y - 6.0;
    b.h.drag(&[pos2(rect.min.x + 40.0, y), pos2(rect.min.x + 300.0, y)]);
    assert_eq!(b.origin(), before, "había barra donde no hacía falta");
}

#[test]
fn the_scrollbar_does_not_run_past_the_drawing() {
    let mut b = bench();
    b.open(block(8, 20));
    b.zoom(3.0);
    let rect = b.canvas();
    let y = rect.max.y - 6.0;
    for _ in 0..6 {
        b.h.drag(&[pos2(rect.min.x + 40.0, y), pos2(rect.max.x - 40.0, y)]);
    }
    let (x, _) = b.origin();
    let far = b.atoms().iter().map(|a| a.0).fold(f64::MIN, f64::max);
    assert!(x < far + 80.0, "la vista se fue más allá del dibujo: {x:.0} contra {far:.0}");
}
