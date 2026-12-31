//! El panel de análisis dice lo que el dibujo dice ahora, también cuando lo único que cambia es
//! dónde está un átomo: cruzar un doble enlace o una cuña cambia la configuración.

#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, worker, Cancel, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Atom, Bond, BondStyle, Document};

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

fn bench(document: Document) -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-panel-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    app.add_tab(document, None, "Prueba".into());
    let mut b = Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder };
    b.h.app.run(chemuson_desktop::commands::find("panel.analysis"));
    b
}

impl Bench {
    fn wait(&mut self) {
        for _ in 0..6 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    /// Lo que enseña el panel y lo que saldría si se calculase ahora.
    fn smiles(&mut self) -> (String, String) {
        self.wait();
        let read = |v: &serde_json::Value| v["smiles"].as_str().unwrap_or_default().to_owned();
        let shown = read(self.h.app.analysis.result().expect("hay análisis").as_ref().expect("sin error"));
        let graph = self.h.app.tab().unwrap().editor.document.graph().clone();
        (shown, read(&formats::summary(&service(), &graph, &Cancel::default()).expect("se calcula")))
    }

    fn show(&mut self, panel: &str) {
        self.h.app.run(chemuson_desktop::commands::find(panel));
        self.wait();
    }

    /// Con otro panel delante, elige un átomo, lo lleva con las flechas al otro lado y lo
    /// suelta. Al volver, ni la selección, ni los enlaces, ni las cuñas son otros: sólo ha
    /// cambiado dónde está.
    fn follows(&mut self, atom: (f64, f64), arrow: &str, times: usize) {
        let (first, fresh) = self.smiles();
        assert_eq!(first, fresh);
        self.show("panel.properties");
        let at = self.h.at(atom.0, atom.1);
        self.h.click(at);
        for _ in 0..times {
            self.h.key(arrow);
        }
        self.h.key("Escape");
        self.show("panel.analysis");
        let (moved, fresh) = self.smiles();
        assert_ne!(fresh, first, "moverlo tenía que cambiar la configuración");
        assert_eq!(moved, fresh, "tras mover, el panel enseña el dibujo anterior");
        self.show("panel.properties");
        self.h.key("Ctrl+Z");
        self.h.key("Escape");
        self.show("panel.analysis");
        let (undone, fresh) = self.smiles();
        assert_eq!(fresh, first, "deshacer devuelve la configuración");
        assert_eq!(undone, fresh, "tras deshacer, el panel enseña el dibujo anterior");
    }
}

fn draw(atoms: &[(&str, f64, f64)], bonds: &[(usize, usize, i32, BondStyle)]) -> Document {
    let mut d = Document::new();
    let ids: Vec<_> = atoms.iter().map(|(e, x, y)| d.add_atom(Atom::new(*e, *x, *y))).collect();
    for (a, b, order, style) in bonds {
        let mut bond = Bond::new(ids[*a], ids[*b]);
        (bond.order, bond.style, bond.ez_from_drawing) = (*order, *style, *order == 2);
        d.add_bond(bond);
    }
    d.clear_history();
    d
}

#[test]
fn moving_an_atom_across_a_double_bond_updates_the_panel() {
    use BondStyle::Plain;
    let mut b = bench(draw(
        &[("C", 200.0, 220.0), ("C", 235.0, 200.0), ("C", 270.0, 220.0), ("C", 305.0, 200.0)],
        &[(0, 1, 1, Plain), (1, 2, 2, Plain), (2, 3, 1, Plain)],
    ));
    b.follows((305.0, 200.0), "Shift+Down", 6);
}

#[test]
fn moving_an_atom_across_a_double_bond_updates_the_model() {
    use BondStyle::Plain;
    let mut b = bench(draw(
        &[("C", 200.0, 220.0), ("C", 235.0, 200.0), ("C", 270.0, 220.0), ("C", 305.0, 200.0)],
        &[(0, 1, 1, Plain), (1, 2, 2, Plain), (2, 3, 1, Plain)],
    ));
    // De metilo a metilo: unos 3,9 Å en la E y unos 3,0 Å en la Z.
    let far = |b: &Bench| {
        let model = b.h.app.viewer.model.as_ref().expect("hay modelo");
        let at = |id| model.atoms.iter().find(|a| a.source == Some(id)).expect("está").at;
        let (p, q) = (at(1), at(4));
        p.iter().zip(q).map(|(p, q)| (p - q).powi(2)).sum::<f64>().sqrt()
    };
    b.show("panel.model");
    assert!(far(&b) > 3.5, "{}", far(&b));
    let at = b.h.at(305.0, 200.0);
    b.h.click(at);
    for _ in 0..6 {
        b.h.key("Shift+Down");
    }
    b.wait();
    assert!(far(&b) < 3.5, "el modelo sigue siendo el de antes: {}", far(&b));
}

#[test]
fn moving_an_atom_across_a_wedge_updates_the_panel() {
    use BondStyle::{Plain, Wedge};
    let mut b = bench(draw(
        &[("C", 300.0, 200.0), ("F", 300.0, 160.0), ("Cl", 265.0, 220.0), ("C", 335.0, 220.0)],
        &[(0, 1, 1, Wedge), (0, 2, 1, Plain), (0, 3, 1, Plain)],
    ));
    b.follows((265.0, 220.0), "Shift+Up", 7);
}
