//! El panel de análisis dice lo que el dibujo dice ahora, también cuando lo único que cambia es
//! dónde está un átomo: cruzar un doble enlace o una cuña cambia la configuración.

#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, worker, Cancel, Service};
use chemuson_desktop::analysis::Freshness;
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

/// El mismo servicio, pero cada vez que arranca tarda. Cancelar lo mata, así que también tarda el
/// cálculo siguiente: los resultados llegan tarde y se cruzan con lo que se dibuja mientras.
#[cfg(unix)]
fn slow(b: &mut Bench) {
    use std::os::unix::fs::PermissionsExt;
    let script = b.folder.join("lento.sh");
    let text = format!("#!/bin/sh\nsleep 0.25\nexec '{}' \"$@\"\n", env!("CARGO_BIN_EXE_chemuson-desktop"));
    std::fs::write(&script, text).unwrap();
    std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
    b.h.app.jobs.service = Service::new(script, vec![worker::ARGUMENT.to_owned()]);
}

fn butene(z: bool) -> Document {
    use BondStyle::Plain;
    let last = if z { 240.0 } else { 200.0 };
    draw(
        &[("C", 200.0, 240.0), ("C", 235.0, 220.0), ("C", 270.0, 220.0), ("C", 305.0, last)],
        &[(0, 1, 1, Plain), (1, 2, 2, Plain), (2, 3, 1, Plain)],
    )
}

#[cfg(unix)]
#[test]
fn a_result_that_is_late_is_never_taken_for_the_new_one() {
    let mut b = bench(butene(false));
    let (first, _) = b.smiles();
    assert_eq!(b.h.app.analysis_freshness(), Freshness::Current);
    slow(&mut b);
    // Se dibuja, se deshace y se vuelve a dibujar sin esperar a nadie.
    let at = b.h.at(305.0, 200.0);
    for turn in 0..3 {
        b.h.click(at);
        b.h.key("Delete");
        b.h.frame();
        assert_eq!(b.h.app.analysis_freshness(), Freshness::Previous, "vuelta {turn}");
        assert!(b.h.app.analysis.result().is_some(), "el anterior sigue a la vista: no parpadea");
        b.h.key("Ctrl+Z");
        b.h.key("Escape");
        std::thread::sleep(std::time::Duration::from_millis(60));
        b.h.frame();
        // Lo que se enseñe como vigente ha de serlo.
        if b.h.app.analysis_freshness() == Freshness::Current {
            let shown = b.h.app.analysis.result().unwrap().as_ref().unwrap()["smiles"].clone();
            assert_eq!(shown, first.as_str());
        }
    }
    let (last, fresh) = b.smiles();
    assert_eq!((b.h.app.analysis_freshness(), &last), (Freshness::Current, &fresh));
    assert_eq!(last, first);
}

#[cfg(unix)]
#[test]
fn another_document_never_shows_the_results_of_the_first() {
    let mut b = bench(butene(false));
    b.wait();
    b.show("panel.model");
    assert!(b.h.app.model_is_current());
    slow(&mut b);
    let acid = draw(&[("C", 200.0, 200.0), ("O", 240.0, 200.0)], &[(0, 1, 1, BondStyle::Plain)]);
    b.h.app.add_tab(acid, None, "Otra".into());
    b.h.frame();
    assert!(b.h.app.viewer.model.is_none() && !b.h.app.model_is_current());
    b.h.app.run(chemuson_desktop::commands::find("panel.analysis"));
    b.h.frame();
    assert_eq!(b.h.app.analysis_freshness(), Freshness::Empty);
    // Se cierra con el cálculo a medias: lo que llegue después no es de nadie.
    b.h.app.close_tab(1);
    b.wait();
    let (shown, fresh) = b.smiles();
    assert_eq!(shown, fresh);
}

/// Detener el cálculo no convierte el modelo anterior en el de ahora, y lo anterior no se exporta.
#[cfg(unix)]
#[test]
fn an_old_model_is_neither_exported_nor_kept_when_stopped() {
    let mut b = bench(butene(false));
    b.show("panel.model");
    slow(&mut b);
    let at = b.h.at(305.0, 200.0);
    b.h.click(at);
    b.h.key("Delete");
    b.h.key("Escape");
    b.h.frame();
    assert!(b.h.app.viewer.model.is_some() && !b.h.app.model_is_current());
    let file = b.folder.join("viejo.xyz");
    b.h.app.export_model("xyz", &file);
    assert!(!file.exists(), "se ha exportado la molécula de antes");
    b.h.press_button("Detener");
    b.wait();
    assert!(b.h.app.viewer.model.is_none(), "el modelo de antes pasa por el de ahora");
    b.h.press_button("Generar de nuevo");
    b.wait();
    assert!(b.h.app.model_is_current());
    b.h.app.export_model("xyz", &file);
    assert!(std::fs::read_to_string(&file).unwrap().starts_with('9'), "propeno: nueve átomos");
}

/// La masa de los espectros es la de este dibujo, también con el panel de análisis cerrado.
#[test]
fn the_spectra_use_the_mass_of_this_drawing() {
    let mut b = bench(butene(false));
    b.wait();
    b.show("panel.spectra");
    let at = b.h.at(305.0, 200.0);
    b.h.click(at);
    b.h.key("Delete");
    b.h.key("Escape");
    b.wait();
    assert_eq!(b.h.app.analysis_freshness(), Freshness::Current);
    assert_eq!(b.h.app.analysis.result().unwrap().as_ref().unwrap()["formula"], "C3H6");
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

/// Todo lo que el panel enseña, y lo mismo calculado de nuevo con lo que hay dibujado.
fn sheet(b: &mut Bench) -> (serde_json::Value, Option<String>) {
    // Rehacer deja elegido lo que vuelve, y el panel es de lo elegido: aquí se mira todo el dibujo.
    b.h.app.editor(|editor| editor.select(Default::default()));
    b.wait();
    let shown = b.h.app.analysis.result().expect("hay análisis").as_ref().expect("sin error").clone();
    let name = b.h.app.analysis.name().expect("hay informe").as_ref().expect("sin error");
    let name = name.name.as_ref().map(|name| name.text.clone());
    let graph = b.h.app.tab().unwrap().editor.document.graph().clone();
    let none = Cancel::default();
    let fresh = formats::summary(&service(), &graph, &none).expect("se calcula");
    for key in
        ["formula", "charge", "pieces", "exact_mass", "composition", "isotopes", "peaks", "smiles", "inchi"]
    {
        assert_eq!(shown[key], fresh[key], "{key} no es del dibujo de ahora");
    }
    let named = chemuson_chemistry::naming::describe(&service(), &graph, &none).unwrap();
    assert_eq!(name, named.name.map(|name| name.text), "el nombre no es del dibujo de ahora");
    (shown, name)
}

/// Cada cosa que se puede cambiar de un átomo o de un enlace y que cambia la especie deja atrás
/// **todas** las propiedades, y deshacer y rehacer las devuelven.
#[test]
fn every_edit_leaves_all_the_properties_of_the_new_species() {
    type Edit = fn(&mut Document);
    let edits: [(&str, Edit); 10] = [
        ("elemento", |d| d.edit_atom(3, |a| a.element = "S".into())),
        ("carga", |d| d.edit_atom(3, |a| (a.charge, a.explicit_h) = (-1, Some(0)))),
        ("isótopo", |d| d.edit_atom(1, |a| a.isotope = Some(13))),
        ("radical", |d| d.edit_atom(1, |a| (a.radical_electrons, a.explicit_h) = (1, Some(2)))),
        ("hidrógenos", |d| d.edit_atom(3, |a| (a.explicit_h, a.charge) = (Some(2), 1))),
        ("orden", |d| d.edit_bond(2, |b| b.order = 2)),
        ("átomo nuevo", |d| {
            let new = d.add_atom(Atom::new("O", 340.0, 220.0));
            d.add_bond(Bond::new(3, new));
        }),
        ("pieza suelta", |d| _ = d.add_atom(Atom::new("O", 420.0, 220.0))),
        ("coordinación", |d| {
            let metal = d.add_atom(Atom { charge: 2, ..Atom::new("Zn", 340.0, 220.0) });
            let bond = Bond { style: BondStyle::Coordination, donor_atom_id: Some(3), ..Bond::new(3, metal) };
            d.add_bond(bond);
        }),
        ("enlace borrado", |d| _ = d.remove_bond(2)),
    ];
    let (c, o) = ("C", "O");
    let drawing = [(c, 200.0, 220.0), (c, 235.0, 200.0), (o, 270.0, 220.0)];
    let plain = BondStyle::Plain;
    let mut b = bench(draw(&drawing, &[(0, 1, 1, plain), (1, 2, 1, plain)]));
    let first = sheet(&mut b);
    assert_eq!(first.1.as_deref(), Some("ethanol"));
    for (what, edit) in edits {
        b.h.app.editor(|editor| _ = editor.edit(|d, _| (d.begin(what), edit(d), d.commit())));
        let after = sheet(&mut b);
        assert_ne!(after.0["smiles"], first.0["smiles"], "{what} no cambia nada");
        b.h.app.run(chemuson_desktop::commands::find("edit.undo"));
        assert_eq!(sheet(&mut b), first, "al deshacer: {what}");
        b.h.app.run(chemuson_desktop::commands::find("edit.redo"));
        assert_eq!(sheet(&mut b), after, "al rehacer: {what}");
        b.h.app.run(chemuson_desktop::commands::find("edit.undo"));
    }
}
