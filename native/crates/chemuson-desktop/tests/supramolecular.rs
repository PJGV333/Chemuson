//! La aplicación manejada con ratón y teclado sobre un documento difícil de
//! verdad: un receptor supramolecular con macrociclo, tiourea, grupos
//! variables, resina, corchetes de repetición, flechas y notas.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};
use std::time::Duration;

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{AnnotationKind, AtomId, Document, Point, Rect, RichText, TextStyle};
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
    let folder = std::env::temp_dir().join(format!("chemuson-supra-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1600.0, 900.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn insert(&mut self, text: &str) {
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().unwrap().editor.document
    }

    fn atoms(&self) -> Vec<(f64, f64)> {
        self.document().graph().atoms().map(|a| (a.x, a.y)).collect()
    }

    fn ids(&self) -> Vec<AtomId> {
        self.document().graph().atoms().map(|a| a.id).collect()
    }

    fn objects(&self) -> usize {
        self.document().annotations().len()
    }

    fn selected(&self) -> usize {
        self.h.app.tab().unwrap().editor.selection.atoms.len()
    }

    fn lasso(&mut self, x: f64, y: f64, w: f64, h: f64) {
        let path = [self.h.at(x, y), self.h.at(x + w, y + h)];
        self.h.drag(&path);
    }

    /// Identidad química del dibujo entero, con partes variables incluidas.
    fn copied_key(&mut self) -> String {
        self.h.app.run(chemuson_desktop::commands::find("copy.smi"));
        self.settle();
        self.h.app.clip_text().unwrap_or_default().trim().to_owned()
    }

    /// El fotograma más lento desde la última vez que se miró.
    fn slowest(&mut self) -> Duration {
        let worst = self.h.times.iter().copied().max().unwrap_or_default();
        self.h.times.clear();
        worst
    }
}

fn near(a: &[(f64, f64)], b: &[(f64, f64)]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1) < 0.6)
}

/// Monta el receptor: éter corona, dos anillos aromáticos unidos por tiourea,
/// urea, grupos R, etiquetas propias, resina, corchetes, flecha y nota.
fn receptor(b: &mut Bench) {
    // Macrociclo: 18-corona-6.
    b.insert("C1COCCOCCOCCOCCOCCO1");
    // Reconocimiento por tiourea entre dos aromáticos, y una urea aparte.
    b.insert("S=C(Nc1ccccc1)Nc1ccccc1");
    b.insert("O=C(Nc1ccc(cc1)[N+](=O)[O-])NCC");
    assert!(b.atoms().len() >= 45, "el receptor salió pequeño: {}", b.atoms().len());

    let ids = b.ids();
    let variable = ids[ids.len() - 3];
    let labelled = ids[ids.len() - 2];
    let anchor = ids[2];
    b.h.app.change(|d, _| chemuson_editor::drawing::relabel(d, variable, "R1", true));
    b.h.app.change(|d, _| chemuson_editor::drawing::relabel(d, labelled, "Nu", true));
    b.h.app.change(|d, _| {
        d.begin("Partes variables");
        d.edit_atom(variable, |a| a.r_group_substituents = vec!["Me".into(), "Bn".into()]);
        // La resina: una esfera unida por un trazo ondulado.
        d.edit_atom(anchor, |a| {
            a.is_coordination_center = true;
            a.sphere_radius = Some(22.0);
        });
        d.commit();
    });
    b.h.app.change(|d, _| {
        chemuson_editor::insert::wavy(d, anchor, Point::new(90.0, 120.0));
        chemuson_editor::insert::brackets(d, "[]", Rect::new(60.0, 60.0, 320.0, 260.0));
        chemuson_editor::insert::arrow(
            d,
            "equilibrium",
            Point::new(430.0, 300.0),
            Point::new(530.0, 300.0),
            None,
        );
        let note = chemuson_editor::insert::text_item(
            Point::new(120.0, 40.0),
            RichText::plain("receptor + huésped", TextStyle::default()),
        );
        d.begin("Nota");
        d.add_annotation(note);
        d.commit();
    });
    // La repetición del polímero, en los corchetes.
    let bracket = b
        .document()
        .annotations()
        .find(|note| matches!(note.kind, AnnotationKind::Bracket(_)))
        .map(|note| note.id)
        .expect("hay corchetes");
    b.h.app.change(|d, _| {
        d.begin("Repetición");
        d.edit_annotation(bracket, |note| {
            if let AnnotationKind::Bracket(item) = &mut note.kind {
                item.repeat_label = Some("n".into());
            }
        });
        d.commit();
    });
    b.settle();
}

#[test]
fn a_supramolecular_receptor_survives_the_whole_journey() {
    let mut b = bench();
    receptor(&mut b);
    // Para mirarlo con los ojos: CHEMUSON_RECEPTOR=ruta.cmsn deja aquí el
    // documento recién armado, sin tocar nada de la prueba.
    if let Ok(path) = std::env::var("CHEMUSON_RECEPTOR") {
        let document = &b.h.app.tab().expect("hay documento").editor.document;
        chemuson_document::persistence::save_file(std::path::Path::new(&path), document)
            .expect("guardar el receptor");
    }
    let whole = b.atoms().len();
    let objects = b.objects();
    assert!(objects >= 5, "faltan objetos: {objects}");
    // Sin nada seleccionado: la identidad es la del dibujo entero.
    b.h.app.editor(|e| e.select(Default::default()));
    b.settle();
    let identity = b.copied_key();
    assert!(!identity.is_empty(), "sin identidad química");

    // Lazo sobre una parte: ni todo ni nada.
    b.h.key("Escape");
    let xs: Vec<f64> = b.atoms().iter().map(|p| p.0).collect();
    let ys: Vec<f64> = b.atoms().iter().map(|p| p.1).collect();
    let (x0, x1) = (xs.iter().copied().fold(f64::MAX, f64::min), xs.iter().copied().fold(0.0, f64::max));
    let (y0, y1) = (ys.iter().copied().fold(f64::MAX, f64::min), ys.iter().copied().fold(0.0, f64::max));
    b.lasso(x0 - 20.0, y0 - 20.0, (x1 - x0) * 0.55, y1 - y0 + 40.0);
    let chosen = b.selected();
    assert!(chosen > 4 && chosen < whole, "el lazo cogió {chosen} de {whole}");
    assert!(b.slowest() < Duration::from_millis(80), "el lazo dejó la ventana parada");

    // Copiar, documento nuevo, pegar.
    b.h.key("Ctrl+C");
    b.h.key("Ctrl+N");
    b.settle();
    assert!(b.atoms().is_empty());
    b.h.key("Ctrl+V");
    b.settle();
    assert_eq!(b.selected(), chosen, "no se pegó lo mismo que se copió");
    let pasted = b.atoms();

    // Mover lo pegado, soltando y volviendo a coger.
    for step in 0..3 {
        let before = b.atoms();
        let grab = b.h.at(before[1].0, before[1].1);
        b.h.drag(&[grab, grab + vec2(22.0, 26.0)]);
        assert!(!near(&before, &b.atoms()), "no se movió en el intento {step}");
    }
    let shape = |p: &[(f64, f64)]| p.iter().map(|q| (q.0 - p[0].0, q.1 - p[0].1)).collect::<Vec<_>>();
    assert!(near(&shape(&pasted), &shape(&b.atoms())), "se deformó al moverlo");

    // Volver a seleccionar y girar.
    b.h.key("Ctrl+A");
    assert_eq!(b.selected(), chosen);
    let before = b.atoms();
    b.h.app.run(chemuson_desktop::commands::find("arrange.left_90"));
    b.settle();
    assert!(!near(&before, &b.atoms()), "el giro no hizo nada");
    b.h.key("Ctrl+Z");
    b.settle();
    assert!(near(&before, &b.atoms()), "deshacer no devolvió el giro");
    assert!(b.slowest() < Duration::from_millis(80), "girar dejó la ventana parada");

    // De vuelta al documento entero: guardarlo y volver a abrirlo con todo.
    b.h.app.run(chemuson_desktop::commands::find("tab.previous"));
    b.settle();
    assert_eq!(b.atoms().len(), whole, "no es el documento de partida");
    let file = b.folder.join("receptor.cmsn");
    b.h.app.tab_mut().unwrap().path = Some(file.clone());
    b.h.key("Ctrl+S");
    b.settle();
    assert!(!b.h.app.tab().unwrap().is_modified());
    let saved = b.atoms();
    b.h.key("Ctrl+W");
    b.h.app.open_path(&file);
    b.settle();
    assert!(near(&saved, &b.atoms()), "el dibujo cambió al guardar y abrir");
    assert_eq!(b.objects(), objects, "se perdió algún objeto");
    assert_eq!(b.copied_key(), identity, "la identidad química cambió");

    // Lo que hace especial al documento sigue ahí.
    let graph = b.document().graph().clone();
    assert!(graph.atoms().any(|a| a.element == "R1" && a.r_group_substituents.len() == 2));
    assert!(graph.atoms().any(|a| a.element == "Nu"));
    assert!(graph.atoms().any(|a| a.is_coordination_center));
    let notes: Vec<&str> = b
        .document()
        .annotations()
        .map(|note| match &note.kind {
            AnnotationKind::Bracket(item) => item.repeat_label.as_deref().unwrap_or("corchete"),
            AnnotationKind::Arrow(_) => "flecha",
            AnnotationKind::Text(_) => "texto",
            AnnotationKind::Wavy(_) => "resina",
            _ => "otro",
        })
        .collect();
    for esperado in ["n", "flecha", "texto", "resina"] {
        assert!(notes.contains(&esperado), "falta {esperado} en {notes:?}");
    }
}
