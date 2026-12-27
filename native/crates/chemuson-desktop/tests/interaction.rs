//! La aplicación completa manejada con ratón y teclado, sin ventana.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_desktop::app::App;
use chemuson_desktop::dialogs::Dialog;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{load_file, Atom, AtomId, Bond, Document, Point};
use egui::{pos2, vec2, Pos2};

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn folders(folder: &std::path::Path) -> Folders {
    Folders { config: folder.join("config"), state: folder.join("estado") }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-prueba-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    Bench { h: Harness::new(App::new(folders(&folder)), 1366.0, 768.0, 1.0), folder }
}

/// Dos cadenas de cuatro átomos con una flecha y un texto, como una ruta corta.
fn route() -> Document {
    let mut d = Document::new();
    for x in [150.0, 420.0] {
        let atoms: Vec<AtomId> = [(0.0, 20.0), (34.6, 0.0), (69.3, 20.0), (103.9, 0.0)]
            .iter()
            .enumerate()
            .map(|(i, (dx, dy))| d.add_atom(Atom::new(if i == 3 { "O" } else { "C" }, x + dx, 200.0 + dy)))
            .collect();
        for pair in atoms.windows(2) {
            d.add_bond(Bond::new(pair[0], pair[1]));
        }
    }
    let (from, to) = (Point::new(290.0, 210.0), Point::new(390.0, 210.0));
    chemuson_editor::insert::arrow(&mut d, "forward", from, to, None);
    d.clear_history();
    d
}

impl Bench {
    fn open(&mut self, document: Document) {
        self.h.app.add_tab(document, None, "Ruta".into());
        self.h.settle();
    }

    fn atoms(&self) -> Vec<(f64, f64)> {
        let tab = self.h.app.tab().unwrap();
        tab.editor.document.graph().atoms().map(|a| (a.x, a.y)).collect()
    }

    fn objects(&self) -> usize {
        self.h.app.tab().unwrap().editor.document.annotations().len()
    }

    fn selected(&self) -> usize {
        self.h.app.tab().unwrap().editor.selection.atoms.len()
    }

    fn lasso(&mut self, x: f64, y: f64, w: f64, h: f64) {
        let path = [self.h.at(x, y), self.h.at(x + w, y + h)];
        self.h.drag(&path);
    }
}

fn near(a: &[(f64, f64)], b: &[(f64, f64)]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1) < 0.6)
}

#[test]
fn route_travels_to_a_new_document_and_stays_editable() {
    let mut b = bench();
    b.open(route());
    let original = b.atoms();
    b.lasso(110.0, 150.0, 480.0, 120.0);
    assert_eq!(b.selected(), 8);
    b.h.key("Ctrl+C");
    b.h.key("Ctrl+N");
    assert!(b.atoms().is_empty());
    b.h.key("Ctrl+V");
    assert_eq!((b.atoms().len(), b.objects(), b.selected()), (8, 1, 8));

    // Se arrastra varias veces, soltando y volviendo a coger.
    for step in 0..3 {
        let before = b.atoms();
        let grab = b.h.at(before[1].0, before[1].1);
        b.h.drag(&[grab, grab + vec2(24.0, 30.0)]);
        assert!(!near(&before, &b.atoms()), "no se movió en el intento {step}");
        assert_eq!(b.selected(), 8);
    }
    let moved = b.atoms();
    let shape = |p: &[(f64, f64)]| p.iter().map(|q| (q.0 - p[0].0, q.1 - p[0].1)).collect::<Vec<_>>();
    assert!(near(&shape(&original), &shape(&moved)), "se deformó");

    // Fuera de la selección se deselecciona; dentro de una caja se vuelve a coger.
    b.h.click(b.h.at(moved[0].0, moved[0].1 + 200.0));
    assert_eq!(b.selected(), 0);
    b.h.key("Ctrl+A");
    assert_eq!(b.selected(), 8);

    for _ in 0..3 {
        b.h.key("Ctrl+Z");
    }
    assert!(!near(&moved, &b.atoms()));
    for _ in 0..3 {
        b.h.key("Ctrl+Y");
    }
    assert!(near(&moved, &b.atoms()));

    let file = b.folder.join("ruta.cmsn");
    b.h.app.tab_mut().unwrap().path = Some(file.clone());
    b.h.key("Ctrl+S");
    assert!(!b.h.app.tab().unwrap().is_modified());
    b.h.key("Ctrl+W");
    b.h.app.open_path(&file);
    b.h.settle();
    assert!(near(&moved, &b.atoms()), "cambió al guardar y abrir");
}

#[test]
fn repeated_paste_between_documents_is_independent() {
    let mut b = bench();
    b.open(route());
    b.h.key("Ctrl+A");
    b.h.key("Ctrl+C");
    b.h.key("Ctrl+N");
    for n in 1..=20 {
        b.h.key("Ctrl+V");
        assert_eq!((b.atoms().len(), b.objects()), (8 * n, n));
    }
    // Se cierra el original: las copias no dependen de él.
    let index = b.h.app.tabs.iter().position(|t| t.name == "Ruta").unwrap();
    b.h.app.close_tab(index);
    b.h.settle();
    let before = b.atoms();
    let grab = b.h.at(before[153].0, before[153].1);
    b.h.drag(&[grab, grab + vec2(0.0, 60.0)]);
    let after = b.atoms();
    assert!(near(&before[..152], &after[..152]), "se movieron otras copias");
    assert!(!near(&before[152..], &after[152..]));
    for _ in 0..21 {
        b.h.key("Ctrl+Z");
    }
    assert!(b.atoms().is_empty());
}

#[test]
fn cut_restores_the_same_place_and_mixed_objects_export() {
    let mut b = bench();
    b.open(route());
    let before = b.atoms();
    b.h.key("Ctrl+A");
    b.h.key("Ctrl+X");
    assert!(b.atoms().is_empty() && b.objects() == 0);
    b.h.key("Ctrl+V");
    assert!(near(&before, &b.atoms()));
    let id = b.h.app.tab().unwrap().id;
    for (format, magic) in [("svg", &b"<"[..]), ("png", b"\x89PNG"), ("pdf", b"%PDF"), ("emf", b"\x01\0\0\0")]
    {
        let path = b.folder.join(format!("ruta.{format}"));
        b.h.app.export(id, format, &path);
        assert!(std::fs::read(&path).unwrap().starts_with(magic), "{format}");
    }
}

#[test]
fn text_is_typed_where_clicked_and_shortcuts_do_not_leak() {
    let mut b = bench();
    b.h.key("T");
    b.h.click(b.h.at(300.0, 300.0));
    b.h.text("bar");
    assert!(b.h.app.editing_text());
    // Las letras de herramienta se escriben; Supr no borra el dibujo.
    assert_eq!(b.objects(), 1);
    b.h.key("Ctrl+A");
    b.h.key("Ctrl+C");
    b.h.key("End");
    b.h.key("Ctrl+V");
    b.h.key("Escape");
    let tab = b.h.app.tab().unwrap();
    let text = tab.editor.document.annotations().find_map(|a| match &a.kind {
        chemuson_document::AnnotationKind::Text(t) => Some(t.content.text()),
        _ => None,
    });
    assert_eq!(text.as_deref(), Some("barbar"));
}

#[test]
fn closing_with_changes_asks_and_recovery_survives_a_crash() {
    let mut b = bench();
    b.open(route());
    b.h.key("Ctrl+A");
    b.h.key("Delete");
    b.h.key("Ctrl+Z");
    b.h.key("Right");
    b.h.key("Ctrl+W");
    assert!(matches!(b.h.app.dialog, Some(Dialog::Unsaved { .. })));
    b.h.key("Escape");
    assert!(b.h.app.dialog.is_none());
    b.h.app.write_recovery();
    b.h.app.keeper.wait();
    let saved = b.atoms();

    // Otra ventana, tras un cierre inesperado, ofrece lo que quedó.
    let folder = b.folder.clone();
    let state = folders(&folder);
    let lost = state.recoverable();
    // El proceso que escribió la copia es éste y sigue vivo.
    assert!(lost.is_empty(), "no debe ofrecer copias de una ventana abierta");
    let copies: Vec<PathBuf> =
        walk(&state.state).into_iter().filter(|p| p.extension().is_some_and(|e| e == "cmsn")).collect();
    assert_eq!(copies.len(), 1);
    let restored = load_file(&copies[0]).unwrap();
    let points: Vec<(f64, f64)> = restored.graph().atoms().map(|a| (a.x, a.y)).collect();
    assert!(near(&saved, &points));

    // Copia de un proceso que ya no existe: se ofrece y se recupera.
    let old = copies[0].with_file_name("1-1.cmsn");
    std::fs::rename(&copies[0], &old).unwrap();
    std::fs::rename(copies[0].with_extension("json"), old.with_extension("json")).unwrap();
    let lost = state.recoverable();
    assert_eq!(lost.len(), 1);
    b.h.app.restore(&lost[0]);
    b.h.settle();
    assert!(near(&saved, &b.atoms()) && b.h.app.tab().unwrap().is_modified());
    assert!(state.recoverable().is_empty());
}

fn walk(folder: &std::path::Path) -> Vec<PathBuf> {
    let mut found = Vec::new();
    for entry in std::fs::read_dir(folder).into_iter().flatten().flatten() {
        let path = entry.path();
        if path.is_dir() {
            found.extend(walk(&path));
        } else {
            found.push(path);
        }
    }
    found
}

#[test]
fn every_window_size_keeps_the_canvas_dominant() {
    for (w, h, scale) in [
        (1024.0, 768.0, 1.0),
        (1366.0, 768.0, 1.0),
        (1920.0, 1080.0, 1.0),
        (2560.0, 1440.0, 1.0),
        (1536.0, 864.0, 1.25),
        (1280.0, 720.0, 1.5),
        (960.0, 540.0, 2.0),
    ] {
        let mut b = bench();
        b.h.size = (w, h);
        b.h.scale = scale;
        b.open(route());
        let rect = b.h.app.tab().unwrap().canvas.rect.unwrap();
        let share = rect.area() / (w * h);
        assert!(share > 0.45, "{w}×{h}@{scale}: el lienzo ocupa {:.0} %", share * 100.0);
        assert!(rect.right() <= w && rect.bottom() <= h);
    }
}

#[test]
fn random_clicks_and_keys_never_panic() {
    let mut b = bench();
    b.open(route());
    let mut seed = 0x2545_F491_4F6C_DD1D_u64;
    let mut random = move |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let keys = [
        "V", "A", "L", "B", "R", "C", "T", "N", "G", "E", "O", "X", "Escape", "Delete", "Ctrl+Z", "Ctrl+Y",
        "Ctrl+C", "Ctrl+V", "Ctrl+D", "Ctrl+A", "Left", "Enter", "1", "2", "Ctrl+P", "Ctrl+0", "Tab",
    ];
    for _ in 0..350 {
        let p = |r: &mut dyn FnMut(u64) -> u64| pos2(r(1366) as f32, 60.0 + r(700) as f32);
        match random(4) {
            0 | 1 => {
                let at: Pos2 = p(&mut random);
                b.h.click(at);
            }
            2 => {
                let path = [p(&mut random), p(&mut random)];
                b.h.drag(&path);
            }
            _ => b.h.key(keys[random(keys.len() as u64) as usize]),
        }
    }
}

/// El panel 3D sigue a la molécula elegida, mide al pulsar y no toca el dibujo.
#[cfg(feature = "rdkit")]
#[test]
fn the_model_panel_follows_the_molecule_and_leaves_the_drawing_alone() {
    let mut b = bench();
    let program = env!("CARGO_BIN_EXE_chemuson-desktop").into();
    b.h.app.jobs.service =
        chemuson_chemistry::Service::new(program, vec![chemuson_chemistry::worker::ARGUMENT.to_owned()]);
    b.open(route());
    let before = b.atoms();
    b.h.key("F9");
    let settle = |b: &mut Bench| {
        for _ in 0..4 {
            b.h.frame();
            b.h.app.wait_for_jobs();
        }
        b.h.settle();
    };
    settle(&mut b);
    let model = b.h.app.viewer.model.clone().expect("modelo");
    assert_eq!(model.atoms.len(), 12);
    b.lasso(400.0, 180.0, 140.0, 60.0);
    settle(&mut b);
    let other = b.h.app.viewer.model.clone().expect("modelo");
    assert_ne!(model.atoms[0].source, other.atoms[0].source);
    assert!(b.h.press_button("Relajar"));
    settle(&mut b);
    assert!(b.h.app.viewer.model.as_ref().unwrap().energy.is_some());
    let folder = b.folder.clone();
    for (format, name, start) in [
        ("xyz", "a.xyz", "12\n"),
        ("mol", "a.mol", "a\n"),
        ("gaussian", "a.gjf", "%mem"),
        ("orca", "a.inp", "! B3LYP"),
    ] {
        b.h.app.export_model(format, &folder.join(name));
        assert!(std::fs::read_to_string(folder.join(name)).unwrap().starts_with(start), "{name}");
    }
    assert_eq!(b.atoms(), before);
}

/// Los diagramas se insertan ya elegidos, se corrigen en el panel y se deshacen.
#[test]
fn diagrams_are_inserted_edited_and_undone() {
    use chemuson_document::AnnotationKind;
    let mut b = bench();
    b.open(Document::new());
    let last = |b: &Bench| b.h.app.tab().unwrap().editor.document.annotations().last().unwrap().kind.clone();
    for (kind, name) in [
        ("Configuración electrónica", "atomic"),
        ("Orbitales moleculares de una diatómica", "molecular_orbital"),
        ("Desdoblamiento de los orbitales d", "ligand_field"),
    ] {
        b.h.app.run(chemuson_desktop::commands::find("insert.diagram"));
        b.h.settle();
        assert!(b.h.press_button(kind), "{kind}");
        assert!(b.h.press_button("Insertar"));
        b.h.settle();
        let AnnotationKind::Diagram(value) = last(&b) else { panic!("{name}") };
        assert_eq!(value["semantic_diagram"]["kind"], name);
        assert_eq!(b.h.app.tab().unwrap().editor.selection.annotations.len(), 1);
    }
    b.h.app.run(chemuson_desktop::commands::find("insert.diagram"));
    b.h.settle();
    assert!(b.h.press_button("Cromatografía en capa fina") && b.h.press_button("Insertar"));
    b.h.settle();
    let spots = |kind: AnnotationKind| match kind {
        AnnotationKind::Plate(value) => value["lanes_data"][0]["spots"].as_array().unwrap().len(),
        _ => panic!("no es una placa"),
    };
    assert!(b.h.press_button("Añadir a la calle 1"));
    b.h.settle();
    assert_eq!(spots(last(&b)), 2);
    b.h.key("Ctrl+Z");
    assert_eq!(spots(last(&b)), 1);
    b.h.key("Ctrl+Z");
    assert_eq!(b.objects(), 3);
}
