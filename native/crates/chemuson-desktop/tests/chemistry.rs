//! Órdenes químicas de la aplicación completa, con su proceso auxiliar.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};
use std::time::{Duration, Instant};

use chemuson_chemistry::{worker, Service};
use chemuson_clipboard::Content;
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::prefs::Panel;
use chemuson_document::{load_file, BondStereo, BondStyle, Document};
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
    let folder = std::env::temp_dir().join(format!("chemuson-quimica-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures").join(name)
}

impl Bench {
    fn document(&self) -> &Document {
        &self.h.app.tab().unwrap().editor.document
    }

    /// Espera a los trabajos y dibuja su resultado.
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

    fn insert(&mut self, text: &str) {
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn open(&mut self, path: &std::path::Path) {
        self.h.app.open_path(path);
        self.settle();
    }

    fn labels(&self) -> Vec<String> {
        self.document().graph().atoms().filter_map(|a| a.stereo_cip.clone()).collect()
    }

    /// Copia en un formato y devuelve el texto copiado, pegándolo como texto.
    fn copied(&mut self, id: &str) -> String {
        self.run(id);
        self.h.app.clip_text().expect("se copió un texto")
    }
}

#[test]
fn a_structure_goes_in_and_out_as_text() {
    let mut b = bench();
    b.h.key("Ctrl+I");
    b.h.text("CC(=O)Oc1ccccc1C(=O)O");
    b.h.key("Ctrl+Enter");
    b.settle();
    assert_eq!(b.document().graph().atoms().len(), 13);
    assert_eq!(b.copied("copy.inchikey"), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
    assert!(b.copied("copy.mol").contains("V2000"));

    // Lo copiado como SMILES vuelve a ser una estructura al pegarlo.
    b.copied("copy.smi");
    b.h.key("Ctrl+N");
    b.h.key("Ctrl+V");
    b.settle();
    assert_eq!((b.document().graph().atoms().len(), b.document().annotations().len()), (13, 0));

    // Una frase, no.
    let content = Content { mime: "text/plain;charset=utf-8".into(), data: b"Rendimiento del 78 %".to_vec() };
    b.h.app.paste_content(content);
    b.settle();
    assert_eq!((b.document().graph().atoms().len(), b.document().annotations().len()), (13, 1));
}

#[test]
fn the_panel_shows_the_analysis_of_what_is_selected() {
    let mut b = bench();
    b.insert("CCBr");
    b.h.app.show_panel(Panel::Analysis);
    b.settle();
    let result = b.h.app.analysis.result().unwrap().clone().unwrap();
    assert_eq!(result["formula"], "C2H5Br");
    let peaks: Vec<(f64, f64)> = result["peaks"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| (p["mz"].as_f64().unwrap(), p["percent"].as_f64().unwrap()))
        .collect();
    assert!((peaks[0].0 - 107.9575).abs() < 1e-3, "{peaks:?}");
    let heavy = peaks.iter().find(|p| (p.0 - 109.9554).abs() < 2e-3).expect("M+2 del bromo");
    assert!((heavy.1 - 97.3).abs() < 0.6, "{peaks:?}");
}

#[test]
fn descriptors_follow_the_drawing_in_the_same_step() {
    let mut b = bench();
    b.insert("C[C@H](N)C(=O)O");
    assert_eq!(b.labels(), ["S"]);
    let steps = b.document().undo_name().map(str::to_owned);
    // Se invierte la cuña a mano: el descriptor cambia con ella.
    let wedge = b.document().graph().bonds().find(|b| b.style != BondStyle::Plain).unwrap().clone();
    b.h.app.change(|d, _| {
        d.edit_bond(wedge.id, |bond| {
            (bond.style, bond.stereo) = match bond.style {
                BondStyle::Wedge => (BondStyle::Hashed, BondStereo::Down),
                _ => (BondStyle::Wedge, BondStereo::Up),
            }
        })
    });
    b.settle();
    assert_eq!(b.labels(), ["R"]);
    b.h.key("Ctrl+Z");
    b.settle();
    assert_eq!(b.labels(), ["S"]);
    assert_eq!(b.document().undo_name().map(str::to_owned), steps);
    b.h.key("Ctrl+Y");
    b.settle();
    assert_eq!(b.labels(), ["R"]);
}

#[test]
fn an_old_document_is_resolved_saved_and_reopened() {
    let mut b = bench();
    let path = b.folder.join("antiguo.cmsn");
    std::fs::copy(fixture("cmsn_beta4_two_molecules.cmsn"), &path).unwrap();
    b.open(&path);
    let before: Vec<_> = b.document().graph().atoms().cloned().collect();
    assert!(b.document().stereo().needs_attention());
    assert!(!b.document().is_modified(), "comprobar no es editar");
    assert_eq!(b.h.app.prefs.panel, Panel::Issues);
    let pending = b.document().stereo().pending_reviews.len();
    assert_eq!(pending, 2);

    // Se decide una molécula, se guarda a medias y se vuelve a abrir.
    assert!(b.h.press_button("Dejar como está"));
    b.settle();
    assert_eq!(b.document().stereo().pending_reviews.len(), pending - 1);
    b.h.key("Ctrl+S");
    b.h.key("Ctrl+W");
    b.open(&path);
    assert_eq!(b.document().stereo().pending_reviews.len(), pending - 1);

    assert!(b.h.press_button("Reflejar"));
    b.settle();
    assert!(!b.document().stereo().needs_attention(), "{:?}", b.document().stereo());
    b.h.key("Ctrl+S");
    let saved = load_file(&path).unwrap();
    assert!(!saved.stereo().needs_attention());
    assert_eq!(saved.graph().atoms().len(), before.len());
    let moved =
        saved.graph().atoms().zip(&before).filter(|(a, b)| (a.x - b.x).hypot(a.y - b.y) > 1e-6).count();
    assert!(moved > 0 && moved < before.len(), "sólo se refleja la molécula elegida");
}

#[test]
fn chemical_files_open_and_export() {
    let mut b = bench();
    b.insert("OC(=O)/C=C/C(=O)O\n[Na+].[Cl-]\nC[C@@H](O)C(=O)O");
    let atoms = b.document().graph().atoms().len();
    let key = b.copied("copy.inchikey");
    for format in ["mol", "sdf", "cml"] {
        let path = b.folder.join(format!("salida.{format}"));
        let id = b.h.app.tab().unwrap().id;
        b.h.app.export(id, format, &path);
        b.settle();
        b.open(&path);
        assert_eq!(b.document().graph().atoms().len(), atoms, "{format}");
        assert_eq!(b.copied("copy.inchikey"), key, "{format}");
        assert!(b.document().is_modified() && b.h.app.tab().unwrap().path.is_none());
        b.h.app.close_tab(b.h.app.active);
    }
    // Un archivo roto se explica y no abre nada.
    let path = b.folder.join("roto.mol");
    std::fs::write(&path, "esto no es un MOL").unwrap();
    let tabs = b.h.app.tabs.len();
    b.open(&path);
    assert!(b.h.app.toast.as_ref().is_some_and(|t| t.error));
    assert_eq!(b.h.app.tabs.len(), tabs);
}

#[test]
fn a_large_molecule_moves_while_a_calculation_runs() {
    let mut b = bench();
    let peptide = "C[C@@H](C(=O)NCC(=O)N[C@@H](Cc1ccccc1)C(=O)O)NC(=O)".to_owned()
        + &"[C@H](CCCCN)NC(=O)[C@H](Cc1ccc(O)cc1)NC(=O)".repeat(4)
        + "C";
    b.insert(&peptide);
    let atoms = b.document().graph().atoms().len();
    assert!(atoms > 90);
    let graph = b.document().graph().clone();
    let cancel = b.h.app.work(
        "Modelo 3D",
        move |service, cancel| {
            let request = chemuson_chemistry::prepare::payload(&graph, "graph_conformer3d");
            service.request_with(&request, Duration::from_secs(60), cancel, |_| {}).is_err()
        },
        |app, cancelled| app.say(if cancelled { "cancelado" } else { "terminado" }),
    );
    b.h.times.clear();
    for step in 0..3 {
        let (at, before) = {
            let atom = b.document().graph().atoms().next().unwrap();
            (b.h.at(atom.x, atom.y), atom.x)
        };
        b.h.drag(&[at, at + vec2(if step % 2 == 0 { 30.0 } else { -30.0 }, 8.0)]);
        assert_ne!(b.document().graph().atoms().next().unwrap().x, before);
    }
    let slowest = b.h.times.iter().max().copied().unwrap();
    assert!(slowest < Duration::from_millis(400), "un fotograma tardó {slowest:?}");
    // Cancelar, cerrar y empezar otro: nada del anterior aparece en el nuevo.
    cancel.cancel();
    b.h.app.close_tab(0);
    let started = Instant::now();
    b.settle();
    assert!(started.elapsed() < Duration::from_secs(5));
    assert!(b.document().is_empty() && !b.document().is_modified());
    assert!(b.h.app.jobs.running.is_empty());
}

#[test]
fn templates_are_placed_joined_saved_and_shared() {
    let mut b = bench();
    let list = chemuson_desktop::templates::included();
    assert!(list.len() > 80);
    let expected = [
        ("β-D-Glucosa, Haworth", "C6H12O6"),
        ("D-Glucosa, Fischer", "C6H12O6"),
        ("β-D-Ribosa, Haworth", "C5H10O5"),
        ("Ciclohexano en silla", "C6H12"),
        ("Colesterol", "C27H46O"),
        ("L-Triptófano", "C11H12N2O2"),
    ];
    for (name, formula) in expected {
        let template = list.iter().find(|t| t.name == name).unwrap();
        let graph = template.fragment.document().graph().clone();
        let service = b.h.app.jobs.service.clone();
        let value = chemuson_chemistry::formats::summary(&service, &graph, &Default::default()).unwrap();
        assert_eq!(value["formula"], formula, "{name}");
    }

    // Se coloca con un clic y otra se une a uno de sus átomos.
    let benzene = list.iter().find(|t| t.name == "Benceno").unwrap();
    b.h.app.use_template(benzene);
    b.h.click(b.h.at(300.0, 300.0));
    assert_eq!(b.document().graph().atoms().len(), 6);
    let atom = b.document().graph().atoms().next().unwrap().clone();
    b.h.app.use_template(benzene);
    b.h.click(b.h.at(atom.x, atom.y));
    let graph = b.document().graph();
    assert_eq!((graph.atoms().len(), graph.bonds().len()), (12, 13), "bifenilo");

    // Se guarda, se exporta y se importa en otra instalación.
    b.h.key("Ctrl+A");
    b.run("template.save");
    b.h.text("Mi bifenilo");
    b.h.key("Enter");
    let file = b.folder.join("biblioteca.json");
    b.h.app.export_templates(&file);
    b.settle();
    let mut other = bench();
    other.h.app.import_templates(&file);
    other.settle();
    assert_eq!(other.h.app.library.own[0].name, "Mi bifenilo");
    assert_eq!(other.h.app.library.own[0].fragment.document().graph().atoms().len(), 12);
    // Repetir la importación no duplica nada.
    other.h.app.import_templates(&file);
    other.settle();
    assert_eq!(other.h.app.library.own.len(), 1);

    // La biblioteca de la versión en Python se lee, y su R/S queda por decidir.
    other.h.app.import_templates(&fixture("template_library_beta4_handdrawn.json"));
    other.settle();
    let pending =
        |t: &&chemuson_desktop::templates::Template| t.fragment.document().stereo().needs_attention();
    let doubtful = other.h.app.library.own.iter().find(pending).unwrap().clone();
    other.h.app.use_template(&doubtful);
    other.h.click(other.h.at(300.0, 300.0));
    other.settle();
    assert!(other.document().stereo().needs_attention());
}

#[test]
fn cleaning_keeps_the_molecule_and_undoes_in_one_step() {
    let mut b = bench();
    b.insert("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O\nC/C=C/C(=O)O");
    let key = b.copied("copy.inchikey");
    // Se deforma como si se hubiera dibujado con mal pulso.
    let atoms: Vec<_> = b.document().graph().atoms().map(|a| (a.id, a.x, a.y)).collect();
    b.h.app.change(|d, _| {
        d.begin("Deformar");
        for (i, (id, x, y)) in atoms.iter().enumerate() {
            let shake = |n: usize| ((i * n) % 17) as f64 - 8.0;
            d.move_atom(*id, x + shake(7), y + shake(11));
        }
        d.commit();
    });
    b.settle();
    let crooked: Vec<_> = b.document().graph().atoms().map(|a| (a.x, a.y)).collect();
    let spread = |d: &Document| {
        let lengths: Vec<f64> = d
            .graph()
            .bonds()
            .map(|bond| {
                let (a, c) = (d.graph().atom(bond.a1_id).unwrap(), d.graph().atom(bond.a2_id).unwrap());
                (a.x - c.x).hypot(a.y - c.y)
            })
            .collect();
        lengths.iter().map(|l| (l - 40.0).abs()).fold(0.0, f64::max)
    };
    assert!(spread(b.document()) > 5.0);
    b.h.app.editor(|e| e.select(Default::default()));
    for keys in ["Ctrl+K", "Ctrl+Shift+K"] {
        b.h.key(keys);
        b.settle();
        assert!(spread(b.document()) < 1.0, "{keys}: {}", spread(b.document()));
        assert_eq!(b.copied("copy.inchikey"), key, "{keys}");
        b.h.key("Ctrl+Z");
        b.settle();
        let now: Vec<_> = b.document().graph().atoms().map(|a| (a.x, a.y)).collect();
        assert_eq!(now, crooked, "{keys}");
    }
    let mut seen = Vec::new();
    for _ in 0..3 {
        b.h.key("Ctrl+Alt+K");
        b.settle();
        assert_eq!(b.copied("copy.inchikey"), key);
        let shape: Vec<_> = b.document().graph().atoms().map(|a| (a.x as i64, a.y as i64)).collect();
        assert!(!seen.contains(&shape), "propuesta repetida");
        seen.push(shape);
    }
}

/// Nombre a estructura: con un nombre de la lista interna no sale a la red.
#[test]
fn a_name_becomes_a_structure_and_is_inserted() {
    let mut b = bench();
    b.run("structure.name");
    b.h.app.dialog = match b.h.app.dialog.take() {
        Some(chemuson_desktop::dialogs::Dialog::Name(mut search)) => {
            search.text = "cafeína".into();
            Some(chemuson_desktop::dialogs::Dialog::Name(search))
        }
        other => panic!("no se abrió el diálogo: {}", other.is_some()),
    };
    b.h.settle();
    assert!(b.h.press_button("Buscar"));
    b.settle();
    assert!(b.h.press_button("Insertar"));
    b.settle();
    assert_eq!(b.document().graph().atoms().count(), 14);
    assert_eq!(b.copied("copy.smi").replace('\n', ""), "CN1C=NC2=C1C(=O)N(C)C(=O)N2C");
    // La estructura entra en un solo paso de deshacer.
    b.h.key("Ctrl+Z");
    b.settle();
    assert_eq!(b.document().graph().atoms().count(), 0);
}

/// Las partes variables de un dibujo de Markush se resumen en el análisis.
#[test]
fn r_groups_and_polymer_repeats_are_listed() {
    let mut b = bench();
    b.insert("CCO");
    let last = b.document().graph().atoms().next_back().unwrap().id;
    b.h.app.change(|d, _| chemuson_editor::drawing::relabel(d, last, "R1", true));
    b.settle();
    b.h.app.change(|d, _| {
        d.begin("Sustituyentes");
        d.edit_atom(last, |a| a.r_group_substituents = vec!["Me".into(), "Et".into()]);
        d.commit();
    });
    b.run("panel.analysis");
    b.settle();
    let shown = b.h.labels();
    assert!(shown.iter().any(|text| text.contains("R1: Me, Et")), "{shown:?}");
}

#[test]
fn a_hydrogen_halide_arrives_with_its_hydrogen_drawn() {
    // El SMILES «Cl» quiere decir cloruro de hidrógeno. ChemUSON no deduce
    // hidrógenos en los halógenos, así que si no se dibujara se perdería: la
    // hoja mostraría un cloro suelto y la fórmula sería otra.
    let mut b = bench();
    b.insert("Cl");
    let graph = b.document().graph();
    let elements: Vec<&str> = graph.atoms().map(|atom| atom.element.as_str()).collect();
    assert_eq!(elements.len(), 2, "llegó {elements:?} en vez del hidrácido entero");
    assert!(elements.contains(&"Cl") && elements.contains(&"H"), "falta algo en {elements:?}");
    assert_eq!(graph.bonds().len(), 1, "el hidrógeno tiene que venir unido");
    assert!(graph.valence_issues().is_empty(), "un hidrácido completo no tiene nada que avisar");
}

#[test]
fn an_ordinary_molecule_does_not_grow_hydrogens() {
    // Lo anterior no debe llenar de hidrógenos lo que ya se deduce solo.
    let mut b = bench();
    b.insert("CCO");
    let graph = b.document().graph();
    assert_eq!(graph.atoms().len(), 3, "el etanol se dibuja con tres átomos");
    assert_eq!(graph.atoms().filter(|atom| atom.element == "H").count(), 0);
}

#[test]
fn cleaning_right_after_moving_still_cleans() {
    // Mover átomos hace que se vuelva a deducir la estereoquímica. Ese trabajo
    // va por su cuenta y puede terminar mientras Clean 2D calcula: al escribir
    // el descriptor R/S nuevo, la limpieza se descartaba con «el dibujo cambió
    // mientras se limpiaba» aunque el dibujo fuese exactamente el que se
    // mandó limpiar.
    let mut b = bench();
    b.insert("C[C@H](O)C(=O)O");
    let was = b.labels();
    assert!(!was.is_empty(), "hace falta una estructura con centro R/S");

    // Se intercambian dos vecinos del centro: el dibujo pasa a leerse al
    // revés, así que la estereoquímica tendrá un descriptor nuevo que escribir.
    let places: Vec<(chemuson_document::AtomId, f64, f64)> =
        b.document().graph().atoms().map(|atom| (atom.id, atom.x, atom.y)).collect();
    let center = b
        .document()
        .graph()
        .atoms()
        .find(|atom| atom.stereo_cip.is_some())
        .map(|atom| atom.id)
        .expect("el centro");
    let around: Vec<chemuson_document::AtomId> =
        b.document().graph().neighbors(center).map(|(_, other)| other.id).take(2).collect();
    b.h.app.editor(|editor| {
        editor.edit(|document, _| {
            document.begin("Intercambiar");
            let find = |id: chemuson_document::AtomId| {
                places.iter().find(|(other, _, _)| *other == id).map(|(_, x, y)| (*x, *y)).expect("sitio")
            };
            let (first, second) = (find(around[0]), find(around[1]));
            document.move_atom(around[0], second.0, second.1);
            document.move_atom(around[1], first.0, first.1);
            // Y se estira el resto, para que además haya algo que limpiar.
            for (id, x, y) in &places {
                if *id == around[0] || *id == around[1] {
                    continue;
                }
                document.move_atom(*id, x + (y - 500.0) * 0.35, y - (x - 400.0) * 0.25);
            }
            document.commit();
        });
    });
    let swapped: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();

    // Un fotograma deja encargada la estereoquímica del dibujo nuevo, y la
    // orden de limpiar llega con ese trabajo aún en vuelo.
    b.h.frame();
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    b.settle();

    let after: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    let said = b.h.app.toast.as_ref().map(|toast| toast.text.clone()).unwrap_or_default();
    assert!(!said.contains("cambió mientras se limpiaba"), "se descartó la limpieza: {said}");
    assert_ne!(after, swapped, "el dibujo se quedó como estaba: {said}");
    assert!(!b.labels().is_empty(), "la limpieza no puede perder los descriptores");
}

/// Estira un dibujo para que la limpieza tenga trabajo, y devuelve dónde quedó.
fn stretch(b: &mut Bench) -> Vec<(f64, f64)> {
    let places: Vec<(chemuson_document::AtomId, f64, f64)> =
        b.document().graph().atoms().map(|atom| (atom.id, atom.x, atom.y)).collect();
    b.h.app.editor(|editor| {
        editor.edit(|document, _| {
            document.begin("Estirar");
            for (id, x, y) in &places {
                document.move_atom(*id, x + (y - 500.0) * 0.35, y - (x - 400.0) * 0.25);
            }
            document.commit();
        });
    });
    b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect()
}

#[test]
fn two_cleans_in_a_row_leave_one_drawing() {
    // Pulsar Ctrl+K dos veces seguidas lanza dos cálculos. El segundo sale de
    // un dibujo que el primero va a cambiar, así que debe descartarse solo:
    // lo que no puede pasar es que se apliquen los dos a medias.
    let mut b = bench();
    b.insert("C1CCCCC1CCC");
    let stretched = stretch(&mut b);
    b.h.frame();
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    b.settle();

    let after: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    assert_ne!(after, stretched, "ninguna de las dos limpió");
    // Y el dibujo que queda está limpio: limpiarlo otra vez no lo mueve.
    b.run("structure.clean");
    let again: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    let moved = after
        .iter()
        .zip(&again)
        .map(|((x1, y1), (x2, y2))| ((x1 - x2).powi(2) + (y1 - y2).powi(2)).sqrt())
        .fold(0.0_f64, f64::max);
    assert!(moved < 1.0, "la segunda limpieza movió el dibujo {moved:.2} px");
}

#[test]
fn undoing_during_a_clean_keeps_what_was_undone() {
    // Deshacer mientras se limpia devuelve el dibujo anterior. El resultado
    // que llega después describe otro dibujo y no puede aplicarse encima.
    let mut b = bench();
    b.insert("C1CCCCC1CCC");
    let original: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    let stretched = stretch(&mut b);
    assert_ne!(stretched, original);
    b.h.frame();
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    b.h.app.run(chemuson_desktop::commands::find("edit.undo"));
    b.settle();

    let after: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    assert_eq!(after, original, "la limpieza se aplicó sobre lo deshecho");
}

#[test]
fn closing_a_tab_while_it_is_being_cleaned_is_harmless() {
    // El resultado llega cuando ya no hay a quién dárselo: ni se aplica a otra
    // pestaña ni se cae la aplicación.
    let mut b = bench();
    b.run("file.new");
    let other = b.h.app.tab().expect("la pestaña nueva").id;
    b.insert("C1CCCCC1CCC");
    stretch(&mut b);
    b.h.frame();
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    let index = b.h.app.active;
    b.h.app.close_tab(index);
    assert_ne!(b.h.app.tab().expect("queda otra").id, other, "no se cerró la pestaña");
    b.settle();

    assert!(b.document().graph().is_empty(), "la limpieza entró en la pestaña que quedaba");
}

#[test]
fn rotating_right_after_pasting_turns_what_was_pasted() {
    // Pegar deja encargada la estereoquímica de lo pegado. Girar enseguida no
    // puede perderse ni girar otra cosa: lo pegado queda seleccionado y es lo
    // que gira.
    let mut b = bench();
    b.insert("C[C@H](O)C(=O)O");
    b.run("edit.select_all");
    b.run("edit.copy");
    b.run("file.new");
    b.h.app.paste();
    // Sin esperar: la orden de girar llega con la química aún en vuelo.
    b.h.app.run(chemuson_desktop::commands::find("arrange.right_90"));
    b.settle();

    let graph = b.document().graph();
    assert_eq!(graph.atoms().count(), 6, "lo pegado no está entero");
    // Girar 90° deja el dibujo más alto que ancho, o al revés que antes.
    let xs: Vec<f64> = graph.atoms().map(|atom| atom.x).collect();
    let ys: Vec<f64> = graph.atoms().map(|atom| atom.y).collect();
    let span =
        |v: &[f64]| v.iter().cloned().fold(f64::MIN, f64::max) - v.iter().cloned().fold(f64::MAX, f64::min);
    assert!(span(&ys) > span(&xs), "no giró: ancho {:.1}, alto {:.1}", span(&xs), span(&ys));
    assert!(!b.labels().is_empty(), "lo pegado perdió sus descriptores");
}

#[test]
fn the_app_survives_the_chemistry_service_dying() {
    // Si el proceso auxiliar se muere —lo mata el sistema, se queda sin
    // memoria—, la petición siguiente levanta otro y la aplicación sigue
    // respondiendo. No se pierde el documento ni se queda colgada la orden.
    let mut b = bench();
    b.insert("C1CCCCC1CCC");
    let waiting = b.h.app.jobs.service.waiting();
    assert!(!waiting.is_empty(), "debería quedar un proceso en espera");
    for pid in &waiting {
        // SIGKILL por el mismo camino que usaría el sistema.
        std::process::Command::new("kill").arg("-9").arg(pid.to_string()).status().expect("kill");
    }
    std::thread::sleep(Duration::from_millis(50));

    let stretched = stretch(&mut b);
    b.run("structure.clean");
    let after: Vec<(f64, f64)> = b.document().graph().atoms().map(|atom| (atom.x, atom.y)).collect();
    assert_ne!(after, stretched, "no se recuperó del proceso muerto");
    assert_eq!(b.document().graph().atoms().count(), 9, "el documento quedó entero");
}

#[test]
fn a_result_lands_in_its_own_tab_not_in_the_one_on_screen() {
    // Mandar limpiar y cambiar de documento: el resultado es de la pestaña que
    // lo pidió, aunque para entonces se esté mirando otra.
    let mut b = bench();
    b.insert("C1CCCCC1CCC");
    let mine = b.h.app.tab().expect("la pestaña").id;
    let stretched = stretch(&mut b);
    b.h.frame();
    b.h.app.run(chemuson_desktop::commands::find("structure.clean"));
    b.run("file.new");
    b.insert("CCO");
    b.settle();

    let there = b.h.app.tabs.iter().find(|tab| tab.id == mine).expect("sigue abierta");
    let after: Vec<(f64, f64)> = there.editor.document.graph().atoms().map(|a| (a.x, a.y)).collect();
    assert_ne!(after, stretched, "la limpieza se perdió al cambiar de pestaña");
    assert_eq!(b.document().graph().atoms().count(), 3, "la pestaña de delante es la del etanol");
}

#[test]
fn crowded_labels_do_not_sit_on_top_of_each_other() {
    // Un poliol tiene un OH por carbono y poco sitio entre ellos. Dos rótulos
    // superpuestos no se leen, y el que los coloca tiene que notarlo.
    let mut b = bench();
    b.insert("OCC(O)C(O)C(O)C(O)CO");
    let scene = chemuson_render::build(b.document());
    let mut labels: Vec<(chemuson_document::AtomId, [f64; 4])> = Vec::new();
    for node in &scene.nodes {
        let chemuson_render::ObjectRef::Atom(id) = node.object else { continue };
        let mut ink = [f64::MAX, f64::MAX, f64::MIN, f64::MIN];
        for prim in &node.prims {
            let box_of = chemuson_render::Prim::bounds(prim);
            ink =
                [ink[0].min(box_of.x0), ink[1].min(box_of.y0), ink[2].max(box_of.x1), ink[3].max(box_of.y1)];
        }
        if ink[2] > ink[0] && ink[3] > ink[1] {
            labels.push((id, ink));
        }
    }
    assert!(labels.len() >= 6, "esperaba los seis OH, hay {}", labels.len());
    let area = |r: [f64; 4]| (r[2] - r[0]) * (r[3] - r[1]);
    for (i, (first, one)) in labels.iter().enumerate() {
        for (second, other) in labels.iter().skip(i + 1) {
            let shared =
                [one[0].max(other[0]), one[1].max(other[1]), one[2].min(other[2]), one[3].min(other[3])];
            let overlap = if shared[2] > shared[0] && shared[3] > shared[1] { area(shared) } else { 0.0 };
            let part = overlap / area(*one).min(area(*other));
            assert!(part < 0.05, "los rótulos de {first} y {second} se pisan en un {:.0} %", part * 100.0);
        }
    }
}
