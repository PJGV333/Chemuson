//! Mover un átomo con el puntero no llama a la química.
//!
//! Arrastrar un vértice es geometría: cambian unas coordenadas y se vuelve a
//! dibujar. Si cada paso del puntero despertara a RDKit, en una máquina
//! modesta el dibujo iría a tirones. Aquí se comprueba de la única forma que
//! no admite discusión: contando los procesos auxiliares y las tareas en
//! marcha antes y después de un arrastre largo.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};
use std::time::Duration;

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use egui::{pos2, vec2};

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
    let folder = std::env::temp_dir().join(format!("chemuson-arrastre-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

/// Lo que haya aparecido desde que se miró la última vez. Un proceso que
/// termina no es noticia —los auxiliares se apagan solos cuando llevan rato
/// sin trabajo—; uno nuevo sí.
fn new_children(before: &[u32]) -> Vec<u32> {
    children().into_iter().filter(|pid| !before.contains(pid)).collect()
}

/// Procesos hijos de éste, que es donde estaría la química.
fn children() -> Vec<u32> {
    let own = std::process::id();
    let Ok(entries) = std::fs::read_dir("/proc") else { return Vec::new() };
    let mut found: Vec<u32> = entries
        .flatten()
        .filter_map(|entry| entry.file_name().to_str().and_then(|n| n.parse::<u32>().ok()))
        .filter(|pid| {
            std::fs::read_to_string(format!("/proc/{pid}/status"))
                .unwrap_or_default()
                .lines()
                .find_map(|line| line.strip_prefix("PPid:"))
                .and_then(|v| v.trim().parse::<u32>().ok())
                == Some(own)
        })
        .collect();
    found.sort_unstable();
    found
}

#[test]
fn dragging_an_atom_never_wakes_the_chemistry() {
    let mut b = bench();
    b.h.app.insert_structure(b"C[C@H](O)CC1=CC=CC=C1".to_vec(), |_, error| panic!("{error}"));
    for _ in 0..60 {
        b.h.frame();
        b.h.app.wait_for_jobs();
        if b.h.app.tab().is_some_and(|tab| tab.editor.document.graph().atoms().len() > 5) {
            break;
        }
    }
    b.h.settle();
    let atoms = b.h.app.tab().expect("hay documento").editor.document.graph().atoms().len();
    assert!(atoms > 5, "no se insertó la estructura");

    // Desde aquí, todo lo que pase es cosa del puntero. Se cambia el
    // servicio por uno recién hecho, sin procesos en espera que reutilizar:
    // así cualquier llamada a la química tendría que arrancar un proceso
    // nuevo, y eso se ve desde fuera.
    b.h.app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let before = children();
    b.h.times.clear();
    let mut moved = 0;
    for step in 0..12 {
        let (at, was) = {
            let graph = &b.h.app.tab().expect("hay documento").editor.document;
            let atom = graph.graph().atoms().next().expect("hay átomos");
            (b.h.at(atom.x, atom.y), (atom.x, atom.y))
        };
        let away = vec2(if step % 2 == 0 { 24.0 } else { -24.0 }, 6.0);
        b.h.drag(&[at, at + away]);
        let now = {
            let graph = &b.h.app.tab().expect("hay documento").editor.document;
            let atom = graph.graph().atoms().next().expect("hay átomos");
            (atom.x, atom.y)
        };
        if now != was {
            moved += 1;
        }
    }
    assert_eq!(moved, 12, "el arrastre no movió nada, así que no prueba nada");
    assert!(b.h.app.jobs.running.is_empty(), "el arrastre dejó tareas en marcha");
    assert!(new_children(&before).is_empty(), "el arrastre llamó a la química");
    let slowest = b.h.times.iter().max().copied().unwrap_or_default();
    assert!(slowest < Duration::from_millis(120), "un fotograma del arrastre tardó {slowest:?}");

    // Y para que conste que la comprobación sabe ver una llamada: una orden
    // que sí usa la química arranca su proceso en el acto.
    b.h.app.insert_structure(b"CCO".to_vec(), |_, error| panic!("{error}"));
    for _ in 0..60 {
        b.h.frame();
        b.h.app.wait_for_jobs();
        if !new_children(&before).is_empty() {
            break;
        }
    }
    assert!(
        !new_children(&before).is_empty(),
        "la comprobación no sabe ver una llamada a la química, así que no prueba nada"
    );
}

#[test]
fn drawing_a_lasso_never_wakes_the_chemistry_either() {
    let mut b = bench();
    b.h.app.insert_structure(b"C1=CC=CC=C1".to_vec(), |_, error| panic!("{error}"));
    for _ in 0..60 {
        b.h.frame();
        b.h.app.wait_for_jobs();
        if b.h.app.tab().is_some_and(|tab| tab.editor.document.graph().atoms().len() >= 6) {
            break;
        }
    }
    b.h.settle();
    b.h.app.editor(|editor| editor.set_tool(chemuson_editor::Tool::Select));
    b.h.app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let before = children();
    let corner = b.h.at(-80.0, -80.0);
    b.h.drag(&[
        corner,
        corner + vec2(260.0, 40.0),
        corner + vec2(300.0, 260.0),
        pos2(corner.x, corner.y).to_vec2().to_pos2() + vec2(10.0, 250.0),
    ]);
    b.h.settle();
    assert!(b.h.app.jobs.running.is_empty(), "el lazo dejó tareas en marcha");
    assert!(new_children(&before).is_empty(), "el lazo arrancó un proceso auxiliar");
}
