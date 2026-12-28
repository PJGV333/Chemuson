//! Cuánto cuesta armar la escena de un documento grande, por partes.
use std::time::Instant;

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

const PEPTIDE: &str = "N[C@@H](Cc1ccccc1)C(=O)";

fn main() {
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let repeats: usize = std::env::args().nth(1).map_or(83, |n| n.parse().expect("veces"));
    let folder = std::env::temp_dir().join(format!("chemuson-escena-{}", std::process::id()));
    let app = App::new(Folders { config: folder.join("c"), state: folder.join("s") });
    let mut h = Harness::new(app, 1600.0, 900.0, 1.0);
    let smiles = PEPTIDE.repeat(repeats) + "O";
    h.app.insert_structure(smiles.into_bytes(), |_, e| panic!("{e}"));
    for _ in 0..600 {
        h.frame();
        h.app.wait_for_jobs();
        if h.app.tab().is_some_and(|t| !t.editor.document.graph().is_empty()) {
            break;
        }
    }
    h.settle();
    let document = h.app.tab().expect("documento").editor.document.clone();
    let graph = document.graph();
    println!("{} átomos, {} enlaces", graph.atoms().len(), graph.bonds().len());
    for round in 0..6 {
        let start = Instant::now();
        let scene = chemuson_render::build(&document);
        println!("vuelta {round}: armar la escena {:?}, {} nodos", start.elapsed(), scene.nodes.len());
    }
    let _ = std::fs::remove_dir_all(&folder);
}
