//! `rotulos <salida.png> [escala]`
//!
//! Compone una lámina con las moléculas donde la tipografía se complica: los
//! nitrógenos de la urea y la tiourea, el nitrógeno aromático, los grupos
//! terminales, los carbonilos, los grupos cargados, un carbono oculto con
//! carga y dos etiquetas que se acercan.

use chemuson_chemistry::{worker, Service};
use chemuson_document::{Atom, Bond, Document, Point, Rect};
use chemuson_render::raster::{render, View};

/// Copia un grafo en el documento, desplazado y centrado en su casilla.
fn place(document: &mut Document, graph: &chemuson_document::MolGraph, at: Point) {
    let atoms: Vec<&Atom> = graph.atoms().collect();
    if atoms.is_empty() {
        return;
    }
    let middle = Point::new(
        atoms.iter().map(|a| a.x).sum::<f64>() / atoms.len() as f64,
        atoms.iter().map(|a| a.y).sum::<f64>() / atoms.len() as f64,
    );
    let mut ids = std::collections::HashMap::new();
    for atom in atoms {
        let mut copy = atom.clone();
        copy.x = at.x + atom.x - middle.x;
        copy.y = at.y + atom.y - middle.y;
        ids.insert(atom.id, document.add_atom(copy));
    }
    for bond in graph.bonds() {
        let (Some(a), Some(b)) = (ids.get(&bond.a1_id), ids.get(&bond.a2_id)) else { continue };
        let mut copy = bond.clone();
        (copy.a1_id, copy.a2_id) = (*a, *b);
        let _ = document.add_bond(Bond { id: 0, ..copy });
    }
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = std::path::PathBuf::from(args.first().expect("hace falta la salida"));
    let scale: f64 = args.get(1).map_or(3.0, |s| s.parse().expect("escala"));
    let service = Service::of_this_program().expect("el servicio");

    let cases: Vec<&str> = vec![
        "NC(=O)N",                 // urea
        "NC(=S)N",                 // tiourea
        "O=C(Nc1ccccc1)Nc1ccccc1", // difenilurea
        "c1ccncc1",                // piridina
        "c1cc[nH]c1",              // pirrol
        "c1cnc[nH]1",              // imidazol
        "CC(=O)OC",                // éster: carbonilo y O terminal
        "CC(=O)[O-]",              // acetato
        "C[N+](C)(C)C",            // amonio cuaternario
        "O=[N+]([O-])c1ccccc1",    // nitrobenceno
        "CS(=O)C",                 // DMSO
        "OCC(O)C(O)C(O)C(O)CO",    // etiquetas que se acercan
        "C[C+](C)C",               // carbocatión en carbono oculto
        "CC[Si](C)(C)C",           // silicio
        "FC(F)(F)S(=O)(=O)O",      // triflato
        "NCCO",                    // amina y alcohol terminales
    ];

    let (columns, step) = (4.0, 230.0);
    let mut document = Document::new();
    for (index, smiles) in cases.iter().enumerate() {
        let import = chemuson_desktop::chemistry::read(&service, smiles.as_bytes())
            .unwrap_or_else(|error| panic!("{smiles}: {error}"));
        let (row, column) = ((index as f64 / columns).floor(), (index as f64) % columns);
        for graph in &import.graphs {
            place(&mut document, graph, Point::new(column * step, row * step));
        }
    }
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().unwrap_or(Rect::new(0.0, 0.0, 10.0, 10.0)).grown(14.0);
    let view = View { origin: Point::new(area.x, area.y), scale };
    let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
    let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
    std::fs::write(&out, chemuson_render::png::encode(&pixmap, scale).expect("el png")).expect("escribir");
    println!("{} moléculas, {w}x{h}, en {}", cases.len(), out.display());
}
