//! `numeros <carpeta>`
//!
//! Lámina de las tres numeraciones sobre las mismas moléculas: la gráfica
//! (por posición), la química (la del nombre) y una propia escrita a mano.

use std::collections::BTreeMap;

use chemuson_chemistry::{formats, naming, worker, Service};
use chemuson_document::numbering::Numbering;
use chemuson_document::{Atom, Bond, Document, Point};
use chemuson_render::raster::{render, View};

fn place(
    document: &mut Document,
    graph: &chemuson_document::MolGraph,
    at: Point,
) -> BTreeMap<chemuson_document::AtomId, chemuson_document::AtomId> {
    let atoms: Vec<&Atom> = graph.atoms().collect();
    let count = atoms.len() as f64;
    let middle = Point::new(
        atoms.iter().map(|a| a.x).sum::<f64>() / count,
        atoms.iter().map(|a| a.y).sum::<f64>() / count,
    );
    let mut ids = BTreeMap::new();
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
    ids
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let folder = std::path::PathBuf::from(std::env::args().nth(1).expect("hace falta la carpeta"));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let service = Service::of_this_program().expect("el servicio");
    let cancel = chemuson_chemistry::client::Cancel::default();
    let cases = ["c1ccncc1", "CCCO", "Cc1ccccc1C", "OC(=O)CCC(=O)O"];

    for (file, kind) in [("grafica.png", "gráfica"), ("quimica.png", "química"), ("propia.png", "propia")] {
        let mut document = Document::new();
        document.edit_settings(|settings| settings.numbering = Numbering::Atoms);
        let mut written: BTreeMap<chemuson_document::AtomId, String> = BTreeMap::new();
        for (index, smiles) in cases.iter().enumerate() {
            let graph = formats::from_smiles(&service, smiles).expect("se lee");
            let at = Point::new(180.0 + (index % 2) as f64 * 240.0, 150.0 + (index / 2) as f64 * 200.0);
            let ids = place(&mut document, &graph, at);
            match kind {
                "química" => {
                    let name = naming::name(&service, &graph, &cancel).ok().flatten();
                    if let Some(name) = name {
                        println!("{smiles:18} {}", name.text);
                        for (id, at) in &name.locants {
                            if let Some(new) = ids.get(id) {
                                written.insert(*new, at.to_string());
                            }
                        }
                    }
                }
                "propia" => {
                    for (position, new) in ids.values().enumerate() {
                        written.insert(
                            *new,
                            format!("{}{}", position + 1, if index % 2 == 0 { "'" } else { "a" }),
                        );
                    }
                }
                _ => {}
            }
        }
        document.set_atom_numbers(written);
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().unwrap_or(chemuson_document::Rect::new(0.0, 0.0, 10.0, 10.0)).grown(16.0);
        let scale = 2.0;
        let view = View { origin: Point::new(area.x, area.y), scale };
        let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
        let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
        let path = folder.join(file);
        std::fs::write(&path, chemuson_render::png::encode(&pixmap, scale).expect("el png"))
            .expect("escribir");
        println!("numeración {kind}: {} ({w}x{h})", path.display());
    }
}
