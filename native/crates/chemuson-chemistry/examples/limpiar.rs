//! `limpiar entrada.cmsn salida.cmsn [retocar]`: aplica Clean 2D y cuenta cómo.

use std::time::Instant;

use chemuson_chemistry::{formats, redraw, stereo, Cancel, Service};
use chemuson_document::{load_file, persistence, Document};

fn crooked(service: &Service, text: &str) -> Document {
    let mut document = Document::new();
    document.begin("Dibujo");
    let mut seed = 7u64;
    let mut noise = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
    };
    for (i, smiles) in text.lines().filter(|line| !line.trim().is_empty()).enumerate() {
        let graph = formats::from_smiles(service, smiles).unwrap();
        let (sin, cos) = (noise() * 3.1f64).sin_cos();
        let (x, y) = ((i % 4) as f64 * 380.0, (i / 4) as f64 * 330.0);
        let mut ids = std::collections::HashMap::new();
        for atom in graph.atoms() {
            let mut copy = atom.clone();
            copy.x = x + atom.x * cos - atom.y * sin + noise() * 9.0;
            copy.y = y + atom.x * sin + atom.y * cos + noise() * 9.0;
            ids.insert(atom.id, document.add_atom(copy));
        }
        for bond in graph.bonds() {
            let mut copy = bond.clone();
            (copy.a1_id, copy.a2_id) = (ids[&bond.a1_id], ids[&bond.a2_id]);
            document.add_bond(copy);
        }
    }
    document.commit();
    document
}

fn main() {
    let arguments: Vec<String> = std::env::args().collect();
    let program = std::env::current_exe().unwrap().with_file_name("../chemuson-servicio");
    let service = Service::new(program, Vec::new());
    // Con un .smi se parte de esos SMILES girados y dibujados con mal pulso.
    let mut document = if arguments[1].ends_with(".smi") {
        crooked(&service, &std::fs::read_to_string(&arguments[1]).unwrap())
    } else {
        load_file(arguments[1].as_ref()).unwrap()
    };
    persistence::save_file(format!("{}.antes.cmsn", arguments[2]).as_ref(), &document).unwrap();
    let aim = if arguments.len() > 3 { redraw::Aim::Tidy } else { redraw::Aim::Clean };
    let everyone: Vec<i64> = document.graph().atoms().map(|atom| atom.id).collect();
    for molecule in stereo::molecules_of(document.graph(), everyone) {
        let started = Instant::now();
        let length = document.settings().bond_length;
        let list =
            redraw::layouts(&service, document.graph(), &molecule, length, aim, &Cancel::new()).unwrap();
        println!("{} átomos, {:?}", molecule.len(), started.elapsed());
        for layout in &list {
            println!("   {:22} defectos {:7.2}  cambio {:.2}", layout.name, layout.quality, layout.change);
        }
        if let Some(best) = list.first() {
            let new = redraw::apply(document.graph(), best);
            document.begin("Limpiar");
            for id in best.positions.keys() {
                let atom = new.atom(*id).unwrap().clone();
                document.move_atom(*id, atom.x, atom.y);
            }
            for (id, wedge) in &best.wedges {
                document.edit_bond(*id, |bond| redraw::set_wedge(bond, *wedge));
            }
            document.commit();
        }
    }
    persistence::save_file(arguments[2].as_ref(), &document).unwrap();
}
