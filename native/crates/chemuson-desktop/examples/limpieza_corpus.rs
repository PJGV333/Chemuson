//! Qué dibujo gana cada objetivo de Clean 2D, en todo lo que hay a mano.
//!
//! Sirve para saber si «retocar» —que por definición no cambia la
//! disposición— llega a elegir alguna vez un dibujo rehecho desde cero. Si no
//! lo elige nunca, pedirlos es trabajo tirado.

use std::collections::BTreeSet;
use std::path::PathBuf;

use chemuson_chemistry::redraw::{self, Aim};
use chemuson_chemistry::{formats, stereo, worker, Cancel, Service};
use chemuson_document::{load_file, Document};

const PEPTIDE: &str = "N[C@@H](Cc1ccccc1)C(=O)";

fn stretch(document: &mut Document) {
    let places: Vec<_> = document.graph().atoms().map(|a| (a.id, a.x, a.y)).collect();
    let n = places.len().max(1) as f64;
    let cx = places.iter().map(|(_, x, _)| x).sum::<f64>() / n;
    let cy = places.iter().map(|(_, _, y)| y).sum::<f64>() / n;
    document.amend(|d| {
        for (id, x, y) in &places {
            d.move_atom(*id, cx + (x - cx) * 1.25, cy + (y - cy) * 0.8);
        }
    });
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|a| a == worker::ARGUMENT) {
        return worker::serve();
    }
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    let program = if real.exists() { real } else { own };
    let service = Service::new(program, vec![worker::ARGUMENT.to_owned()]);
    let cancel = Cancel::new();

    let mut documents: Vec<(String, Document)> = Vec::new();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures");
    let mut files: Vec<PathBuf> = std::fs::read_dir(&root)
        .expect("hay ejemplos")
        .map(|entry| entry.expect("entrada").path())
        .filter(|path| path.extension().is_some_and(|e| e == "cmsn"))
        .collect();
    files.sort();
    for file in files {
        let name = file.file_stem().unwrap_or_default().to_string_lossy().into_owned();
        if let Ok(document) = load_file(&file) {
            documents.push((name, document));
        }
    }
    for (name, smiles) in [
        ("benceno", "c1ccccc1".to_owned()),
        (
            "colesterol",
            "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C".to_owned(),
        ),
        ("morfina", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O".to_owned()),
        ("cafeína", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C".to_owned()),
        ("penicilina", "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C".to_owned()),
        ("naftaleno con cadena", "CCCCCCc1ccc2ccccc2c1".to_owned()),
        ("100 átomos", PEPTIDE.repeat(9) + "O"),
        ("500 átomos", PEPTIDE.repeat(45) + "O"),
        ("900 átomos", PEPTIDE.repeat(83) + "O"),
    ] {
        let graph = formats::from_smiles(&service, &smiles).expect("se pudo leer");
        let mut document = Document::new();
        document.amend(|d| {
            for atom in graph.atoms() {
                d.add_atom(atom.clone());
            }
            for bond in graph.bonds() {
                d.add_bond(bond.clone());
            }
        });
        documents.push((name.to_owned(), document));
    }

    println!("{:<34} {:>7} {:<22} {:<22}", "caso", "átomos", "retocar elige", "limpiar elige");
    let mut tidy_redrawn = 0;
    let mut total = 0;
    for (name, mut document) in documents {
        stretch(&mut document);
        let graph = document.graph().clone();
        let length = document.settings().bond_length;
        let mut names = Vec::new();
        for molecule in stereo::molecules_of(&graph, graph.atoms().map(|a| a.id)) {
            if molecule.len() < 2 || redraw::is_projection(&graph, &molecule) {
                continue;
            }
            let pick = |aim| -> String {
                let molecule: BTreeSet<_> = molecule.iter().copied().collect();
                match redraw::layouts(&service, &graph, &molecule, length, aim, &cancel) {
                    Ok(list) => list.first().map(|l| l.name.clone()).unwrap_or_else(|| "ninguno".into()),
                    Err(fault) => format!("falló: {fault}"),
                }
            };
            names.push((molecule.len(), pick(Aim::Tidy), pick(Aim::Clean)));
        }
        for (size, tidy, clean) in names {
            total += 1;
            tidy_redrawn +=
                usize::from(tidy != "retocada" && !tidy.starts_with("falló") && tidy != "ninguno");
            println!("{name:<34} {size:>7} {tidy:<22} {clean:<22}");
        }
    }
    println!("\n«retocar» eligió un dibujo rehecho en {tidy_redrawn} de {total} moléculas.");
}
