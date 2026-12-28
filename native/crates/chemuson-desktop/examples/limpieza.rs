//! En qué se va el tiempo de Clean 2D, fase por fase.
//!
//! La comparación con la versión Python —9123 ms en Python puro, 2004 ms en
//! el híbrido, 3494 ms aquí, con 914 átomos— no se puede leer sin esto: la
//! versión nativa hace más trabajo. Deriva la estereoquímica antes, pide los
//! dibujos candidatos, y vuelve a derivar la estereoquímica de cada dibujo
//! que se plantea aceptar para comprobar que la molécula sigue siendo la
//! misma. Esa comprobación no estaba en la versión Python.
//!
//!     limpieza [salida.json]

use std::collections::BTreeSet;
use std::path::PathBuf;
use std::time::Instant;

use chemuson_chemistry::redraw::{self, Aim};
use chemuson_chemistry::{formats, stereo, worker, Cancel, Service};
use chemuson_document::Document;
use serde_json::{json, Map, Value};

const PEPTIDE: &str = "N[C@@H](Cc1ccccc1)C(=O)";

/// Kilobytes de un campo de /proc, en MiB.
fn kb(file: &str, field: &str) -> f64 {
    std::fs::read_to_string(file)
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with(field))
                .and_then(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        })
        .map(|value| value / 1024.0)
        .unwrap_or(0.0)
}

fn rss_mib() -> f64 {
    kb("/proc/self/status", "VmRSS:")
}

fn round(value: f64) -> f64 {
    (value * 100.0).round() / 100.0
}

/// El mismo estirado que usan las medidas: conserva la configuración, así que
/// Clean 2D no se niega a redibujar, pero deja algo que arreglar.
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

fn time<T>(what: impl FnOnce() -> T) -> (T, f64) {
    let start = Instant::now();
    let value = what();
    (value, start.elapsed().as_secs_f64() * 1000.0)
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|a| a == worker::ARGUMENT) {
        return worker::serve();
    }
    let out: PathBuf = std::env::args().nth(1).unwrap_or_else(|| "limpieza.json".into()).into();
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    let program = if real.exists() { real } else { own };
    let service = Service::new(program, vec![worker::ARGUMENT.to_owned()]);
    let cancel = Cancel::new();
    let mut report = Map::new();

    for (name, smiles) in [
        ("100 átomos", PEPTIDE.repeat(9) + "O"),
        ("500 átomos", PEPTIDE.repeat(45) + "O"),
        ("900 átomos", PEPTIDE.repeat(83) + "O"),
    ] {
        let mut document = Document::new();
        let read = formats::from_smiles(&service, &smiles).expect("se pudo leer");
        document.amend(|d| {
            for atom in read.atoms() {
                d.add_atom(atom.clone());
            }
            for bond in read.bonds() {
                d.add_bond(bond.clone());
            }
        });
        stretch(&mut document);
        let graph = document.graph().clone();
        let molecule: BTreeSet<_> = graph.atoms().map(|atom| atom.id).collect();
        let length = document.settings().bond_length;
        let mut one = Map::new();
        one.insert("átomos".into(), json!(molecule.len()));
        one.insert("enlaces".into(), json!(graph.bonds().count()));

        // Una derivación de estereoquímica suelta: la que Clean 2D hace antes
        // de empezar, y la misma que repite por cada dibujo candidato.
        let (first, ms) = time(|| stereo::derive(&service, &graph, &cancel));
        first.expect("se pudo derivar");
        one.insert("derivar estereoquímica".into(), json!(round(ms)));

        // Clean 2D entero, con cada objetivo.
        for (label, aim) in
            [("retocar", Aim::Tidy), ("limpiar", Aim::Clean), ("otra propuesta", Aim::Another)]
        {
            let (layouts, ms) = time(|| redraw::layouts(&service, &graph, &molecule, length, aim, &cancel));
            let layouts = layouts.expect("se pudo redibujar");
            let mut entry = Map::new();
            entry.insert("total (ms)".into(), json!(round(ms)));
            entry.insert("dibujos aceptados".into(), json!(layouts.len()));
            entry.insert(
                "calidad".into(),
                json!(layouts.iter().map(|l| round(l.quality)).collect::<Vec<_>>()),
            );
            entry.insert(
                "dibujo elegido".into(),
                json!(layouts.first().map(|l| l.name.clone()).unwrap_or_default()),
            );
            one.insert(label.into(), Value::Object(entry));
        }
        // Memoria: lo que la limpieza deja reservado después, y si crece al
        // repetirla. Un cálculo que no suelta lo que pide se nota aquí.
        let start = rss_mib();
        for _ in 0..10 {
            redraw::layouts(&service, &graph, &molecule, length, Aim::Clean, &cancel).expect("se pudo");
        }
        one.insert("memoria antes (MiB)".into(), json!(round(start)));
        one.insert("memoria tras diez limpiezas (MiB)".into(), json!(round(rss_mib())));
        println!("{name}: {}", serde_json::to_string(&one).unwrap_or_default());
        report.insert(name.into(), Value::Object(one));
    }
    std::fs::write(&out, serde_json::to_string_pretty(&report).expect("JSON")).expect("se pudo escribir");
    println!("medidas en {}", out.display());
}
