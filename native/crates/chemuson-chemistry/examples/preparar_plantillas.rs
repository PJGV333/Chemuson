//! Prepara las estructuras incluidas con la aplicación.
//!
//! Lee líneas `categoría|nombre|SMILES[|InChIKey]` y escribe el archivo
//! compacto que incluye el programa. La clave, si está, se comprueba.

use std::io::BufRead;

use chemuson_chemistry::{formats, Service};
use serde_json::{json, Value};

fn main() {
    let program = std::env::current_exe().unwrap().with_file_name("../chemuson-servicio");
    let service = Service::new(program, Vec::new());
    let mut all = Vec::new();
    for line in std::io::stdin().lock().lines().map_while(Result::ok).filter(|line| !line.trim().is_empty()) {
        let fields: Vec<&str> = line.split('|').collect();
        let graph = formats::from_smiles(&service, fields[2]).unwrap_or_else(|e| panic!("{line}: {e}"));
        let key = formats::to_inchi(&service, &graph).unwrap().1;
        if let Some(expected) = fields.get(3) {
            assert_eq!(*expected, key, "{line}");
        }
        let round = |v: f64| (v * 100.0).round() / 100.0;
        let index: Vec<i64> = graph.atoms().map(|a| a.id).collect();
        let at = |id: i64| index.iter().position(|i| *i == id).unwrap();
        let atoms: Vec<Value> = graph
            .atoms()
            .map(|a| json!([a.element, round(a.x), round(a.y), a.charge, a.stereo_cip, a.explicit_h]))
            .collect();
        let bonds: Vec<Value> = graph
            .bonds()
            .map(|b| {
                json!([at(b.a1_id), at(b.a2_id), b.order, b.style, b.stereo, b.is_aromatic, b.stereo_ez])
            })
            .collect();
        eprintln!(
            "{} {:?} {key}",
            fields[1],
            graph.atoms().filter_map(|a| a.stereo_cip.as_deref()).collect::<Vec<_>>()
        );
        all.push(json!({"category": fields[0], "name": fields[1], "atoms": atoms, "bonds": bonds}));
    }
    println!("[");
    let lines: Vec<String> = all.iter().map(Value::to_string).collect();
    println!("{}\n]", lines.join(",\n"));
}
