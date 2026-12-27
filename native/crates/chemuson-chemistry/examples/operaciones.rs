//! Aplica operaciones químicas a líneas JSON `{"op", "graph" | "text"}`.
//!
//! Sirve para comparar resultados con otra implementación. Necesita el binario
//! `chemuson-servicio` junto al ejemplo.

use std::io::BufRead;

use chemuson_chemistry::{cml, formats, molfile, naming, prepare, stereo, Cancel, Format, Service};
use chemuson_document::{Atom, Bond, MolGraph};
use serde_json::{json, Value};

fn graph_from(value: &Value) -> MolGraph {
    let mut graph = MolGraph::new();
    for atom in value["atoms"].as_array().into_iter().flatten() {
        let mut atom: Atom = serde_json::from_value(atom.clone()).unwrap();
        atom.normalize();
        graph.put_atom(atom);
    }
    for bond in value["bonds"].as_array().into_iter().flatten() {
        let mut bond: Bond = serde_json::from_value(bond.clone()).unwrap();
        bond.normalize();
        graph.put_bond(bond);
    }
    graph
}

fn graph_to(graph: &MolGraph) -> Value {
    json!({"atoms": graph.atoms().collect::<Vec<_>>(), "bonds": graph.bonds().collect::<Vec<_>>()})
}

fn run(service: &Service, request: &Value) -> Result<Value, String> {
    let graph = graph_from(&request["graph"]);
    let text = request["text"].as_str().unwrap_or_default();
    let export = |format| {
        formats::export(service, &graph, format).map(|e| {
            let l = e.losses;
            json!({"text": e.text, "losses": [l.centers, l.double_bonds, l.descriptors, l.unchecked_double_bonds, l.changed, l.unverified]})
        })
    };
    match request["op"].as_str().unwrap_or_default() {
        "prepare" => Ok(graph_to(&prepare::for_line_notation(&graph))),
        "smiles" => export(Format::Smiles),
        "inchi" => export(Format::Inchi),
        "mol" => export(Format::Mol),
        "mol_directo" => Ok(json!(molfile::write(&graph))),
        "cml" => export(Format::Cml),
        "leer_smiles" => formats::from_smiles(service, text).map(|g| graph_to(&g)),
        "leer_mol" => formats::from_mol(service, text).map(|g| graph_to(&g)),
        "leer_cml" => cml::read(service, text)
            .map(|r| json!({"graph": graph_to(&r.graph), "legacy": r.legacy, "undeclared": r.undeclared_double_bonds, "unread": r.unread_stereo})),
        "contradicciones" => {
            if !stereo::has_annotations(&graph) {
                return Ok(json!([]));
            }
            let drawn = stereo::derive(service, &graph, &Cancel::new()).map_err(|e| e.to_string())?;
            Ok(json!(stereo::contradictions(&graph, &drawn)))
        }
        "nombre_antiguo" => Ok(json!(naming::legacy_name(service, &graph, &Cancel::new()))),
        "nombre" => {
            let found = naming::name(service, &graph, &Cancel::new()).map_err(|e| e.to_string())?;
            Ok(found.map_or(Value::Null, |name| json!([name.text, name.omits])))
        }
        "resumen" => formats::summary(service, &graph, &Cancel::new()),
        other => Err(format!("operación desconocida: {other}")),
    }
}

fn main() {
    let folder = std::env::current_exe().unwrap();
    let service = Service::new(folder.parent().unwrap().join("../chemuson-servicio"), Vec::new());
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let request: Value = serde_json::from_str(&line).unwrap();
        let answer = match run(&service, &request) {
            Ok(value) => json!({"ok": value}),
            Err(error) => json!({"error": error}),
        };
        println!("{answer}");
    }
}
