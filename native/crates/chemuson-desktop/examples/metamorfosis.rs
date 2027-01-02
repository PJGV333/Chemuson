//! `metamorfosis HILOS < estructuras.smi > cambios.jsonl`
//!
//! Lo que no cambia la molécula no puede cambiar ni su InChIKey ni su nombre: otros identificadores y
//! otro orden, mover, girar, escalar, otra forma de Kekulé, anillos marcados, hidrógenos dibujados, guardar y abrir,
//! MOL, SDF, CML, SMILES, copiar y pegar, deshacer y rehacer, el reflejo del editor y todas las propuestas
//! de Clean 2D. Una línea por estructura, con lo que ha cambiado.
//!
//! Con `control` detrás de los hilos se hacen tres cosas que sí la cambian —el espejo, que da la imagen
//! especular de lo quiral, quitar un átomo e invertir una sola cuña—, para comprobar que la prueba se entera.

use std::collections::BTreeMap;
use std::io::BufRead;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use chemuson_chemistry::{cml, formats, molfile, naming, redraw, worker, Cancel, Service};
use chemuson_document::fragment::Fragment;
use chemuson_document::perception::engine::testing::{other_kekule, Dice};
use chemuson_document::{
    perception, persistence, Atom, Bond, BondStereo, BondStyle, Document, MolGraph, Selection,
};
use chemuson_editor::transform::{self, Axis};
use serde_json::{json, Value};

fn document(graph: &MolGraph) -> Document {
    let mut document = Document::new();
    document.begin("Montar");
    for atom in graph.atoms() {
        document.add_atom(atom.clone());
    }
    for bond in graph.bonds() {
        document.add_bond(bond.clone());
    }
    document.commit();
    document
}

/// Los mismos átomos y enlaces, pasados por `atom` y `bond`, metidos en otro orden.
fn rebuilt(
    graph: &MolGraph,
    dice: &mut Dice,
    atom: impl Fn(Atom) -> Atom,
    bond: impl Fn(Bond) -> Bond,
) -> MolGraph {
    let mut atoms: Vec<Atom> = graph.atoms().cloned().collect();
    let mut ids: Vec<i64> = (0..atoms.len() as i64).map(|id| id * 3 + 7).collect();
    dice.shuffle(&mut ids);
    let new: BTreeMap<i64, i64> = atoms.iter().map(|one| one.id).zip(ids).collect();
    dice.shuffle(&mut atoms);
    let mut bonds: Vec<Bond> = graph.bonds().cloned().collect();
    dice.shuffle(&mut bonds);
    let mut out = MolGraph::new();
    for one in atoms {
        out.put_atom(atom(Atom { id: new[&one.id], ..one }));
    }
    for (index, one) in bonds.into_iter().enumerate() {
        let plain = one.stereo == BondStereo::None && one.donor_atom_id.is_none();
        let (a, b) = match plain && dice.below(2) == 0 {
            true => (one.a2_id, one.a1_id),
            false => (one.a1_id, one.a2_id),
        };
        let donor_atom_id = one.donor_atom_id.map(|id| new[&id]);
        let id = 5_000 + index as i64;
        out.put_bond(bond(Bond { id, a1_id: new[&a], a2_id: new[&b], donor_atom_id, ..one }));
    }
    out
}

fn moved(graph: &MolGraph, by: impl Fn(f64, f64) -> (f64, f64)) -> MolGraph {
    let mut out = graph.clone();
    for mut atom in graph.atoms().cloned() {
        (atom.x, atom.y) = by(atom.x, atom.y);
        out.put_atom(atom);
    }
    out
}

/// Los hidrógenos implícitos, dibujados donde no hay configuración que leer.
fn with_hydrogens(graph: &MolGraph) -> MolGraph {
    let m = perception::structural(graph);
    let mut out = graph.clone();
    for atom in 0..m.atom_count() {
        let id = m.atom_id(atom);
        let quiet = graph.bonds_of(id).all(|one| one.stereo == BondStereo::None && one.order == 1);
        let Some(here) = graph.atom(id).filter(|one| quiet && one.element == "C") else { continue };
        let count = graph.implicit_hydrogens(id);
        for turn in 0..count {
            let (sin, cos) = (1.1 + f64::from(turn) * 2.1).sin_cos();
            let hydrogen = Atom::new("H", here.x + 22.0 * cos, here.y + 22.0 * sin);
            let to = out.put_atom(hydrogen);
            out.put_bond(Bond::new(id, to));
        }
    }
    out
}

fn other_form(graph: &MolGraph, dice: &mut Dice) -> MolGraph {
    let m = perception::structural(graph);
    let other = other_kekule(&m, dice);
    let mut out = graph.clone();
    for index in 0..m.bond_count() {
        if let Some(bond) =
            graph.bond(m.bond_id(index)).filter(|_| other.bond(index).order != m.bond(index).order)
        {
            out.put_bond(Bond { order: other.bond(index).order, stereo_ez: None, ..bond.clone() });
        }
    }
    out
}

/// Lo mismo con los anillos aromáticos marcados, sin dobles: como lo guarda un dibujo con círculos.
fn marked(graph: &MolGraph) -> MolGraph {
    let m = perception::structural(graph);
    let marks = perception::engine::testing::marked(&m);
    let mut out = graph.clone();
    for index in (0..m.bond_count()).filter(|index| marks.bond(*index).aromatic) {
        if let Some(bond) = graph.bond(m.bond_id(index)) {
            out.put_bond(Bond { order: 1, is_aromatic: true, stereo_ez: None, ..bond.clone() });
            // Una marca no dice cuál de los nitrógenos lleva el hidrógeno: lo dice el átomo.
            for id in [bond.a1_id, bond.a2_id] {
                let held = graph.implicit_hydrogens(id) + graph.assigned_hydrogens(id);
                if let Some(atom) = graph.atom(id) {
                    out.put_atom(Atom { explicit_h: Some(held), no_implicit: true, ..atom.clone() });
                }
            }
        }
    }
    out
}

fn undone(graph: &MolGraph, redo: bool) -> MolGraph {
    let mut document = document(graph);
    let first = graph.atoms().next().map(|atom| atom.id).unwrap_or_default();
    document.begin("Quitar");
    document.remove_atom(first);
    document.commit();
    document.undo();
    if redo {
        document.redo();
        document.undo();
    }
    document.graph().clone()
}

/// Lo que hace el editor al reflejar: el dibujo se da la vuelta y las cuñas también.
fn flipped(graph: &MolGraph, axis: Axis) -> Option<MolGraph> {
    let mut document = document(graph);
    let all = Selection::all(&document);
    transform::flip(&mut document, &all, axis).ok()?;
    Some(document.graph().clone())
}

/// Todas las propuestas de Clean 2D, cada molécula de la hoja por su lado.
fn cleaned(service: &Service, graph: &MolGraph) -> Vec<Option<MolGraph>> {
    let mut drawings: Vec<Option<MolGraph>> = Vec::new();
    for molecule in graph.components() {
        match redraw::layouts(service, graph, &molecule, 40.0, redraw::Aim::Clean, &Cancel::default()) {
            Ok(layouts) => {
                drawings.extend(layouts.iter().map(|layout| Some(redraw::apply(graph, layout))));
            }
            Err(_) => drawings.push(None),
        }
    }
    drawings
}

/// El mismo dibujo con una sola cuña cambiada de sentido.
fn one_inverted(graph: &MolGraph) -> Option<MolGraph> {
    let bond = graph.bonds().find(|bond| matches!(bond.stereo, BondStereo::Up | BondStereo::Down))?;
    let (style, stereo) = match bond.stereo {
        BondStereo::Up => (BondStyle::Hashed, BondStereo::Down),
        _ => (BondStyle::Wedge, BondStereo::Up),
    };
    let mut out = graph.clone();
    out.put_bond(Bond { style, stereo, ..bond.clone() });
    Some(out)
}

fn one(service: &Service, smiles: &str, control: bool) -> Value {
    let graph = match formats::from_smiles(service, smiles) {
        Ok(graph) => graph,
        Err(error) => return json!({"smiles": smiles, "error": error}),
    };
    let told = |graph: &MolGraph| -> (String, String) {
        let key = formats::to_inchi(service, graph).map_or_else(|error| format!("!{error}"), |one| one.1);
        let name = match naming::describe(service, graph, &Cancel::default()) {
            Ok(report) => report.name.map_or_else(|| report.status.name().to_owned(), |name| name.text),
            Err(error) => format!("!{error}"),
        };
        (key, name)
    };
    let seed = smiles.bytes().fold(7u64, |seed, byte| seed.wrapping_mul(131).wrapping_add(byte.into()));
    let mut dice = Dice::new(seed);
    let (sin, cos) = 0.65f64.sin_cos();
    let pasted = || {
        let source = document(&graph);
        let copied = Fragment::capture(&source, &Selection::all(&source))?;
        let mut target = Document::new();
        Fragment::from_json(copied.to_json().as_bytes()).ok()?.insert_into(&mut target, 31.0, -12.0);
        Some(target.graph().clone())
    };
    let mol = formats::to_mol(service, &graph);
    let sdf = mol.as_ref().ok().and_then(|text| {
        let blocks = molfile::split_sdf(&format!("{text}\n> <ID>\n1\n\n$$$$\n"));
        formats::from_mol(service, blocks.first()?).ok()
    });
    let mut changes: Vec<(&str, Option<MolGraph>)> = vec![
        ("orden", Some(rebuilt(&graph, &mut dice, |atom| atom, |bond| bond))),
        ("traslación", Some(moved(&graph, |x, y| (x + 431.5, y - 77.25)))),
        ("giro", Some(moved(&graph, |x, y| (x * cos - y * sin, x * sin + y * cos)))),
        ("escala", Some(moved(&graph, |x, y| (x * 1.7, y * 1.7)))),
        ("kekulé", Some(other_form(&graph, &mut dice))),
        ("marcado", Some(marked(&graph))),
        ("hidrógenos", Some(with_hydrogens(&graph))),
        (
            "cmsn",
            persistence::from_slice(persistence::to_string(&document(&graph)).as_bytes())
                .ok()
                .map(|document| document.graph().clone()),
        ),
        ("mol", mol.ok().and_then(|text| formats::from_mol(service, &text).ok())),
        ("sdf", sdf),
        ("cml", cml::read(service, &cml::write(service, &graph)).ok().map(|one| one.graph)),
        ("copiar y pegar", pasted()),
        ("deshacer", Some(undone(&graph, false))),
        ("rehacer", Some(undone(&graph, true))),
        ("reflejo a los lados", flipped(&graph, Axis::Horizontal)),
        ("reflejo de arriba abajo", flipped(&graph, Axis::Vertical)),
        ("smiles", {
            let text = formats::to_smiles(service, &graph);
            text.ok().and_then(|text| formats::from_smiles(service, &text).ok())
        }),
    ];
    changes.extend(cleaned(service, &graph).into_iter().map(|one| ("clean 2d", one)));
    if control {
        let mut less = document(&graph);
        less.begin("Quitar");
        graph.atoms().last().map(|atom| less.remove_atom(atom.id));
        less.commit();
        changes =
            vec![("espejo", Some(moved(&graph, |x, y| (-x, y)))), ("quitar", Some(less.graph().clone()))];
        changes.extend(one_inverted(&graph).map(|one| ("una cuña", Some(one))));
    }
    let before = told(&graph);
    let mut out = serde_json::Map::new();
    for (what, graph) in &changes {
        let after = graph.as_ref().map(&told);
        if after.as_ref() != Some(&before) {
            out.insert((*what).into(), json!(after));
        }
    }
    json!({"smiles": smiles, "key": before.0, "name": before.1, "tried": changes.len(), "changed": out})
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let threads = std::env::args().nth(1).and_then(|text| text.parse().ok()).unwrap_or(4);
    let control = std::env::args().nth(2).is_some_and(|word| word == "control");
    let lines: Vec<String> = std::io::stdin().lock().lines().map_while(Result::ok).collect();
    let (next, done) = (AtomicUsize::new(0), Mutex::new(vec![Value::Null; lines.len()]));
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let service = Service::of_this_program().expect("el servicio");
                while let Some((at, line)) = Some(next.fetch_add(1, Ordering::Relaxed))
                    .and_then(|at| lines.get(at).map(|line| (at, line)))
                {
                    let answer = one(&service, line.trim(), control);
                    done.lock().expect("sin pánicos")[at] = answer;
                }
            });
        }
    });
    for answer in done.into_inner().expect("sin pánicos") {
        println!("{answer}");
    }
}
