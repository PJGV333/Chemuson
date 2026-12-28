//! Medidas del motor de percepción contra lo que había antes.

use std::time::Instant;

use chemuson_document::{Atom, Bond, Document};

/// Una malla de hexágonos fusionados: muchos anillos de verdad.
fn honeycomb(columns: usize, rows: usize) -> Document {
    let mut document = Document::new();
    let mut at: std::collections::HashMap<(i64, i64), chemuson_document::AtomId> =
        std::collections::HashMap::new();
    let root3 = 3.0_f64.sqrt();
    for column in 0..columns {
        for row in 0..rows {
            let cx = column as f64 * root3 * 30.0 + row as f64 * root3 * 15.0;
            let cy = row as f64 * 45.0;
            let mut ring = Vec::new();
            for corner in 0..6 {
                let angle = std::f64::consts::PI / 6.0 + std::f64::consts::TAU * corner as f64 / 6.0;
                let (x, y) = (cx + 30.0 * angle.cos(), cy + 30.0 * angle.sin());
                let key = ((x * 10.0).round() as i64, (y * 10.0).round() as i64);
                let id = *at.entry(key).or_insert_with(|| document.add_atom(Atom::new("C", x, y)));
                ring.push(id);
            }
            for corner in 0..6 {
                let (a, b) = (ring[corner], ring[(corner + 1) % 6]);
                if document.graph().bond_between(a, b).is_none() {
                    document.add_bond(Bond::new(a, b));
                }
            }
        }
    }
    document
}

fn main() {
    println!("{:>24} {:>7} {:>7} {:>12} {:>12}", "molécula", "átomos", "enlaces", "antes µs", "ahora µs");
    for (name, document) in [
        ("benceno", honeycomb(1, 1)),
        ("4 anillos", honeycomb(2, 2)),
        ("25 anillos", honeycomb(5, 5)),
        ("100 anillos", honeycomb(10, 10)),
        ("400 anillos", honeycomb(20, 20)),
    ] {
        let graph = document.graph();
        let rounds = 200;
        // Antes: reconstruir las aristas y preguntar a chemuson-core.
        let started = Instant::now();
        let mut total = 0;
        for _ in 0..rounds {
            let structural: Vec<&Bond> = graph.bonds().filter(|b| b.style.is_structural()).collect();
            let edges: Vec<(i64, i64)> = structural.iter().map(|b| (b.a1_id, b.a2_id)).collect();
            total += chemuson_core::ring_edges(&edges).iter().filter(|x| **x).count();
        }
        let before = started.elapsed().as_secs_f64() * 1e6 / rounds as f64;
        // Ahora: la foto y los puentes del motor.
        let started = Instant::now();
        let mut now = 0;
        for _ in 0..rounds {
            now += graph.ring_bonds().len();
        }
        let after = started.elapsed().as_secs_f64() * 1e6 / rounds as f64;
        assert_eq!(total, now, "las dos formas tienen que contestar lo mismo");
        println!(
            "{name:>24} {:>7} {:>7} {before:>12.1} {after:>12.1}",
            graph.atoms().len(),
            graph.bonds().len()
        );
    }
}
