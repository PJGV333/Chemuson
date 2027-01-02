//! El corpus de nombres de la campaña N.1: estructuras de dieciocho familias con su nombre entero.
//!
//! Los nombres se contrastaron **fuera** de ChemUSON: OPSIN los leyó y RDKit comparó la molécula que
//! salía con la de partida (`08-regression-corpus.json` de la evidencia). Aquí se comprueba que siguen
//! siendo ésos, que cuentan todos los átomos y enlaces, y que no dependen de cómo se dibujó.
#![cfg(feature = "rdkit")]

use std::collections::{BTreeMap, BTreeSet};

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::naming::{describe, Part, Report, Status};
use chemuson_chemistry::{formats, worker, Service};
use chemuson_document::graph::{Atom, Bond, BondStereo, BondStyle};
use chemuson_document::{AtomId, MolGraph};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// `(familia, SMILES, nombre)`.
fn corpus() -> Vec<(&'static str, &'static str, &'static str)> {
    let lines = include_str!("datos/nombres.tsv").lines().filter(|line| !line.starts_with('#'));
    let rows = lines.map(|line| {
        let mut cells = line.split('\t');
        let mut next = || cells.next().unwrap_or_else(|| panic!("fila incompleta: {line}"));
        (next(), next(), next())
    });
    rows.collect()
}

fn ask(service: &Service, graph: &MolGraph) -> Report {
    describe(service, graph, &Cancel::default()).expect("el motor contestó")
}

/// Reparte el trabajo entre unos pocos hilos, cada uno con su servicio.
fn for_each_row(check: impl Fn(&Service, &str, &str) + Sync) {
    let rows = corpus();
    std::thread::scope(|scope| {
        for part in rows.chunks(rows.len().div_ceil(6)) {
            let check = &check;
            scope.spawn(move || {
                let service = service();
                part.iter().for_each(|(_, smiles, name)| check(&service, smiles, name));
            });
        }
    });
}

#[test]
fn the_corpus_is_broad_and_has_no_repeated_structures() {
    let rows = corpus();
    let families: BTreeSet<&str> = rows.iter().map(|row| row.0).collect();
    let structures: BTreeSet<&str> = rows.iter().map(|row| row.1).collect();
    assert!(families.len() >= 18, "{families:?}");
    assert_eq!(structures.len(), rows.len());
    assert!(rows.len() >= 170);
}

#[test]
fn every_structure_has_its_name_and_the_name_counts_all_of_it() {
    for_each_row(|service, smiles, name| {
        let graph = formats::from_smiles(service, smiles).expect("se lee");
        let report = ask(service, &graph);
        assert_eq!(report.status, Status::Complete, "{smiles}: {:?}", report.why);
        assert_eq!(report.name.map(|name| name.text).as_deref(), Some(name), "{smiles}");
        let cover = report.coverage.unwrap_or_else(|| panic!("{smiles}: sin comprobar"));
        assert_eq!((cover.covered_atoms, cover.covered_bonds), (cover.atoms, cover.bonds), "{smiles}");
        assert_eq!(cover.atoms, graph.atoms().len(), "{smiles}");
        assert_eq!(cover.bonds, graph.bonds().len(), "{smiles}");
        // Cada átomo numerado lo está en un solo trozo, y ninguno se inventa.
        let mut seen = BTreeSet::new();
        numbered(&report.parts.expect("se compone de trozos"), &mut seen);
        assert!(seen.iter().all(|id| graph.atom(*id).is_some()), "{smiles}");
    });
}

fn numbered(part: &Part, seen: &mut BTreeSet<AtomId>) {
    let own: BTreeSet<&String> = part.atoms.iter().map(|(_, at)| at).collect();
    assert_eq!(own.len(), part.atoms.len(), "«{}» repite un localizador", part.text);
    for (id, _) in &part.atoms {
        assert!(seen.insert(*id), "«{}» numera un átomo que ya era de otro trozo", part.text);
    }
    part.parts.iter().for_each(|one| numbered(one, seen));
}

/// La misma molécula con los átomos y los enlaces metidos en otro orden, girada y movida de sitio.
fn shuffled(graph: &MolGraph, seed: usize) -> (MolGraph, BTreeMap<AtomId, AtomId>) {
    let mut atoms: Vec<&Atom> = graph.atoms().collect();
    let count = atoms.len();
    for at in 0..count {
        atoms.swap(at, (at * 7 + seed * 13 + 5) % count);
    }
    let new: BTreeMap<AtomId, AtomId> =
        atoms.iter().enumerate().map(|(at, atom)| (atom.id, at as AtomId + 40)).collect();
    let (sin, cos) = (seed as f64 * 0.7 + 0.4).sin_cos();
    let mut out = MolGraph::new();
    for atom in atoms {
        let (x, y) = (atom.x * cos - atom.y * sin + 310.0, atom.x * sin + atom.y * cos - 95.0);
        out.put_atom(Atom { id: new[&atom.id], x, y, ..atom.clone() });
    }
    let mut bonds: Vec<&Bond> = graph.bonds().collect();
    bonds.reverse();
    let turn = seed % bonds.len().max(1);
    bonds.rotate_left(turn);
    for bond in bonds {
        // Una cuña sale de su átomo: ésas no se vuelven.
        let plain = bond.style == BondStyle::Plain && bond.stereo == BondStereo::None;
        let (a, b) = (new[&bond.a1_id], new[&bond.a2_id]);
        let (a, b) = if plain { (b, a) } else { (a, b) };
        out.put_bond(Bond { id: 0, a1_id: a, a2_id: b, ..bond.clone() }).expect("tiene sus dos extremos");
    }
    (out, new)
}

#[test]
fn the_name_and_the_locants_do_not_depend_on_how_it_was_drawn() {
    for_each_row(|service, smiles, name| {
        let graph = formats::from_smiles(service, smiles).expect("se lee");
        let first = ask(service, &graph).name.expect("tiene nombre");
        for seed in 0..5 {
            let (again, map) = shuffled(&graph, seed);
            let other =
                ask(service, &again).name.unwrap_or_else(|| panic!("{smiles}, orden {seed}: sin nombre"));
            assert_eq!(other.text, name, "{smiles}, orden {seed}");
            // Los localizadores pueden caer en átomos equivalentes, pero son los mismos números sobre
            // los mismos elementos.
            let of = |locants: &BTreeMap<AtomId, String>, graph: &MolGraph| -> BTreeSet<(String, String)> {
                locants
                    .iter()
                    .map(|(id, at)| (at.clone(), graph.atom(*id).expect("existe").element.clone()))
                    .collect()
            };
            assert_eq!(of(&first.locants, &graph), of(&other.locants, &again), "{smiles}");
            assert_eq!(map.len(), graph.atoms().len());
        }
    });
}

/// Lo que cuelga del uno, cuelga del uno: el localizador es de ese átomo y no de otro.
#[test]
fn a_locant_leads_to_the_atom_that_carries_it() {
    let service = service();
    // 2,4,6-Triclorofenol: el 1 lleva el oxígeno, y 2, 4 y 6, un cloro.
    let graph = formats::from_smiles(&service, "Clc1cc(Cl)c(O)c(Cl)c1").expect("se lee");
    let name = ask(&service, &graph).name.expect("tiene nombre");
    for (id, at) in &name.locants {
        let near: Vec<&str> = graph
            .neighbors(*id)
            .filter(|(_, other)| !name.locants.contains_key(&other.id))
            .map(|(_, other)| other.element.as_str())
            .collect();
        let expected: &[&str] = match at.as_str() {
            "1" => &["O"],
            "2" | "4" | "6" => &["Cl"],
            _ => &[],
        };
        assert_eq!(near, expected, "el {at}");
    }
}

#[test]
fn a_drawn_hydrogen_changes_nothing() {
    for_each_row(|service, smiles, name| {
        if smiles.contains(['@', '/', '\\']) {
            return;
        }
        let mut graph = formats::from_smiles(service, smiles).expect("se lee");
        let with: Vec<(AtomId, f64, f64)> = graph
            .atoms()
            .filter(|atom| graph.total_hydrogens(atom.id) > 0 && atom.explicit_h.is_none())
            .map(|atom| (atom.id, atom.x + 11.0, atom.y + 17.0))
            .collect();
        for (id, x, y) in with {
            let hydrogen = graph.put_atom(Atom::new("H", x, y));
            graph.put_bond(Bond::new(id, hydrogen)).expect("se une");
        }
        assert_eq!(ask(service, &graph).name.map(|name| name.text).as_deref(), Some(name), "{smiles}");
    });
}

#[test]
fn kekule_or_aromatic_is_the_same_molecule() {
    let service = service();
    for (one, two) in [
        ("NCCCc1ccc(C(C)NCO)cc1", "NCCCC1=CC=C(C(C)NCO)C=C1"),
        ("Cc1ccccc1O", "CC1=CC=CC=C1O"),
        ("Cc1ccccc1O", "CC1=C(O)C=CC=C1"),
        ("c1ccc2ncccc2c1", "C1=CC=C2N=CC=CC2=C1"),
        ("c1ccc2ncccc2c1", "C1=CC2=C(C=C1)N=CC=C2"),
    ] {
        let named = |smiles| ask(&service, &formats::from_smiles(&service, smiles).expect("se lee")).name;
        assert_eq!(named(one).map(|n| n.text), named(two).map(|n| n.text), "{one} y {two}");
    }
}

#[test]
fn the_explanation_is_of_the_name_that_was_given() {
    use chemuson_chemistry::naming::explain::explain;
    let told = std::sync::atomic::AtomicUsize::new(0);
    for_each_row(|service, smiles, name| {
        let graph = formats::from_smiles(service, smiles).expect("se lee");
        let all = explain(service, &graph, &Cancel::new()).expect("contestó");
        assert!(!all.is_empty(), "{smiles}");
        if let [one] = &all[..] {
            assert_eq!(one.name.as_deref(), Some(name), "{smiles}");
            assert!(!one.method.1.is_empty(), "{smiles}: sin la sección que lo permite");
        }
        for one in &all {
            // Cada criba deja alguno y parte, como mucho, de los que dejó la anterior.
            let mut left = usize::MAX;
            for sieve in &one.parents {
                assert!(
                    0 < sieve.kept && sieve.kept < sieve.considered && sieve.considered <= left,
                    "{smiles}"
                );
                assert!(sieve.reference.starts_with("P-") && !sieve.reason.is_empty());
                left = sieve.kept;
            }
            for rival in &one.rivals {
                assert_ne!(Some(&rival.name), one.name.as_ref(), "{smiles}");
                assert!(rival.reference.starts_with("P-"), "{smiles}");
            }
            let some = !one.parents.is_empty() || !one.rivals.is_empty();
            told.fetch_add(usize::from(some), std::sync::atomic::Ordering::Relaxed);
        }
    });
    // Que no salga todo vacío: la mayoría de las moléculas tiene algo que elegir.
    assert!(told.load(std::sync::atomic::Ordering::Relaxed) > 700, "{told:?}");
}
