//! Prioridades de Cahn, Ingold y Prelog: lo que dice el motor propio y lo
//! que dice RDKit, sobre el mismo dibujo.
//!
//! El motor del CPE ordena los sustituyentes y, con el dibujo delante,
//! asigna R o S y Z o E sin preguntar a nadie. RDKit hace lo mismo por su
//! cuenta. Aquí se comparan: **dos implementaciones independientes sobre la
//! misma estructura**. Donde no coincidan, esta prueba falla y hay que
//! mirarlo; lo que el motor propio no sepa decidir se cuenta aparte, porque
//! no saberlo y equivocarse no son la misma cosa.
#![cfg(feature = "rdkit")]

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{stereo as rdkit_stereo, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::perception::{self, Decision};

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-cip-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 900.0, 1.0), folder }
}

impl Bench {
    fn draw(&mut self, smiles: &str) {
        self.h.app.run(chemuson_desktop::commands::find("file.new"));
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        for _ in 0..4 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }
}

/// Los que llevan configuración declarada en su SMILES.
const WITH_CENTRES: [(&str, &str); 10] = [
    ("alanina D", "C[C@@H](N)C(=O)O"),
    ("alanina L", "C[C@H](N)C(=O)O"),
    ("2-butanol", "CC[C@H](C)O"),
    ("2-butanol, el otro", "CC[C@@H](C)O"),
    ("gliceraldehído", "OC[C@@H](O)C=O"),
    ("bromoclorofluorometano", "[C@H](F)(Cl)Br"),
    ("ácido láctico", "C[C@@H](O)C(=O)O"),
    ("serina", "OC[C@@H](N)C(=O)O"),
    ("treonina", "C[C@@H](O)[C@@H](N)C(=O)O"),
    ("isoleucina", "CC[C@H](C)[C@@H](N)C(=O)O"),
];

/// Dobles enlaces con lado declarado.
const WITH_SIDES: [(&str, &str); 6] = [
    ("cis-2-buteno", r"C/C=C\C"),
    ("trans-2-buteno", r"C/C=C/C"),
    ("ácido fumárico", r"OC(=O)/C=C/C(=O)O"),
    ("ácido maleico", r"OC(=O)/C=C\C(=O)O"),
    ("cis-3-hexeno", r"CC/C=C\CC"),
    ("crotonaldehído", r"C/C=C/C=O"),
];

#[test]
fn the_engine_and_rdkit_agree_on_every_centre() {
    let mut b = bench();
    let mut decided = 0;
    let mut not_decided: Vec<String> = Vec::new();
    for (name, smiles) in WITH_CENTRES {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit contesta");
        let m = perception::structural(&graph);
        let mine: BTreeMap<_, _> = perception::hands(&graph, &m).into_iter().collect();
        for (atom, label) in &theirs.cip {
            match mine.get(atom) {
                None => not_decided.push(format!("{name}: el motor no ve centro en {atom}")),
                Some(Decision::No(why)) => not_decided.push(format!("{name}: {why}")),
                Some(Decision::Is(hand)) => {
                    assert_eq!(
                        hand.letter(),
                        label.as_str(),
                        "{name}: el motor dice {} y RDKit {label} en el átomo {atom}",
                        hand.letter()
                    );
                    decided += 1;
                }
            }
        }
    }
    // Que no se declare acuerdo sin haber comparado nada.
    println!("centros comparados: {decided}; sin decidir: {not_decided:?}");
    assert!(decided >= 12, "sólo se compararon {decided} centros: {not_decided:?}");
    assert!(not_decided.len() <= 2, "demasiados sin decidir: {not_decided:?}");
}

#[test]
fn the_engine_and_rdkit_agree_on_every_double_bond() {
    let mut b = bench();
    let mut decided = 0;
    let mut not_decided: Vec<String> = Vec::new();
    for (name, smiles) in WITH_SIDES {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit contesta");
        let m = perception::structural(&graph);
        let mine: BTreeMap<_, _> = perception::sides(&graph, &m).into_iter().collect();
        for (bond, label) in &theirs.ez {
            match mine.get(bond) {
                None => not_decided.push(format!("{name}: el motor no ve doble enlace en {bond}")),
                Some(Decision::No(why)) => not_decided.push(format!("{name}: {why}")),
                Some(Decision::Is(side)) => {
                    assert_eq!(
                        side.letter(),
                        label.as_str(),
                        "{name}: el motor dice {} y RDKit {label} en el enlace {bond}",
                        side.letter()
                    );
                    decided += 1;
                }
            }
        }
    }
    println!("dobles enlaces comparados: {decided}; sin decidir: {not_decided:?}");
    assert!(decided >= 6, "sólo se compararon {decided} enlaces: {not_decided:?}");
    assert!(not_decided.is_empty(), "sin decidir: {not_decided:?}");
}

/// Los difíciles: anillos, azúcares y productos naturales con muchos
/// centros. Aquí es donde un motor de prioridades enseña si lo es.
const HARD: [(&str, &str); 8] = [
    ("α-D-glucopiranosa", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("β-D-glucopiranosa", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("mentol", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"),
    ("alcanfor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"),
    ("ácido tartárico", "O[C@@H]([C@H](O)C(=O)O)C(=O)O"),
    ("ácido quínico", "O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O"),
    ("efedrina", "C[C@@H](NC)[C@H](O)c1ccccc1"),
    ("colesterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"),
];

#[test]
fn the_engine_holds_up_on_rings_and_natural_products() {
    let mut b = bench();
    let (mut agreed, mut unable) = (0, Vec::new());
    for (name, smiles) in HARD {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit contesta");
        let m = perception::structural(&graph);
        let mine: BTreeMap<_, _> = perception::hands(&graph, &m).into_iter().collect();
        for (atom, label) in &theirs.cip {
            match mine.get(atom) {
                None => unable.push(format!("{name}: sin centro en {atom}")),
                Some(Decision::No(why)) => unable.push(format!("{name}: {why}")),
                Some(Decision::Is(hand)) => {
                    assert_eq!(
                        hand.letter(),
                        label.as_str(),
                        "{name}: el motor dice {} y RDKit {label} en el átomo {atom}",
                        hand.letter()
                    );
                    agreed += 1;
                }
            }
        }
    }
    println!("difíciles: {agreed} de acuerdo; sin decidir: {unable:?}");
    assert!(agreed >= 25, "se compararon pocos: {agreed}");
}
