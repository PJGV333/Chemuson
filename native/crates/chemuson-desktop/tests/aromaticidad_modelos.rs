//! Aromaticidad: lo que ve el motor propio y lo que ve RDKit.
//!
//! El CPE decide la aromaticidad de un anillo por su cuenta: Hückel para
//! los aislados, conjugación completa del anillo para los fusionados.
//! RDKit usa su propio modelo. Aquí se cuentan los átomos que cada uno da
//! por aromáticos en la misma estructura, molécula a molécula.
//!
//! Dos modelos de aromaticidad distintos **no tienen por qué coincidir en
//! todo**: son convenios, no teoremas. Lo que esta prueba no deja pasar es
//! que difieran sin que esté escrito dónde y por qué.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::perception;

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
    let folder = std::env::temp_dir().join(format!("chemuson-modelos-{}-{id}", std::process::id()));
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

/// Los átomos que el CPE da por aromáticos: los de los anillos que juzga
/// aromáticos.
fn aromatic_for_the_engine(graph: &chemuson_document::MolGraph) -> usize {
    use chemuson_document::perception::engine as cpe;
    use cpe::chemistry::Aromatic;
    let m = perception::structural(graph);
    let rings = cpe::cycles::perceive(&m);
    let judged = cpe::chemistry::aromaticity(&m, &rings);
    let mut atoms = std::collections::BTreeSet::new();
    for (index, (answer, _)) in judged.iter().enumerate() {
        if *answer == Aromatic::Yes {
            atoms.extend(rings.rings[index].atoms.iter().copied());
        }
    }
    atoms.len()
}

/// Veinticinco estructuras, de las fáciles a las que se discuten.
const CORPUS: [(&str, &str); 38] = [
    ("benceno", "c1ccccc1"),
    ("tolueno", "Cc1ccccc1"),
    ("fenol", "Oc1ccccc1"),
    ("naftaleno", "c1ccc2ccccc2c1"),
    ("antraceno", "c1ccc2cc3ccccc3cc2c1"),
    ("fenantreno", "c1ccc2c(c1)ccc1ccccc12"),
    ("pireno", "c1cc2ccc3cccc4ccc(c1)c2c34"),
    ("bifenilo", "c1ccc(-c2ccccc2)cc1"),
    ("piridina", "c1ccncc1"),
    ("pirimidina", "c1cncnc1"),
    ("pirrol", "c1cc[nH]c1"),
    ("furano", "c1ccoc1"),
    ("tiofeno", "c1ccsc1"),
    ("imidazol", "c1cnc[nH]1"),
    ("indol", "c1ccc2[nH]ccc2c1"),
    ("quinolina", "c1ccc2ncccc2c1"),
    ("purina", "c1nc2[nH]cnc2cn1"),
    ("azuleno", "c1ccc2cccc2cc1"),
    ("ciclohexano", "C1CCCCC1"),
    ("ciclohexeno", "C1CCC=CC1"),
    ("ciclooctatetraeno", "C1=CC=CC=CC=C1"),
    ("ciclopentadieno", "C1C=CC=C1"),
    ("morfina", "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"),
    ("cafeína", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("ciclohexanona", "O=C1CCCCC1"),
    // Los que separan un modelo de aromaticidad de otro.
    ("1,4-benzoquinona", "O=C1C=CC(=O)C=C1"),
    ("tropilio", "c1ccc[cH+]cc1"),
    ("ciclopentadienuro", "[cH-]1cccc1"),
    ("2-piridona", "O=c1cccc[nH]1"),
    ("tiazol", "c1cscn1"),
    ("oxazol", "c1cocn1"),
    ("tetrazol", "c1nnn[nH]1"),
    ("pirazina", "c1cnccn1"),
    ("benzofurano", "c1ccc2occc2c1"),
    ("carbazol", "c1ccc2c(c1)[nH]c1ccccc12"),
    ("antraquinona", "O=C1c2ccccc2C(=O)c2ccccc21"),
    ("borazina", "B1NBNBN1"),
    ("1,2,3-triazol", "c1cn[nH]n1"),
];

#[test]
fn the_engine_and_rdkit_see_the_same_aromatic_atoms() {
    let mut b = bench();
    let mut differences: Vec<String> = Vec::new();
    let mut compared = 0;
    for (name, smiles) in CORPUS {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let summary = formats::summary(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit resume la estructura");
        let theirs = summary["aromatic_atoms"].as_u64().expect("RDKit cuenta sus aromáticos") as usize;
        let mine = aromatic_for_the_engine(&graph);
        compared += 1;
        if theirs != mine {
            differences.push(format!("{name}: el motor {mine}, RDKit {theirs}"));
        }
    }
    println!("comparadas {compared}; diferencias: {differences:?}");
    assert_eq!(compared, CORPUS.len());
    // Las diferencias conocidas están escritas en KNOWN_LIMITATIONS.md. Si
    // aparece una nueva, esta prueba falla y hay que mirarla.
    assert!(differences.is_empty(), "diferencias nuevas: {differences:?}");
}

/// Y de paso, los anillos: cuántos ve cada uno. La base de ciclos del
/// motor y el SSSR de RDKit tienen que tener el mismo tamaño —el número
/// ciclomático es el mismo grafo—, aunque los anillos elegidos puedan no
/// ser los mismos cuando la base no es única.
#[test]
fn the_engine_and_rdkit_count_the_same_rings() {
    use chemuson_document::perception::engine as cpe;
    let mut b = bench();
    let mut differences: Vec<String> = Vec::new();
    for (name, smiles) in CORPUS {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let summary = formats::summary(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit resume la estructura");
        let theirs = summary["rings"].as_u64().expect("RDKit cuenta sus anillos") as usize;
        let m = perception::structural(&graph);
        let mine = cpe::cycles::perceive(&m).rings.len();
        if mine != theirs {
            differences.push(format!("{name}: el motor {mine}, RDKit {theirs}"));
        }
    }
    println!("anillos: diferencias {differences:?}");
    assert!(differences.is_empty(), "{differences:?}");
}
