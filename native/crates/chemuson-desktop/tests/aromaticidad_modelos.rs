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
use std::collections::BTreeSet;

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

/// Qué átomos y qué enlaces da el CPE por aromáticos, por el identificador
/// del documento: los de los anillos que juzga aromáticos.
fn aromatic_for_the_engine(graph: &chemuson_document::MolGraph) -> (BTreeSet<i64>, BTreeSet<i64>) {
    use chemuson_document::perception::engine as cpe;
    let m = perception::structural(graph);
    let rings = cpe::cycles::perceive(&m);
    let parts = cpe::chemistry::aromatic_parts(&m, &rings);
    (parts.atoms.iter().map(|a| m.atom(*a).id).collect(), parts.bonds.iter().map(|b| m.bond(*b).id).collect())
}

/// Lo mismo según RDKit, de su propio resumen.
fn aromatic_for_rdkit(summary: &serde_json::Value) -> (BTreeSet<i64>, BTreeSet<i64>) {
    let ids = |key: &str| -> BTreeSet<i64> {
        summary[key]
            .as_array()
            .unwrap_or_else(|| panic!("RDKit dice qué {key} son aromáticos"))
            .iter()
            .map(|id| id.as_i64().expect("identificador"))
            .collect()
    };
    (ids("aromatic_atom_ids"), ids("aromatic_bond_ids"))
}

/// Veinticinco estructuras, de las fáciles a las que se discuten.
const CORPUS: [(&str, &str); 45] = [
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
    // Los que pidió el propietario y faltaban: antiaromáticos, fusionados
    // grandes y un macrociclo con pares libres.
    ("pentaleno", "C1=CC2=CC=CC2=C1"),
    ("bifenileno", "c1ccc2c(c1)-c1ccccc1-2"),
    ("coroneno", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61"),
    ("ciclobutadieno", "C1=CC=C1"),
    ("isoquinolina", "c1ccc2cnccc2c1"),
    ("pirazol", "c1cn[nH]c1"),
    ("porfina", "C1=CC2=CC3=CC=C(N3)C=C3C=CC(=N3)C=C3C=CC(=N3)C=C1N2"),
];

/// Las diferencias que están **documentadas y explicadas**. Dos modelos de
/// aromaticidad son dos convenios, no dos teoremas, y pueden separarse donde
/// la química misma se discute. Lo que esta prueba no deja pasar es una
/// diferencia nueva, ni que desaparezca una de éstas sin que nadie lo mire.
///
/// **Porfina.** El motor da por aromáticos los cuatro anillos de cinco y el
/// de dieciséis; RDKit deja fuera los carbonos β de los dos anillos de
/// pirrolenina (`=N-`). Los dos tienen razones: en la descripción clásica, la
/// aromaticidad de la porfina la lleva el circuito interno de 18 electrones y
/// esos dos enlaces C=C son dobles localizados, que es lo que dice RDKit; en
/// el motor, esos anillos entran porque el **sistema** cumple 4n+2 y ellos
/// están conjugados dentro de él. Queda escrito en `KNOWN_LIMITATIONS.md`.
const EXPLAINED: [(&str, &str); 2] = [
    ("porfina", "átomos sólo del motor [12, 13, 18, 19], sólo de RDKit []"),
    ("porfina", "enlaces sólo del motor [14, 16, 17, 21, 23, 24], sólo de RDKit []"),
];

#[test]
fn the_engine_and_rdkit_see_the_same_aromatic_atoms_and_bonds() {
    let mut b = bench();
    let mut differences: Vec<String> = Vec::new();
    let (mut atoms_seen, mut bonds_seen) = (0, 0);
    for (name, smiles) in CORPUS {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let summary = formats::summary(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit resume la estructura");
        let (their_atoms, their_bonds) = aromatic_for_rdkit(&summary);
        let (my_atoms, my_bonds) = aromatic_for_the_engine(&graph);
        // El recuento de RDKit tiene que cuadrar con su propia lista: si no,
        // el identificador se está perdiendo por el camino y la comparación
        // no valdría nada.
        let counted = summary["aromatic_atoms"].as_u64().expect("recuento") as usize;
        assert_eq!(
            counted,
            their_atoms.len(),
            "{name}: RDKit cuenta {counted} y lista {}",
            their_atoms.len()
        );
        if my_atoms != their_atoms {
            differences.push(format!(
                "{name}: átomos sólo del motor {:?}, sólo de RDKit {:?}",
                my_atoms.difference(&their_atoms).collect::<Vec<_>>(),
                their_atoms.difference(&my_atoms).collect::<Vec<_>>()
            ));
        }
        if my_bonds != their_bonds {
            differences.push(format!(
                "{name}: enlaces sólo del motor {:?}, sólo de RDKit {:?}",
                my_bonds.difference(&their_bonds).collect::<Vec<_>>(),
                their_bonds.difference(&my_bonds).collect::<Vec<_>>()
            ));
        }
        atoms_seen += their_atoms.len();
        bonds_seen += their_bonds.len();
    }
    println!(
        "comparadas {} moléculas, {atoms_seen} átomos y {bonds_seen} enlaces aromáticos; diferencias: {differences:#?}",
        CORPUS.len()
    );
    // Que no se declare acuerdo sin haber comparado nada.
    assert!(atoms_seen > 300 && bonds_seen > 300, "{atoms_seen} átomos y {bonds_seen} enlaces");
    let explained: Vec<String> = EXPLAINED.iter().map(|(name, what)| format!("{name}: {what}")).collect();
    assert_eq!(differences, explained, "las diferencias no son las documentadas");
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

/// Qué ve el motor sobre un grafo cualquiera, en cuentas: para comparar dos
/// dibujos de la misma molécula cuando los identificadores no coinciden.
fn counted_for_the_engine(graph: &chemuson_document::MolGraph) -> (usize, usize) {
    let (atoms, bonds) = aromatic_for_the_engine(graph);
    (atoms.len(), bonds.len())
}

/// Lo mismo escrito de dos maneras tiene que dar lo mismo: con los enlaces
/// repartidos a la manera de Kekulé o con el anillo marcado como aromático.
/// Son dos dibujos del mismo compuesto, no dos compuestos.
#[test]
fn a_kekule_drawing_and_an_aromatic_ring_see_the_same_thing() {
    let mut b = bench();
    let pairs = [
        ("benceno", "c1ccccc1", "C1=CC=CC=C1"),
        ("naftaleno", "c1ccc2ccccc2c1", "C1=CC2=CC=CC=C2C=C1"),
        ("piridina", "c1ccncc1", "C1=CC=NC=C1"),
        ("pirrol", "c1cc[nH]c1", "C1=CNC=C1"),
        ("furano", "c1ccoc1", "C1=COC=C1"),
        ("indol", "c1ccc2[nH]ccc2c1", "C1=CC2=C(C=C1)C=CN2"),
        ("antraceno", "c1ccc2cc3ccccc3cc2c1", "C1=CC2=CC3=CC=CC=C3C=C2C=C1"),
        ("tiofeno", "c1ccsc1", "C1=CSC=C1"),
    ];
    let mut drifted: Vec<String> = Vec::new();
    for (name, aromatic, kekule) in pairs {
        b.draw(aromatic);
        let one = counted_for_the_engine(b.h.app.tab().expect("hoja").editor.document.graph());
        b.draw(kekule);
        let two = counted_for_the_engine(b.h.app.tab().expect("hoja").editor.document.graph());
        if one != two {
            drifted.push(format!("{name}: marcado {one:?}, con líneas {two:?}"));
        }
    }
    assert!(drifted.is_empty(), "{drifted:#?}");
}

/// La aromaticidad no se mueve con la molécula. Girar, trasladar o escalar un
/// dibujo no cambia ni un enlace: el motor no mira coordenadas, y esto lo
/// comprueba en vez de darlo por supuesto.
#[test]
fn moving_the_drawing_changes_nothing() {
    let mut b = bench();
    for (name, smiles) in
        [("cafeína", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"), ("pireno", "c1cc2ccc3cccc4ccc(c1)c2c34")]
    {
        b.draw(smiles);
        let document = &mut b.h.app.tab_mut().expect("hoja").editor.document;
        let before = aromatic_for_the_engine(document.graph());
        let ids: Vec<_> = document.graph().atoms().map(|atom| atom.id).collect();
        document.begin("Mover");
        for id in ids {
            document.edit_atom(id, |atom| {
                // Un giro de 37 grados, un desplazamiento y una escala.
                let (c, s) = (37.0_f64).to_radians().sin_cos();
                let (x, y) = (atom.x * 2.5, atom.y * 2.5);
                atom.x = x * s - y * c + 140.0;
                atom.y = x * c + y * s - 75.0;
            });
        }
        document.commit();
        let after = aromatic_for_the_engine(document.graph());
        assert_eq!(before, after, "{name}: mover el dibujo cambió la aromaticidad");
    }
}

/// Romper un anillo quita su aromaticidad, y deshacer la devuelve igual: los
/// mismos átomos y los mismos enlaces, no sólo la misma cantidad.
///
/// Con el naftaleno se ve además que el motor no se conforma con «es un
/// anillo y está conjugado»: al abrir un ciclo, el que queda se parece a un
/// o-xilileno —dos dobles enlaces exocíclicos y cuatro electrones dentro—, y
/// eso no es aromático. Deshacer devuelve los diez átomos.
#[test]
fn breaking_a_ring_and_undoing_it_gives_the_same_aromaticity_back() {
    let mut b = bench();
    for (name, smiles, atoms, left) in [("benceno", "c1ccccc1", 6, 0), ("naftaleno", "c1ccc2ccccc2c1", 10, 0)]
    {
        b.draw(smiles);
        let document = &mut b.h.app.tab_mut().expect("hoja").editor.document;
        let before = aromatic_for_the_engine(document.graph());
        assert_eq!(before.0.len(), atoms, "{name}: átomos aromáticos de partida");

        let victim = document
            .graph()
            .bonds()
            .find(|bond| {
                bond.order == 1
                    && [bond.a1_id, bond.a2_id].iter().all(|id| document.graph().bonds_of(*id).count() == 2)
            })
            .expect("hay un enlace sencillo del borde")
            .id;
        document.begin("Borrar enlace");
        document.remove_bond(victim);
        document.commit();
        let open = aromatic_for_the_engine(document.graph());
        assert_eq!(open.0.len(), left, "{name}: abierto el anillo queda {open:?}");

        document.undo();
        assert_eq!(
            aromatic_for_the_engine(document.graph()),
            before,
            "{name}: deshacer no devolvió lo mismo"
        );

        document.redo();
        assert_eq!(aromatic_for_the_engine(document.graph()), open, "{name}: rehacer no deja lo mismo");

        document.undo();
        assert_eq!(aromatic_for_the_engine(document.graph()), before, "{name}: la segunda vuelta no cuadra");
    }
}
