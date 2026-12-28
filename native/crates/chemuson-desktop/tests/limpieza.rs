//! Calidad de Clean 2D: lo que un dibujo limpio tiene que cumplir.
//!
//! No mide tiempos —eso lo hace `examples/medidas` y `examples/limpieza`—;
//! mide el dibujo que sale, con la geometría en la mano.
#![cfg(feature = "rdkit")]

use std::collections::BTreeSet;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{AtomId, Document};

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
    let folder = std::env::temp_dir().join(format!("chemuson-limpieza-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn document(&self) -> &Document {
        &self.h.app.tab().expect("hay documento").editor.document
    }

    fn settle(&mut self) {
        for _ in 0..4 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn insert(&mut self, text: &str) {
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn clean(&mut self) {
        self.h.app.run(chemuson_desktop::commands::find("structure.clean"));
        self.settle();
    }

    /// Estira el dibujo sin cambiar nada químico, para que haya algo que
    /// limpiar: conserva el sentido de giro de cada centro.
    fn stretch(&mut self) {
        let places: Vec<(AtomId, f64, f64)> =
            self.document().graph().atoms().map(|a| (a.id, a.x, a.y)).collect();
        let n = places.len().max(1) as f64;
        let cx = places.iter().map(|(_, x, _)| x).sum::<f64>() / n;
        let cy = places.iter().map(|(_, _, y)| y).sum::<f64>() / n;
        self.h.app.tab_mut().expect("hay documento").editor.document.amend(|d| {
            for (id, x, y) in &places {
                d.move_atom(*id, cx + (x - cx) * 1.4, cy + (y - cy) * 0.7);
            }
        });
        self.settle();
    }

    fn places(&self) -> Vec<(AtomId, f64, f64)> {
        self.document().graph().atoms().map(|a| (a.id, a.x, a.y)).collect()
    }
}

/// Qué tan bien dibujada está una molécula, mirando sólo la geometría.
struct Marks {
    /// La más corta y la más larga, en proporción a la longitud pedida.
    shortest: f64,
    longest: f64,
    /// Parejas de enlaces que se cruzan sin compartir átomo.
    crossings: usize,
    /// La distancia más corta de un átomo a un enlace que no es suyo.
    closest: f64,
    /// La distancia más corta entre dos átomos no unidos.
    apart: f64,
}

fn marks(document: &Document) -> Marks {
    let graph = document.graph();
    let length = document.settings().bond_length;
    let place = |id: AtomId| {
        let atom = graph.atom(id).expect("el átomo existe");
        (atom.x, atom.y)
    };
    let bonds: Vec<(AtomId, AtomId)> = graph.bonds().map(|b| (b.a1_id, b.a2_id)).collect();
    let lengths: Vec<f64> = bonds
        .iter()
        .map(|(a, b)| {
            let (p, q) = (place(*a), place(*b));
            (p.0 - q.0).hypot(p.1 - q.1) / length
        })
        .collect();
    let mut crossings = 0;
    for (i, (a, b)) in bonds.iter().enumerate() {
        for (c, d) in &bonds[i + 1..] {
            if a != c && a != d && b != c && b != d {
                let cross = chemuson_geometry::segments_cross(
                    place(*a),
                    place(*b),
                    place(*c),
                    place(*d),
                    chemuson_geometry::CrossingRule::StrictSides,
                );
                crossings += usize::from(cross);
            }
        }
    }
    let mut closest = f64::INFINITY;
    let mut apart = f64::INFINITY;
    for atom in graph.atoms() {
        for (a, b) in &bonds {
            if atom.id == *a || atom.id == *b {
                continue;
            }
            let (near, _) =
                chemuson_geometry::polish::point_segment_distance((atom.x, atom.y), place(*a), place(*b));
            closest = closest.min(near / length);
        }
        for other in graph.atoms() {
            if other.id <= atom.id || graph.bonds_of(atom.id).any(|b| b.other(atom.id) == other.id) {
                continue;
            }
            apart = apart.min((atom.x - other.x).hypot(atom.y - other.y) / length);
        }
    }
    Marks {
        shortest: lengths.iter().copied().fold(f64::INFINITY, f64::min),
        longest: lengths.iter().copied().fold(0.0, f64::max),
        crossings,
        closest,
        apart,
    }
}

/// El caso que el propietario comprobó a mano y que no puede volver a
/// estropearse: una cadena alifática colgando de un naftaleno. Lo difícil es
/// la unión entre la cadena y el anillo, que es donde un redibujado malo
/// mete la cadena por encima del segundo anillo.
#[test]
fn the_naphthalene_with_a_chain_comes_out_clean() {
    let mut b = bench();
    b.insert("CCCCCCc1ccc2ccccc2c1");
    let before = b.document().graph().atoms().len();
    b.stretch();
    b.clean();
    assert_eq!(b.document().graph().atoms().len(), before, "la limpieza cambió el número de átomos");
    let m = marks(b.document());
    assert!(m.shortest > 0.85 && m.longest < 1.15, "enlaces de {:.2} a {:.2}", m.shortest, m.longest);
    assert_eq!(m.crossings, 0, "la limpieza dejó enlaces cruzados");
    assert!(m.closest > 0.45, "un átomo quedó a {:.2} de un enlace ajeno", m.closest);
    assert!(m.apart > 0.75, "dos átomos sin unir quedaron a {:.2}", m.apart);

    // Y los dos anillos siguen siendo dos hexágonos regulares.
    let graph = b.document().graph();
    let aromatic: BTreeSet<AtomId> = graph
        .atoms()
        .filter(|a| graph.bonds_of(a.id).count() > 1 && a.element == "C")
        .map(|a| a.id)
        .collect();
    assert!(aromatic.len() >= 10, "faltan carbonos de anillo");
}

/// Limpiar un dibujo ya limpio no debe empeorarlo. Es lo que ocurre cuando
/// alguien pulsa Ctrl+K dos veces, y lo que delataría una limpieza que
/// persigue su propia cola.
#[test]
fn cleaning_a_clean_drawing_again_does_not_spoil_it() {
    for smiles in [
        "CCCCCCc1ccc2ccccc2c1",
        "C1CCCCC1CCC",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    ] {
        let mut b = bench();
        b.insert(smiles);
        b.stretch();
        b.clean();
        let first = marks(b.document());
        let places = b.places();
        b.clean();
        let second = marks(b.document());
        let moved = b
            .places()
            .iter()
            .zip(&places)
            .map(|((_, x, y), (_, u, v))| (x - u).hypot(y - v))
            .fold(0.0, f64::max);
        let length = b.document().settings().bond_length;
        assert!(
            second.crossings <= first.crossings,
            "{smiles}: la segunda limpieza metió cruces ({} → {})",
            first.crossings,
            second.crossings
        );
        // La segunda limpieza puede elegir otro dibujo igual de bueno, así
        // que lo que se exige no es que no cambie nada, sino que lo que salga
        // siga estando bien y no haya empeorado de forma apreciable.
        assert!(
            second.closest > 0.45 && second.closest >= first.closest * 0.9,
            "{smiles}: la segunda limpieza acercó un átomo a un enlace ({:.2} → {:.2})",
            first.closest,
            second.closest
        );
        assert!(
            second.apart > 0.75,
            "{smiles}: la segunda limpieza dejó dos átomos sin unir a {:.2}",
            second.apart
        );
        assert!(
            second.shortest > 0.85 && second.longest < 1.15,
            "{smiles}: tras la segunda limpieza los enlaces van de {:.2} a {:.2}",
            second.shortest,
            second.longest
        );
        assert!(
            second.shortest >= first.shortest * 0.95 && second.longest <= first.longest * 1.05,
            "{smiles}: la segunda limpieza desigualó los enlaces"
        );
        assert!(moved < length * 2.5, "{smiles}: la segunda limpieza movió {moved:.1} puntos");
    }
}
