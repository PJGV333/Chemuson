//! Prioridades de Cahn, Ingold y Prelog: lo que dice el motor propio y lo
//! que dice RDKit, sobre el mismo dibujo.
//!
//! El motor del CPE ordena los sustituyentes y, con el dibujo delante,
//! asigna R o S y Z o E sin preguntar a nadie. RDKit hace lo mismo por su
//! cuenta, con `CIPLabeler::assignCIPLabels` —la implementación moderna de
//! las reglas, no el asignador aproximado histórico—. Aquí se comparan: **dos
//! implementaciones independientes sobre la misma estructura**.
//!
//! La prueba no se conforma con «coincidieron bastantes». Por cada molécula
//! se exige **el reparto exacto**: cuántos descriptores resuelve el motor,
//! cuántos deja honestamente sin decidir, y ninguno ni mal ni de más. Si el
//! motor mejora y resuelve uno más, esta prueba falla y hay que venir a
//! subir el número a mano, mirando que la mejora sea de verdad.
#![cfg(feature = "rdkit")]

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, stereo as rdkit_stereo, worker, Service};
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

/// Lo que se espera de una molécula, descriptor a descriptor.
struct Case {
    name: &'static str,
    smiles: &'static str,
    /// Centros que RDKit etiqueta y el motor resuelve igual.
    centres: usize,
    /// Centros que RDKit etiqueta y el motor deja sin decidir, diciéndolo.
    unsure: usize,
    /// Dobles enlaces que RDKit etiqueta y el motor resuelve igual.
    sides: usize,
    /// Dobles enlaces que RDKit etiqueta y el motor deja sin decidir.
    unsure_sides: usize,
}

const fn case(
    name: &'static str,
    smiles: &'static str,
    centres: usize,
    unsure: usize,
    sides: usize,
    unsure_sides: usize,
) -> Case {
    Case { name, smiles, centres, unsure, sides, unsure_sides }
}

/// Lo que sale de comparar una molécula.
#[derive(Default, Debug)]
struct Tally {
    centres: usize,
    unsure: usize,
    sides: usize,
    unsure_sides: usize,
    /// Descriptores en los que los dos motores no coinciden. Tiene que ser
    /// siempre cero: es el fallo que importa.
    wrong: Vec<String>,
    /// Centros que el motor afirma y RDKit no ve. También cero.
    invented: Vec<String>,
}

fn compare(b: &mut Bench, smiles: &str) -> Tally {
    b.draw(smiles);
    let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
    let service = b.h.app.jobs.service.clone();
    let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
        .expect("RDKit contesta");
    let m = perception::structural(&graph);
    let hands: BTreeMap<_, _> = perception::hands(&graph, &m).into_iter().collect();
    let sides: BTreeMap<_, _> = perception::sides(&graph, &m).into_iter().collect();
    let mut tally = Tally::default();
    for (atom, label) in &theirs.cip {
        match hands.get(atom) {
            None | Some(Decision::No(_)) => tally.unsure += 1,
            Some(Decision::Is(hand)) if hand.letter() == label.as_str() => tally.centres += 1,
            Some(Decision::Is(hand)) => {
                tally.wrong.push(format!("átomo {atom}: el motor {} y RDKit {label}", hand.letter()))
            }
        }
    }
    for (bond, label) in &theirs.ez {
        match sides.get(bond) {
            None | Some(Decision::No(_)) => tally.unsure_sides += 1,
            Some(Decision::Is(side)) if side.letter() == label.as_str() => tally.sides += 1,
            Some(Decision::Is(side)) => {
                tally.wrong.push(format!("enlace {bond}: el motor {} y RDKit {label}", side.letter()))
            }
        }
    }
    for (atom, decision) in &hands {
        if matches!(decision, Decision::Is(_)) && !theirs.cip.contains_key(atom) {
            tally.invented.push(format!("átomo {atom}: el motor ve un centro que RDKit no etiqueta"));
        }
    }
    tally
}

/// Los casos, con su reparto esperado. Las cifras salieron de medir, no de
/// desear: cada una se comprobó mirando qué descriptor es cuál.
#[rustfmt::skip]
const CASES: [Case; 28] = [
    // Centros sencillos, uno o dos.
    case("ácido láctico (S)",        "C[C@H](O)C(=O)O",                        1, 0, 0, 0),
    case("alanina L",                "C[C@H](N)C(=O)O",                        1, 0, 0, 0),
    case("alanina D",                "C[C@@H](N)C(=O)O",                       1, 0, 0, 0),
    case("serina L",                 "OC[C@@H](N)C(=O)O",                      1, 0, 0, 0),
    case("2-butanol",                "CC[C@H](C)O",                            1, 0, 0, 0),
    case("bromoclorofluorometano",   "[C@H](F)(Cl)Br",                         1, 0, 0, 0),
    case("gliceraldehído",           "OC[C@@H](O)C=O",                         1, 0, 0, 0),
    case("treonina L",               "C[C@@H](O)[C@@H](N)C(=O)O",              2, 0, 0, 0),
    case("isoleucina L",             "CC[C@H](C)[C@@H](N)C(=O)O",              2, 0, 0, 0),
    // Dobles enlaces.
    case("cis-2-buteno",             r"C/C=C\C",                               0, 0, 1, 0),
    case("trans-2-buteno",           r"C/C=C/C",                               0, 0, 1, 0),
    case("ácido fumárico",           r"OC(=O)/C=C/C(=O)O",                     0, 0, 1, 0),
    case("ácido maleico",            r"OC(=O)/C=C\C(=O)O",                     0, 0, 1, 0),
    case("crotonaldehído",           r"C/C=C/C=O",                             0, 0, 1, 0),
    // Centros dependientes y anillos.
    case("ácido (R,R)-tartárico",    "O[C@@H]([C@H](O)C(=O)O)C(=O)O",          2, 0, 0, 0),
    case("ácido meso-tartárico",     "O[C@@H]([C@@H](O)C(=O)O)C(=O)O",         2, 0, 0, 0),
    // Los seis carbonos del mio-inositol tienen las dos ramas del anillo
    // iguales en constitución: sólo se separan por la configuración de los
    // centros que vienen detrás, que es la regla 4. El motor se abstiene en
    // los seis, y eso es lo correcto mientras no estén las reglas 3 a 5.
    case("mio-inositol",             "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@H](O)[C@H]1O", 0, 6, 0, 0),
    case("α-D-glucopiranosa",        "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", 5, 0, 0, 0),
    case("β-D-glucopiranosa",        "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", 5, 0, 0, 0),
    case("mentol",                   "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O",        3, 0, 0, 0),
    case("alcanfor",                 "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2",        2, 0, 0, 0),
    case("ácido quínico",            "O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O", 2, 2, 0, 0),
    case("efedrina",                 "C[C@@H](NC)[C@H](O)c1ccccc1",            2, 0, 0, 0),
    case("colesterol",               "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C", 8, 0, 0, 0),
    case("morfina",                  "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O", 5, 0, 0, 0),
    case("artemisinina",             "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3[C@]24[C@H]1CC[C@](C)(O3)OO4", 7, 0, 0, 0),
    // Isótopos: la regla 2 decidiendo de verdad.
    case("(R)-[1-2H]etanol",         "C[C@H](O)[2H]",                          1, 0, 0, 0),
    case("glicerol-1-13C marcado",   "OC[C@@H](O)[13CH2]O",                    1, 0, 0, 0),
];

/// Los que el motor todavía no sabe mirar, y tiene que **abstenerse**, no
/// equivocarse: centros sobre azufre o fósforo, que piden contar el par
/// libre como sustituyente.
#[rustfmt::skip]
const BEYOND: [(&str, &str); 3] = [
    ("sulfóxido de metilo y fenilo", "C[S@](=O)c1ccccc1"),
    ("sulfóxido de metilo y etilo",  "CC[S@@](C)=O"),
    ("óxido de metilfenilpropilfosfina", "CCC[P@](C)(=O)c1ccccc1"),
];

#[test]
fn every_case_gives_exactly_what_is_expected_of_it() {
    let mut b = bench();
    let (mut centres, mut sides, mut unsure) = (0, 0, 0);
    let mut off: Vec<String> = Vec::new();
    for Case { name, smiles, centres: want, unsure: want_unsure, sides: want_sides, unsure_sides } in CASES {
        let got = compare(&mut b, smiles);
        for bad in got.wrong.iter().chain(got.invented.iter()) {
            off.push(format!("{name}: {bad}"));
        }
        if (got.centres, got.unsure, got.sides, got.unsure_sides)
            != (want, want_unsure, want_sides, unsure_sides)
        {
            off.push(format!(
                "{name}: esperado {want} centros / {want_unsure} sin decidir / {want_sides} enlaces \
                 / {unsure_sides} enlaces sin decidir, y salió {} / {} / {} / {}",
                got.centres, got.unsure, got.sides, got.unsure_sides
            ));
        }
        centres += got.centres;
        sides += got.sides;
        unsure += got.unsure + got.unsure_sides;
    }
    println!("CIP: {centres} centros y {sides} enlaces de acuerdo; {unsure} sin decidir");
    assert!(off.is_empty(), "{off:#?}");
    // Que no se declare acuerdo sin haber comparado nada.
    assert_eq!(centres, 56, "el total de centros comparados cambió");
    assert_eq!(sides, 5, "el total de enlaces comparados cambió");
}

#[test]
fn what_the_engine_cannot_do_yet_it_leaves_alone() {
    let mut b = bench();
    let mut claimed: Vec<String> = Vec::new();
    for (name, smiles) in BEYOND {
        let got = compare(&mut b, smiles);
        for bad in got.wrong.iter().chain(got.invented.iter()) {
            claimed.push(format!("{name}: {bad}"));
        }
        if got.centres > 0 {
            claimed.push(format!("{name}: el motor resolvió {} centros que no sabe mirar", got.centres));
        }
    }
    assert!(claimed.is_empty(), "{claimed:#?}");
}

/// Metamórfica: la misma molécula escrita de otra manera tiene que dar los
/// mismos descriptores. El viaje de ida y vuelta por SMILES reordena los
/// átomos, cambia las coordenadas y rehace las cuñas; la química no.
#[test]
fn the_descriptors_do_not_depend_on_the_order_of_the_atoms() {
    let mut b = bench();
    let mut drifted: Vec<String> = Vec::new();
    for Case { name, smiles, .. } in CASES {
        let before = letters(&mut b, smiles);
        let again = {
            let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
            let service = b.h.app.jobs.service.clone();
            formats::to_smiles(&service, &graph).expect("RDKit escribe el SMILES")
        };
        let after = letters(&mut b, &again);
        if before != after {
            drifted.push(format!("{name}: {before:?} y, tras el viaje, {after:?} ({again})"));
        }
    }
    assert!(drifted.is_empty(), "{drifted:#?}");
}

/// Los descriptores de una molécula, en orden, sin mirar a qué átomo van:
/// tras reordenar los átomos, los identificadores no son comparables, pero
/// el conjunto de letras sí.
fn letters(b: &mut Bench, smiles: &str) -> (Vec<&'static str>, Vec<&'static str>) {
    b.draw(smiles);
    let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
    let m = perception::structural(&graph);
    let mut hands: Vec<&'static str> = perception::hands(&graph, &m)
        .into_iter()
        .filter_map(|(_, d)| match d {
            Decision::Is(hand) => Some(hand.letter()),
            Decision::No(_) => None,
        })
        .collect();
    let mut sides: Vec<&'static str> = perception::sides(&graph, &m)
        .into_iter()
        .filter_map(|(_, d)| match d {
            Decision::Is(side) => Some(side.letter()),
            Decision::No(_) => None,
        })
        .collect();
    hands.sort_unstable();
    sides.sort_unstable();
    (hands, sides)
}

/// Un centro cuya configuración **sólo** depende de la geometría de dos
/// dobles enlaces: las dos ramas son el mismo but-2-enilo, una Z y otra E.
/// Lo separa la regla 3, que el motor propio no tiene.
///
/// Hasta CPE-III el centro **se perdía**, y se culpaba al dibujo. No era el dibujo: las
/// cuñas y el MOL lo conservaban. Lo borraba la reconstrucción del grafo, que
/// percibía la estereoquímica antes de aplicar la geometría de los dobles enlaces —y
/// entonces las dos ramas son iguales y el centro no lo es—, y la pregunta por
/// el dibujo, que olvidaba que esos dobles enlaces la tenían declarada.
///
/// Ahora RDKit lo etiqueta desde el documento y el motor propio señala el sitio como
/// dependiente, sin ponerle letra: la regla 3 sigue sin estar.
#[test]
fn a_centre_that_hangs_on_two_double_bonds_survives_the_drawing() {
    let mut b = bench();
    for (smiles, letter) in [
        (r"O[C@H](C/C=C\C)C/C=C/C", "S"),
        (r"O[C@@H](C/C=C\C)C/C=C/C", "R"),
        (r"O[C@H](/C=C\C)/C=C/C", "S"),
        (r"O[C@@H](/C=C\C)/C=C/C", "R"),
    ] {
        let got = compare(&mut b, smiles);
        assert!(got.wrong.is_empty() && got.invented.is_empty(), "{smiles}: {got:?}");
        assert_eq!((got.sides, got.unsure_sides), (2, 0), "{smiles}: los dos dobles enlaces coinciden");
        assert_eq!((got.centres, got.unsure), (0, 1), "{smiles}: RDKit lo ve, el motor no decide");
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let service = b.h.app.jobs.service.clone();
        let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit contesta");
        assert_eq!(theirs.cip.values().map(String::as_str).collect::<Vec<_>>(), [letter], "{smiles}");
        // Y sale en el SMILES que se exporta: otra vuelta da la misma letra.
        let again = formats::to_smiles(&service, &graph).expect("RDKit escribe el SMILES");
        assert!(again.contains('@'), "{smiles}: {again}");
        compare(&mut b, &again);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let theirs = rdkit_stereo::derive(&service, &graph, &chemuson_chemistry::client::Cancel::new())
            .expect("RDKit contesta");
        assert_eq!(theirs.cip.values().map(String::as_str).collect::<Vec<_>>(), [letter], "{again}");
        let m = perception::structural(&graph);
        let pointed = perception::engine::stereo::sites(&m)
            .into_iter()
            .filter(|site| site.kind == perception::engine::stereo::Kind::Dependent)
            .count();
        assert_eq!(pointed, 1, "{smiles}");
    }
    // El control: con las dos ramas iguales también en la forma, no hay centro.
    let got = compare(&mut b, r"O[C@H](C/C=C/C)C/C=C/C");
    assert_eq!((got.centres, got.unsure, got.sides), (0, 0, 2), "{got:?}");
}

/// Lo que el motor dice de un grafo, sin números de átomo: cada formato pone los suyos.
fn seen(graph: &chemuson_document::MolGraph) -> Vec<String> {
    use perception::engine::{chemistry, groups, symmetry};
    let m = perception::structural(graph);
    let sorted = |mut all: Vec<String>| {
        all.sort();
        all.join(" ")
    };
    let hand = |d: &Decision<_>| if let Decision::Is(h) = d { perception::Hand::letter(*h) } else { "?" };
    let side = |d: &Decision<_>| if let Decision::Is(s) = d { perception::Side::letter(*s) } else { "?" };
    vec![
        sorted(groups::find(&m).iter().map(|g| g.kind.key().to_owned()).collect()),
        sorted(perception::hands(graph, &m).iter().map(|(_, d)| hand(d).to_string()).collect()),
        sorted(perception::sides(graph, &m).iter().map(|(_, d)| side(d).to_string()).collect()),
        format!("aromáticos {}", chemistry::aromatic_parts(&m, m.rings()).atoms.len()),
        format!("órbitas {}", symmetry::orbits(&m).count),
    ]
}

/// Escribir la molécula en MOL, CML o SMILES y volverla a leer no cambia lo que el
/// motor ve en ella: las cuñas, los dobles enlaces, la carga y las masas viajan.
#[test]
fn the_format_does_not_change_the_molecule() {
    let mut b = bench();
    let service = b.h.app.jobs.service.clone();
    let mut wrong = Vec::new();
    for smiles in [
        "C[C@H](N)C(=O)O",
        "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
        "C/C=C/C(=O)OC",
        "C/C=C\\CC#N",
        "NC(=O)Oc1ccccc1",
        "O=C1NC(=O)c2ccccc12",
        "c1ccc2[nH]ccc2c1",
        "c1ccc2cccc2cc1",
        "O=c1cc[nH]cc1",
        "[O-]C(=O)c1cc[n+](C)cc1",
        "[13CH3][C@H](C)O",
        "C1CC2CCC1C2",
        "CC(=O)SC.OC(=O)CCCl",
        "O[C@H](C/C=C\\C)C/C=C/C",
    ] {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let direct = seen(&graph);
        let mol = formats::to_mol(&service, &graph).expect("MOL");
        let cml = chemuson_chemistry::cml::write(&service, &graph);
        let text = formats::to_smiles(&service, &graph).expect("SMILES");
        let back = [
            ("MOL", formats::from_mol(&service, &mol).expect("leer MOL")),
            ("CML", chemuson_chemistry::cml::read(&service, &cml).expect("leer CML").graph),
            ("SMILES", formats::from_smiles(&service, &text).expect("leer SMILES")),
        ];
        for (format, graph) in &back {
            let now = seen(graph);
            if now != direct {
                wrong.push(format!("{smiles} por {format}:\n  {direct:?}\n  {now:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
