//! Qué cadena elige el motor de prioridades como progenitora, y por qué.
//!
//! Esto no compara con RDKit: RDKit no elige cadenas principales. Compara con
//! lo que **el nombre IUPAC de cada compuesto dice** que es su progenitor: si
//! el ácido se llama 2-etilbutanoico, su cadena principal tiene cuatro
//! carbonos y pasa por el carboxilo, aunque en la molécula haya una de cinco.
//!
//! Son casos de aceptación, no una demostración: cubren lo acíclico con un
//! grupo característico, que es hasta donde llega el motor hoy.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::perception;
use chemuson_document::perception::engine as cpe;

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
    let folder = std::env::temp_dir().join(format!("chemuson-progenitor-{}-{id}", std::process::id()));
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

/// Lo que se mira de una elección: cuántos carbonos tiene la cadena, qué clase
/// manda, cuántas veces aparece el grupo principal en la cadena y qué
/// localizadores le tocan.
#[derive(Debug, PartialEq, Eq)]
struct Picked {
    carbons: usize,
    class: Option<cpe::priorities::Class>,
    on_chain: usize,
    locants: Vec<usize>,
}

fn pick(graph: &chemuson_document::MolGraph) -> Option<Picked> {
    let m = perception::structural(graph);
    let principal = cpe::priorities::principal_group(&m);
    let choice = cpe::priorities::principal_chain(&m)?;
    let winner = choice.winner?.atoms;
    // Los localizadores del grupo principal, numerando desde el extremo que
    // los deje más bajos.
    let locants_from = |chain: &[usize]| -> Vec<usize> {
        chain
            .iter()
            .enumerate()
            .filter(|(_, atom)| principal.sites.contains(atom))
            .map(|(index, _)| index + 1)
            .collect()
    };
    let forward = locants_from(&winner);
    let mut other = winner.clone();
    other.reverse();
    let backward = locants_from(&other);
    let locants = if forward <= backward { forward } else { backward };
    Some(Picked {
        carbons: winner.len(),
        class: principal.class,
        on_chain: winner.iter().filter(|atom| principal.sites.contains(atom)).count(),
        locants,
    })
}

fn class(kind: cpe::groups::Kind) -> Option<cpe::priorities::Class> {
    cpe::priorities::class_of(kind)
}

/// El nombre dice cuál es el progenitor; aquí se comprueba que el motor
/// elige ése.
#[test]
fn the_parent_chain_is_the_one_the_iupac_name_says() {
    use cpe::groups::Kind;
    let cases: Vec<(&str, &str, Picked)> = vec![
        ("butano", "CCCC", Picked { carbons: 4, class: None, on_chain: 0, locants: vec![] }),
        ("2-metilpropano", "CC(C)C", Picked { carbons: 3, class: None, on_chain: 0, locants: vec![] }),
        ("2-metilbutano", "CCC(C)C", Picked { carbons: 4, class: None, on_chain: 0, locants: vec![] }),
        ("3-metilpentano", "CCC(C)CC", Picked { carbons: 5, class: None, on_chain: 0, locants: vec![] }),
        (
            "2,2,4-trimetilpentano",
            "CC(C)CC(C)(C)C",
            Picked { carbons: 5, class: None, on_chain: 0, locants: vec![] },
        ),
        ("3-etilpentano", "CCC(CC)CC", Picked { carbons: 5, class: None, on_chain: 0, locants: vec![] }),
        (
            "ácido butanoico",
            "CCCC(=O)O",
            Picked { carbons: 4, class: class(Kind::CarboxylicAcid), on_chain: 1, locants: vec![1] },
        ),
        (
            // Hay una cadena de cinco carbonos que no pasa por el carboxilo.
            // La principal es la de cuatro que sí pasa: eso es P-44.1.1.
            "ácido 2-etilbutanoico",
            "CCC(CC)C(=O)O",
            Picked { carbons: 4, class: class(Kind::CarboxylicAcid), on_chain: 1, locants: vec![1] },
        ),
        (
            "ácido 4-hidroxibutanoico",
            "OCCCC(=O)O",
            Picked { carbons: 4, class: class(Kind::CarboxylicAcid), on_chain: 1, locants: vec![1] },
        ),
        (
            "ácido pentanodioico",
            "OC(=O)CCCC(=O)O",
            Picked { carbons: 5, class: class(Kind::CarboxylicAcid), on_chain: 2, locants: vec![1, 5] },
        ),
        (
            "butan-2-ol",
            "CCC(O)C",
            Picked { carbons: 4, class: class(Kind::Alcohol2), on_chain: 0, locants: vec![] },
        ),
        (
            "4-hidroxibutan-2-ona",
            "CC(=O)CCO",
            Picked { carbons: 4, class: class(Kind::Ketone), on_chain: 1, locants: vec![2] },
        ),
        (
            "butanal",
            "CCCC=O",
            Picked { carbons: 4, class: class(Kind::Aldehyde), on_chain: 1, locants: vec![1] },
        ),
        (
            "pentano-2,4-diona",
            "CC(=O)CC(=O)C",
            Picked { carbons: 5, class: class(Kind::Ketone), on_chain: 2, locants: vec![2, 4] },
        ),
        (
            "3-metilbutan-2-ona",
            "CC(=O)C(C)C",
            Picked { carbons: 4, class: class(Kind::Ketone), on_chain: 1, locants: vec![2] },
        ),
    ];
    let mut b = bench();
    for (name, smiles, expected) in cases {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let got = pick(&graph).unwrap_or_else(|| panic!("{name}: el motor no eligió cadena"));
        assert_eq!(got, expected, "{name} ({smiles})");
    }
}

/// El alcohol de un alcohol está en el oxígeno, que no es de la cadena de
/// carbonos: por eso `on_chain` es cero en el butan-2-ol y no es un fallo. Lo
/// que no puede pasar es que el motor crea que manda otra clase.
#[test]
fn a_group_whose_centre_is_not_a_carbon_is_still_the_one_in_charge() {
    let mut b = bench();
    b.draw("CCC(O)C");
    let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
    let m = perception::structural(&graph);
    let principal = cpe::priorities::principal_group(&m);
    assert_eq!(principal.class, cpe::priorities::class_of(cpe::groups::Kind::Alcohol2));
    assert_eq!(principal.sites.len(), 1, "un solo hidroxilo");
    assert_eq!(m.atoms()[principal.sites[0]].z, 8, "y está en el oxígeno");
}

/// La elección no depende del orden en que estén los átomos: se dibuja la
/// molécula, se escribe otra vez en SMILES y se vuelve a dibujar.
#[test]
fn the_parent_chain_does_not_depend_on_the_order_of_the_atoms() {
    let cases = ["CCC(CC)C(=O)O", "OC(=O)CCCC(=O)O", "CC(=O)CC(=O)C", "CC(C)CC(C)(C)C", "OCCCC(=O)O"];
    let mut b = bench();
    for smiles in cases {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let first = pick(&graph).unwrap_or_else(|| panic!("{smiles}: no eligió"));
        let service = b.h.app.jobs.service.clone();
        let written = formats::to_smiles(&service, &graph).expect("se escribe");
        b.draw(&written);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let again = pick(&graph).unwrap_or_else(|| panic!("{written}: no eligió"));
        assert_eq!(first, again, "{smiles} escrito como {written}");
    }
}

/// En el ácido 3-cianopropanoico el progenitor es propanoico: el nitrilo se cita como
/// prefijo «ciano-», y ese prefijo se lleva su carbono fuera del esqueleto. Cuando el
/// nitrilo es el grupo principal, su carbono sí es de la cadena. Hasta CPE-III esta
/// prueba fijaba el error —cuatro carbonos— a la espera de que se arreglara.
#[test]
fn a_cyano_carbon_belongs_to_the_chain_only_when_the_nitrile_is_in_charge() {
    let mut b = bench();
    for (smiles, kind, carbons) in [
        ("N#CCCC(=O)O", cpe::groups::Kind::CarboxylicAcid, 3),
        ("N#CCCC(N)=O", cpe::groups::Kind::Amide, 3),
        // Un nitrilo manda sobre un alcohol: es el 4-hidroxibutanonitrilo.
        ("N#CCCCO", cpe::groups::Kind::Nitrile, 4),
        ("N#CCCC", cpe::groups::Kind::Nitrile, 4),
        ("N#CCCC#N", cpe::groups::Kind::Nitrile, 4),
    ] {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let got = pick(&graph).expect("elige cadena");
        assert_eq!(got.class, cpe::priorities::class_of(kind), "{smiles}");
        assert_eq!(got.carbons, carbons, "{smiles}");
    }
}

/// Lo que el motor elige cuando hay anillos y cadenas a la vez. El nombre del
/// compuesto dice cuál es el progenitor: en el ácido benzoico es el anillo
/// —P-44.1.2.2, «a ring or ring system has seniority over a chain»— y en el
/// 2-feniletan-1-ol es la cadena, porque el hidroxilo cuelga de ella y no del
/// anillo, y eso lo decide antes P-44.1.1.
#[test]
fn between_a_ring_and_a_chain_the_name_says_which_one_wins() {
    // (nombre, SMILES, cuántos átomos tiene el progenitor, si es anillo)
    let cases: [(&str, &str, usize, bool); 10] = [
        ("benceno", "c1ccccc1", 6, true),
        ("tolueno, progenitor el anillo", "Cc1ccccc1", 6, true),
        ("ácido benzoico, el anillo", "OC(=O)c1ccccc1", 6, true),
        ("ácido ciclohexanocarboxílico, el anillo", "OC(=O)C1CCCCC1", 6, true),
        // Aquí el carboxilo está a dos enlaces del anillo: no cuelga de él, y
        // la cadena que sí lo lleva gana por P-44.1.1.
        ("ácido 2-fenilacético, la cadena", "OC(=O)Cc1ccccc1", 2, false),
        ("2-feniletan-1-ol, la cadena", "OCCc1ccccc1", 2, false),
        ("1-feniletan-1-ol, la cadena", "CC(O)c1ccccc1", 2, false),
        ("ciclohexanol, el anillo", "OC1CCCCC1", 6, true),
        // Dos anillos sueltos y nada que los distinga salvo que uno es
        // heterociclo: P-44.2.1(a).
        ("piridina y benceno, el heterociclo", "c1ccccc1.c1ccncc1", 6, true),
        // Naftaleno y benceno: más anillos, P-44.2.1(d).
        ("naftaleno y benceno, el de dos anillos", "c1ccc2ccccc2c1.c1ccccc1", 10, true),
    ];
    let mut b = bench();
    for (name, smiles, atoms, is_ring) in cases {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let m = perception::structural(&graph);
        let choice = cpe::priorities::principal_structure(&m);
        let winner = choice
            .winner
            .unwrap_or_else(|| panic!("{name}: no eligió progenitor; empatados {:?}", choice.tied));
        assert_eq!(winner.ring, is_ring, "{name} ({smiles}): ¿anillo?");
        assert_eq!(winner.atoms.len(), atoms, "{name} ({smiles}): átomos del progenitor");
    }
}

/// En el heterociclo de la piridina manda el nitrógeno, y en el del furano el
/// oxígeno: P-44.2.1(b) antes que (c). Con los dos delante, gana el que tiene
/// nitrógeno aunque el oxígeno vaya antes en la secuencia de heteroátomos.
#[test]
fn nitrogen_comes_before_the_heteroatom_sequence() {
    let mut b = bench();
    b.draw("c1ccoc1.c1ccncc1");
    let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
    let m = perception::structural(&graph);
    let choice = cpe::priorities::principal_structure(&m);
    let winner = choice.winner.expect("elige");
    assert!(winner.atoms.iter().any(|atom| m.atoms()[*atom].z == 7), "gana la piridina, la del nitrógeno");
    assert!(
        choice.steps.iter().any(|step| step.test == cpe::priorities::Test::HasNitrogen),
        "y lo decidió P-44.2.1(b): {:?}",
        choice.steps
    );
}

/// Numera el progenitor que el motor elige, sea cadena o anillo sencillo.
fn numbered(graph: &chemuson_document::MolGraph) -> Option<(Vec<usize>, Vec<usize>, Vec<usize>)> {
    let m = perception::structural(graph);
    let principal = cpe::priorities::principal_group(&m);
    let parent = cpe::priorities::principal_structure(&m).winner?;
    let what = cpe::numbering::What { m: &m, principal: &principal.sites, members: &principal.members };
    let numbering = if parent.ring {
        cpe::numbering::ring(&what, &parent.atoms)?
    } else {
        cpe::numbering::chain(&what, &parent.atoms)
    };
    // Los localizadores del grupo principal: el del átomo que lo lleva.
    let suffix: Vec<usize> = {
        let mut out: Vec<usize> = parent
            .atoms
            .iter()
            .filter(|atom| {
                principal.sites.contains(atom)
                    || m.neighbors(**atom)
                        .iter()
                        .any(|n| principal.sites.contains(&n.atom) && !parent.atoms.contains(&n.atom))
            })
            .filter_map(|atom| numbering.of(*atom))
            .collect();
        out.sort_unstable();
        out
    };
    // Los de los prefijos: átomos del progenitor con algo pesado colgando que
    // no es el grupo principal.
    let prefixes: Vec<usize> = {
        let mut out: Vec<usize> = parent
            .atoms
            .iter()
            .filter(|atom| {
                m.neighbors(**atom).iter().any(|n| {
                    !parent.atoms.contains(&n.atom)
                        && !m.atoms()[n.atom].is_hydrogen()
                        && !principal.members.contains(&n.atom)
                })
            })
            .filter_map(|atom| numbering.of(*atom))
            .collect();
        out.sort_unstable();
        out
    };
    Some((numbering.atoms.clone(), suffix, prefixes))
}

/// Los localizadores que el nombre IUPAC de cada compuesto dice, comparados
/// con los que el motor reparte. El nombre es la referencia: si se llama
/// pentan-2-ona, el carbonilo es el 2.
#[test]
fn the_locants_are_the_ones_the_name_says() {
    // (nombre, SMILES, localizadores del sufijo, localizadores de los prefijos)
    let cases: [(&str, &str, &[usize], &[usize]); 12] = [
        ("butan-2-ol", "CCC(O)C", &[2], &[]),
        ("pentan-2-ona", "CC(=O)CCC", &[2], &[]),
        ("hexan-3-ona", "CCC(=O)CCC", &[3], &[]),
        ("ácido butanoico", "CCCC(=O)O", &[1], &[]),
        ("ácido 4-hidroxibutanoico", "OCCCC(=O)O", &[1], &[4]),
        ("ácido pentanodioico", "OC(=O)CCCC(=O)O", &[1, 5], &[]),
        ("pentano-2,4-diona", "CC(=O)CC(=O)C", &[2, 4], &[]),
        ("2-metilbutano", "CCC(C)C", &[], &[2]),
        ("3-metilpentano", "CCC(C)CC", &[], &[3]),
        ("ciclohexanona", "O=C1CCCCC1", &[1], &[]),
        ("4-metilciclohexan-1-ol", "OC1CCC(C)CC1", &[1], &[4]),
        ("2-metilciclohexan-1-ol", "OC1CCCCC1C", &[1], &[2]),
    ];
    let mut b = bench();
    for (name, smiles, suffix, prefixes) in cases {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let (_, got_suffix, got_prefixes) = numbered(&graph).unwrap_or_else(|| panic!("{name}: no numeró"));
        assert_eq!(got_suffix, suffix, "{name} ({smiles}): localizadores del sufijo");
        assert_eq!(got_prefixes, prefixes, "{name} ({smiles}): localizadores de los prefijos");
    }
}

/// La numeración tampoco depende del orden de los átomos.
#[test]
fn the_locants_do_not_depend_on_the_order_of_the_atoms() {
    let cases = ["OCCCC(=O)O", "CC(=O)CC(=O)C", "OC1CCC(C)CC1", "CCC(C)CC"];
    let mut b = bench();
    for smiles in cases {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let (_, suffix, prefixes) = numbered(&graph).unwrap_or_else(|| panic!("{smiles}: no numeró"));
        let service = b.h.app.jobs.service.clone();
        let written = formats::to_smiles(&service, &graph).expect("se escribe");
        b.draw(&written);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let (_, again_suffix, again_prefixes) =
            numbered(&graph).unwrap_or_else(|| panic!("{written}: no numeró"));
        assert_eq!(suffix, again_suffix, "{smiles} escrito como {written}: sufijo");
        assert_eq!(prefixes, again_prefixes, "{smiles} escrito como {written}: prefijos");
    }
}
