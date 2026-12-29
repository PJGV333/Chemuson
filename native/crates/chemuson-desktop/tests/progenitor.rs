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
    let winner = choice.winner?;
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

/// **Esto está mal y se sabe.** En el ácido 3-cianopropanoico el progenitor es
/// propanoico: tres carbonos, porque el nitrilo se cita como prefijo «ciano-»
/// y ese prefijo se lleva su carbono fuera del esqueleto. El motor cuenta
/// cuatro, porque no sabe todavía qué prefijos arrastran carbono.
///
/// La prueba fija el error a propósito, para que salte cuando se arregle. Está
/// en `docs/cpe/AUDIT_QUEUE.md`.
#[test]
fn a_cyano_carbon_is_still_counted_in_the_chain_and_it_should_not_be() {
    let mut b = bench();
    b.draw("N#CCCC(=O)O");
    let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
    let got = pick(&graph).expect("elige cadena");
    assert_eq!(got.class, cpe::priorities::class_of(cpe::groups::Kind::CarboxylicAcid), "manda el ácido");
    assert_eq!(
        got.carbons, 4,
        "si esto ya son 3, el motor aprendió qué prefijos arrastran carbono: quítese la prueba"
    );
}

/// Con anillos, el motor no contesta. Vale más no contestar que contestar de
/// más: la antigüedad de un anillo frente a una cadena es otra regla.
#[test]
fn with_rings_the_engine_says_it_does_not_know() {
    let mut b = bench();
    for smiles in ["c1ccccc1", "C1CCCCC1C(=O)O", "c1ccccc1CCO"] {
        b.draw(smiles);
        let graph = b.h.app.tab().expect("una hoja").editor.document.graph().clone();
        let m = perception::structural(&graph);
        assert_eq!(cpe::priorities::principal_chain(&m), None, "{smiles}");
    }
}
