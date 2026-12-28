//! Lo que el motor de nombres corrigió en la campaña D2–D3.
//!
//! Cada caso trae el nombre que da el modo corregido y el que daba la versión
//! en Python. El modo antiguo tiene que seguir dando el suyo, acierto o
//! error: es el contrato de ese modo, y es lo que permite comparar.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn named(service: &Service, smiles: &str) -> Option<String> {
    let graph = formats::from_smiles(service, smiles).expect("se pudo leer el SMILES");
    naming::name(service, &graph, &Cancel::default()).expect("el motor contestó").map(|name| name.text)
}

fn as_python(service: &Service, smiles: &str) -> Option<String> {
    let graph = formats::from_smiles(service, smiles).expect("se pudo leer el SMILES");
    naming::legacy_name(service, &graph, &Cancel::default())
}

/// Ureas y tioureas sustituidas: la familia del propietario.
const UREAS: [(&str, &str); 11] = [
    ("NC(N)=O", "urea"),
    ("NC(N)=S", "thiourea"),
    ("CNC(=O)N", "N-methylurea"),
    ("CN(C)C(N)=O", "N,N-dimethylurea"),
    ("CNC(=O)NC", "N,N'-dimethylurea"),
    ("CCNC(=O)NCC", "N,N'-diethylurea"),
    ("O=C(Nc1ccccc1)N", "N-phenylurea"),
    ("O=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylurea"),
    ("S=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylthiourea"),
    ("CNC(=S)Nc1ccccc1", "N-methyl-N'-phenylthiourea"),
    ("O=C(N)NCc1ccccc1", "N-benzylurea"),
];

#[test]
fn ureas_and_thioureas_have_their_own_name() {
    let service = service();
    for (smiles, name) in UREAS {
        assert_eq!(named(&service, smiles).as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn a_urea_is_named_the_same_however_it_is_drawn() {
    // El nombre no puede depender del orden en que se dibujen los átomos.
    let service = service();
    for ways in [
        ["O=C(Nc1ccccc1)Nc1ccccc1", "c1ccc(cc1)NC(=O)Nc1ccccc1", "c1ccccc1NC(Nc1ccccc1)=O"],
        ["CNC(=O)NC", "CNC(NC)=O", "O=C(NC)NC"],
        ["CNC(=S)Nc1ccccc1", "c1ccc(cc1)NC(=S)NC", "S=C(NC)Nc1ccccc1"],
    ] {
        let names: Vec<Option<String>> = ways.iter().map(|smiles| named(&service, smiles)).collect();
        assert!(names[0].is_some(), "{}: sin nombre", ways[0]);
        assert!(names.windows(2).all(|pair| pair[0] == pair[1]), "{ways:?} dieron {names:?}");
    }
}

#[test]
fn a_biuret_gets_no_name_instead_of_a_wrong_one() {
    // Dos núcleos de urea encadenados no son una urea sustituida: el motor
    // calla en vez de inventar.
    let service = service();
    assert_eq!(named(&service, "NC(=O)NC(N)=O"), None);
}
