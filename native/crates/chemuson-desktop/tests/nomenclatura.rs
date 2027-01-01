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
fn a_biuret_is_not_passed_off_as_a_urea() {
    // Dos núcleos de urea encadenados no son una urea con «algo» puesto: si se
    // nombra como urea, el nombre tiene que decir que lo que lleva es la otra
    // mitad. Eso es «N-carbamoylurea», que OPSIN devuelve a esta estructura.
    let service = service();
    let graph = formats::from_smiles(&service, "NC(=O)NC(N)=O").expect("se pudo leer");
    let name = naming::name(&service, &graph, &Cancel::default()).expect("el motor contestó");
    let name = name.expect("tiene nombre");
    assert_eq!((name.text.as_str(), name.omits.len()), ("N-carbamoylurea", 0));
}

/// Nombres que la versión en Python daba mal y ahora están bien.
const CORRECTED: [(&str, &str, &str); 8] = [
    // (estructura, nombre corregido, lo que daba Python)
    ("CC(=O)N", "ethanamide", "1-aminoethanamide"),
    ("C[N+](=O)[O-]", "nitromethane", "1-nitromethane"),
    ("COC", "methoxymethane", "1-methoxymethane"),
    ("CO", "methanol", "methan-1-ol"),
    ("CN", "methanamine", "methan-1-amine"),
    ("ClCCl", "dichloromethane", "1,1-dichloromethane"),
    // Un sustituyente unido por doble enlace no es un alquilo: esto nombraba
    // otra molécula, y sin avisar.
    ("C(=O)C(=C)CCCCC", "2-methylideneheptanal", "2-methylheptanal"),
    ("C=C1CCCCC1", "methylidenecyclohexane", "methylcyclohexane"),
];

#[test]
fn the_corrected_mode_says_what_the_molecule_is() {
    let service = service();
    for (smiles, name, _) in CORRECTED {
        assert_eq!(named(&service, smiles).as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn the_old_mode_still_answers_like_python() {
    let service = service();
    for (smiles, _, python) in CORRECTED {
        assert_eq!(as_python(&service, smiles).as_deref(), Some(python), "{smiles}");
    }
    // Y las ureas: Python no tenía la familia, así que o callaba o daba un
    // nombre que no describe la molécula. Ahí se queda.
    for (smiles, python) in [
        ("NC(N)=O", None),
        ("CNC(=O)N", Some("1-acylamidomethane")),
        ("O=C(Nc1ccccc1)Nc1ccccc1", None),
        ("S=C(Nc1ccccc1)Nc1ccccc1", None),
    ] {
        assert_eq!(as_python(&service, smiles).as_deref(), python, "{smiles}");
    }
}

/// La cadena principal es la que lleva el grupo que manda, no la que se
/// dibujó primero.
#[test]
fn the_main_chain_does_not_depend_on_the_drawing() {
    let service = service();
    for (ways, name) in [
        (["CCOC(C)=O", "O=C(C)OCC", "CC(=O)OCC"], "ethyl ethanoate"),
        (["CCCOC(=O)CC", "CCC(=O)OCCC", "O=C(CC)OCCC"], "propyl propanoate"),
        (["CC(=O)OC", "COC(C)=O", "O=C(C)OC"], "methyl ethanoate"),
    ] {
        for smiles in ways {
            assert_eq!(named(&service, smiles).as_deref(), Some(name), "{smiles}");
        }
    }
}

/// Familias que el motor no cubría y ahora sí, con el nombre comprobado
/// contra las reglas, no contra el propio motor.
#[test]
fn the_families_that_were_missing_have_a_name_now() {
    let service = service();
    for (smiles, name) in [
        // Un solo carbono: la cadena no tiene vecinos dentro, y el sufijo se
        // quedaba sin poner.
        ("C=O", "methanal"),
        ("C(=O)O", "methanoic acid"),
        ("NC=O", "methanamide"),
        // La «e» del alcano sólo cae ante vocal.
        ("CS", "methanethiol"),
        // En dos carbonos el motor escribe el localizador, como en
        // «ethan-1-ol»: sobra, pero no es falso.
        ("CCS", "ethane-1-thiol"),
        // Aminas secundarias y terciarias: el sufijo sólo se ponía con el
        // nitrógeno libre, así que la dimetilamina y la trietilamina se
        // quedaban sin nombre.
        ("CNC", "N-methylmethanamine"),
        ("CN(C)C", "N,N-dimethylmethanamine"),
        ("CCNCC", "N-ethylethan-1-amine"),
        ("CCN(CC)CC", "N,N-diethylethan-1-amine"),
        ("CCN(C)C", "N,N-dimethylethan-1-amine"),
        // Y los nombres retenidos que ninguna regla deduce.
        ("C1COCCN1", "morpholine"),
        ("c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "coronene"),
    ] {
        assert_eq!(named(&service, smiles).as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn an_amine_says_what_hangs_from_each_nitrogen() {
    // Con dos nitrógenos sustituidos el motor de antes callaba, porque sólo
    // sabía citar lo que cuelga del primero. Ahora los dice los dos.
    let service = service();
    let name = named(&service, "CN(C)CCN(C)C");
    assert_eq!(name.as_deref(), Some("N1,N1,N2,N2-tetramethylethane-1,2-diamine"));
    // Y la diisopropilamina, cuyas ramas no son cadenas lineales.
    assert_eq!(named(&service, "CC(C)NC(C)C").as_deref(), Some("N-(propan-2-yl)propan-2-amine"));
}

#[test]
fn what_was_already_right_stays_right() {
    // Control: la corrección de los localizadores no se come los que hacen
    // falta.
    let service = service();
    for (smiles, name) in [
        ("CCCl", "1-chloroethane"),
        ("CC(F)(F)F", "1,1,1-trifluoroethane"),
        ("CCO", "ethan-1-ol"),
        ("OCC(O)CO", "propane-1,2,3-triol"),
        ("CC(=O)OC", "methyl ethanoate"),
        ("CC(=O)N(C)C", "N,N-dimethylethanamide"),
        ("NCCN", "ethane-1,2-diamine"),
        ("c1ccc(cc1)C(=O)O", "benzoic acid"),
        ("Nc1nc(N)nc(N)n1", "1,3,5-triazine-2,4,6-triamine"),
        ("CC=C(C)C", "2-methylbut-2-ene"),
    ] {
        assert_eq!(named(&service, smiles).as_deref(), Some(name), "{smiles}");
    }
}
