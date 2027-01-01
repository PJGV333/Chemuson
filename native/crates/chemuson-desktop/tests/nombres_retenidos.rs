//! Los nombres que la IUPAC conserva y que ninguna regla deduce.
//!
//! El catálogo va por clave InChI, que es la identidad de la molécula, no por
//! posiciones ni por orden de dibujo. Esta prueba vuelve a calcular cada
//! clave desde su estructura: una clave copiada a mano que no corresponda
//! hace fallar la prueba, y dos nombres distintos con la misma clave —que es
//! lo que pasa si alguien escribe mal un SMILES— también.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::{formats, naming, worker, Service};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Estructura y nombre de cada entrada del catálogo.
const CASES: [(&str, &str); 23] = [
    ("c1ccc2cc3ccccc3cc2c1", "anthracene"),
    ("c1ccc2c(c1)ccc1ccccc12", "phenanthrene"),
    ("c1cc2ccc3cccc4ccc(c1)c2c34", "pyrene"),
    ("c1ccc2c(c1)ccc1cc3ccccc3cc12", "chrysene"),
    ("c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "coronene"),
    ("C1c2ccccc2-c2ccccc21", "9H-fluorene"),
    ("c1ccc(-c2ccccc2)cc1", "1,1'-biphenyl"),
    ("c1cnc2ccccc2c1", "quinoline"),
    ("c1ccc2cnccc2c1", "isoquinoline"),
    ("c1ccc2[nH]ccc2c1", "1H-indole"),
    ("c1ccc2[nH]c3ccccc3c2c1", "9H-carbazole"),
    ("c1ncc2nc[nH]c2n1", "9H-purine"),
    ("c1cnncc1", "pyridazine"),
    ("c1cnccn1", "pyrazine"),
    ("C1CCOC1", "oxolane"),
    ("C1CCOCC1", "oxane"),
    ("C1CCNC1", "pyrrolidine"),
    ("C1CCNCC1", "piperidine"),
    ("C1COCCO1", "1,4-dioxane"),
    ("C1COCCN1", "morpholine"),
    ("C1CSCC1", "thiolane"),
    ("C1CCSCC1", "thiane"),
    ("NC(N)=O", "urea"),
];

#[test]
fn every_retained_name_belongs_to_its_structure() {
    let service = service();
    let mut seen: Vec<(String, &str)> = Vec::new();
    for (smiles, name) in CASES {
        let graph = formats::from_smiles(&service, smiles).expect("se pudo leer");
        let (_, key) = formats::to_inchi(&service, &graph).expect("la clave");
        if let Some((other, before)) = seen.iter().find(|(seen, _)| *seen == key) {
            panic!("{name} y {before} tienen la misma clave {other}: uno de los dos SMILES está mal");
        }
        seen.push((key.clone(), name));
        let cancel = chemuson_chemistry::client::Cancel::default();
        let got = naming::name(&service, &graph, &cancel).expect("el motor contestó");
        assert_eq!(
            got.map(|n| n.text).as_deref(),
            Some(name),
            "{smiles}: el catálogo no reconoce su propia estructura (clave {key})"
        );
    }
}

#[test]
fn a_retained_name_does_not_shadow_a_systematic_one() {
    // El catálogo sólo se consulta cuando el motor no sabe. Donde hay nombre
    // sistemático correcto, se prefiere el sistemático.
    let service = service();
    let cancel = chemuson_chemistry::client::Cancel::default();
    for (smiles, name) in [
        ("c1ccccc1", "benzene"),
        ("c1ccc2ccccc2c1", "naphthalene"),
        ("Nc1nc(N)nc(N)n1", "1,3,5-triazine-2,4,6-triamine"),
        ("c1ccncc1", "pyridine"),
        ("Cc1ccccc1", "toluene"),
        ("Cc1ccccc1Cl", "1-chloro-2-methylbenzene"),
    ] {
        let graph = formats::from_smiles(&service, smiles).expect("se pudo leer");
        let got = naming::name(&service, &graph, &cancel).expect("el motor contestó");
        assert_eq!(got.map(|n| n.text).as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn the_owners_coronene_has_a_name() {
    // Lo que el propietario dibujó al empezar esta campaña.
    let service = service();
    let cancel = chemuson_chemistry::client::Cancel::default();
    let graph = formats::from_smiles(&service, "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61").expect("leído");
    let name = naming::name(&service, &graph, &cancel).expect("el motor contestó").expect("tiene nombre");
    assert_eq!(name.text, "coronene");
    assert!(name.omits.is_empty(), "el nombre del coroneno no omite nada: {:?}", name.omits);
}
