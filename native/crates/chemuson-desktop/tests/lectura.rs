//! Leer una estructura no puede inventarse una configuración, perderla ni perder átomos.
//!
//! Los casos los encontró una muestra al azar de PubChem; aquí están reducidos a lo que falla.

use chemuson_chemistry::{formats, worker, Service};
use chemuson_document::{perception, BondStereo, MolGraph};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Las letras que el motor propio ve en el dibujo.
fn letters(graph: &MolGraph) -> String {
    let m = perception::structural(graph);
    let mut all: Vec<_> = perception::assign(graph, &m, 0).iter().filter_map(|one| one.letter()).collect();
    all.sort_unstable();
    all.concat()
}

#[test]
fn reading_neither_invents_nor_loses_a_configuration() {
    let service = service();
    for (smiles, want, why) in [
        ("CC=CC", "", "un doble enlace sin declarar"),
        ("CC=NC", "", "una imina sin declarar"),
        ("C/C=C/C", "E", "declarado"),
        ("CCC(C)(O)C(F)(C)Cl", "", "dos cuaternarios vecinos, que se dibujan en cruz"),
        ("CC1CC2C1(C3(C2CC3C)C)C", "", "ciclobutanos fusionados, en cuadrícula"),
        ("CCC[Sn](CCC)(CCC)C(CC)(O)F", "", "un estaño en cruz"),
        ("[2H]C([2H])([2H])C(CCC)(CO)CN", "", "un CD3 también sale en cruz"),
        ("[2H]C(C)(N)C([2H])([2H])O", "", "un deuterio dibujado no hace una Fischer"),
        ("C1C[C@@H]([C@@H](C1)/C=C/C)O", "ERS", "la cuña ocupa el enlace de al lado del doble"),
        ("C1C[C@@H]([C@@H](C1)/C=C\\C)O", "RSZ", "y con Z"),
        ("C1C[C@@H]([C@@H](C1)C=CC)O", "RS", "sin declarar sigue sin declarar"),
        ("C/C=C\\[C@@H]1C[C@H](Cl)C[C@@H](/C=C/C)C1", "ERSSZ", "un centro que depende de la Z y la E"),
    ] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let seen = letters(&graph);
        // Las letras de los centros cambian con lo de al lado: se comparan las que importan.
        let only = |text: &str| -> String { text.chars().filter(|c| "EZ".contains(*c)).collect() };
        assert_eq!(only(&seen), only(want), "{smiles}: {why} ({seen})");
        assert_eq!(seen.len(), want.len(), "{smiles}: {why} ({seen})");
        let out = formats::to_smiles(&service, &graph).unwrap();
        assert_eq!(out.contains('@'), want.contains(['R', 'S']), "{smiles}: {why}: {out}");
        assert_eq!(out.contains(['/', '\\']), want.contains(['E', 'Z']), "{smiles}: {why}: {out}");
    }
}

/// RDKit dibuja a veces dos átomos en el mismo punto, y dos átomos en el mismo punto se entienden
/// como uno. Este péptido perdía un CH₄.
#[test]
fn a_crowded_drawing_keeps_every_atom() {
    let service = service();
    let smiles = "CCC(C)C(C(=O)NC(CC1=CNC=N1)C(=O)N2CCCC2C(=O)NC(CCCCN)C(=O)O)NC(=O)CNC(=O)C(CCC(=O)N)NC(=O)\
                  C(CC(C)C)NC(=O)C(C(C)O)NC(=O)C(CCC(=O)N)NC(=O)C(CC(C)C)NC(=O)C(CS)NC(=O)C(CCC(=O)N)NC(=O)\
                  C(CS)NC(=O)C(CCCNC(=N)N)NC(=O)C(CC(C)C)NC(=O)C(CCC(=O)O)N";
    let graph = formats::from_smiles(&service, smiles).unwrap();
    let merged = chemuson_chemistry::prepare::merge_overlapping(&graph);
    assert_eq!(merged.atoms().len(), graph.atoms().len());
}

/// Un símbolo de elemento escrito como tal no es la abreviatura de un grupo.
#[test]
fn copernicium_is_not_a_cyano_group() {
    let service = service();
    let graph = formats::from_smiles(&service, "C[Cn]").unwrap();
    assert!(formats::to_smiles(&service, &graph).unwrap().contains("[Cn]"));
    let graph = formats::from_smiles(&service, "CC#N").unwrap();
    assert!(formats::to_smiles(&service, &graph).unwrap().contains("C#N"));
}

/// La línea ondulada de un centro dice que no se sabe, haya o no otra cuña.
#[test]
fn a_wavy_line_declares_that_it_is_not_known() {
    let service = service();
    let mut graph = formats::from_smiles(&service, "C[C@H](F)Cl").unwrap();
    assert_eq!(letters(&graph).len(), 1);
    let mut bond = graph.bonds().find(|bond| bond.stereo != BondStereo::None).unwrap().clone();
    (bond.style, bond.stereo) = (chemuson_document::BondStyle::Wavy, BondStereo::Either);
    graph.put_bond(bond);
    assert_eq!(letters(&graph), "");
}

/// Un SMILES pasa a dibujo y vuelve: la molécula tiene que ser la misma. Las claves son de RDKit, leyendo
/// el SMILES sin pasar por ningún dibujo.
#[test]
fn a_smiles_survives_the_drawing() {
    let service = service();
    for (smiles, key) in [
        // Un centro con los tres enlaces en media vuelta.
        (
            r"O=C(OC)[C@]1(CO)[C@@H]2Cc3c([nH]c4c3ccc(OC)c4)[C@@H]3C[C@H]1/C(=C\C)C[N+]23C",
            "SPASEIHQPSFZGV-CPHIZOKGSA-N",
        ),
        // Un polieno: la dirección de un enlace sirve a dos dobles.
        (r"C1CCCC(c2ccc(S\C(=C/C(=C\C)/C=C\C=C/C)C)cc2)C1", "UUOLDJPHVNRHGF-WKGLTRHBSA-N"),
        // Un hexasacárido que se dibujaba con tres O en el mismo punto.
        (
            r"C1(OC2C(C(=O)O)OC(OC3C(OC4C(C(=O)O)OC(O)C(O)C4O)OC(C)C(OC4C(O)C(O)C(O)C(CO)O4)C3O)C(O)C2O)OC(C)C(O)C(O)C1OC1OC(C(O)=O)C(OC2OC(C)C(O)C(O)C2O)C(O)C1O",
            "FLRBPSZYYKHSOV-UHFFFAOYSA-N",
        ),
        // Tan enredada que no se pueden calcular sus letras.
        (
            r"CC1=CC=C(C=C1)C2(C3=C(C(=C4C(=C3)C=C(S4)C=C5C(=C(C#N)C#N)C6=CC=CC=C6C5=O)F)C7=C2C8=C(S7)C9=C(S8)C1=C(C9(C2=CC=C(C=C2)C)C2=CC=C(C=C2)C)C=C2C=C(SC2=C1F)C=C1C(=C(C#N)C#N)C2=CC=CC=C2C1=O)C1=CC=C(C=C1)C",
            "WVDYHWIKLBXHOP-UHFFFAOYSA-N",
        ),
    ] {
        let graph = formats::from_smiles(&service, smiles).expect("se importa");
        assert_eq!(formats::to_inchi(&service, &graph).expect("InChI").1, key, "{smiles}");
        let back = formats::to_smiles(&service, &graph).expect("SMILES");
        let again = formats::from_smiles(&service, &back).expect("se vuelve a importar");
        assert_eq!(formats::to_inchi(&service, &again).expect("InChI").1, key, "{back}");
    }
}
