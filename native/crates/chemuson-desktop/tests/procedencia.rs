//! De dónde sale la E o la Z de un doble enlace. Las coordenadas que pone el programa al colocar una
//! estructura no la declaran, y lo que dibuja una persona sí.
#![cfg(feature = "rdkit")]

use std::collections::BTreeSet;

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::redraw::{self, Aim};
use chemuson_chemistry::{cml, formats, worker, Service};
use chemuson_document::perception::{self, Status};
use chemuson_document::{AtomId, Document, Fragment, MolGraph, Selection};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Las letras de los dobles enlaces, con `?` en los que nadie declara.
fn sides(graph: &MolGraph) -> String {
    let m = perception::structural(graph);
    let mut all: Vec<&str> = perception::assign(graph, &m, 0)
        .iter()
        .filter(|one| one.site.bond.is_some() && one.status != Status::NotStereogenic)
        .map(|one| one.letter().unwrap_or("?"))
        .collect();
    all.sort_unstable();
    all.concat()
}

const PORPHYRIN: &str = "C1=CC2=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=CC1=N2)N5";

fn document_of(graph: &MolGraph) -> Document {
    let mut d = Document::new();
    graph.atoms().for_each(|atom| _ = d.add_atom(atom.clone()));
    graph.bonds().for_each(|bond| _ = d.add_bond(bond.clone()));
    d
}

#[test]
fn the_coordinates_of_the_program_declare_nothing() {
    let service = service();
    for (text, want, why) in [
        (PORPHYRIN, "????", "porfirina"),
        ("C1=CC(=CC2=CC=C(N2)C=C3C=CC(=N3)C=C4C=CC1=N4)N", "????", "porfirinoide"),
        ("C1=CC=CC=CC=CC=C1", "?????", "[10]anuleno"),
        ("C1=CC=CC=CC=CC=CC=CC=CC=CC=C1", "?????????", "[18]anuleno"),
        ("C1=CC=CC=CC=C1", "????", "ciclooctatetraeno"),
        ("C1CCCCC=CCCCC1", "?", "un doble enlace de un anillo grande"),
        ("C1CCCC/C=C/CCCC1", "E", "y declarado"),
        ("C1CCCC/C=C\\CCCC1", "Z", "y del otro lado"),
        ("CC=CC=CC", "??", "una cadena"),
        ("C/C=C/C=C\\C", "EZ", "una cadena declarada"),
        ("C1=CCCCC1", "", "en un anillo de seis no hay dos formas"),
        ("c1ccc2ccccc2c1", "", "un aromático"),
        ("C1CC2CCC1C=C2", "", "un biciclo con puente"),
    ] {
        let graph = formats::from_smiles(&service, &text.replace("\\\\", "\\")).unwrap();
        assert_eq!(sides(&graph), want, "{why}");
        let again = formats::to_smiles(&service, &graph).unwrap();
        assert_eq!(sides(&formats::from_smiles(&service, &again).unwrap()), want, "{why}: {again}");
    }
}

/// Un centro de la molécula no pierde su letra porque el macrociclo no declare las suyas.
#[test]
fn the_centres_next_to_it_keep_theirs() {
    let service = service();
    // Una clorina con dos centros declarados.
    let text = "C[C@H]1[C@@H](CC)C2=NC1=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=C2)N5";
    let graph = formats::from_smiles(&service, text).unwrap();
    let m = perception::structural(&graph);
    let hands = perception::assign(&graph, &m, 0).iter().filter(|one| one.hand.is_some()).count();
    assert_eq!((hands, sides(&graph).trim_matches('?')), (2, ""));
}

#[test]
fn the_origin_goes_with_the_document() {
    let service = service();
    let graph = formats::from_smiles(&service, PORPHYRIN).unwrap();
    let own = cml::read(&service, &cml::write(&service, &graph)).unwrap().graph;
    assert_eq!(sides(&own), "????", "CML");
    let mol = formats::to_mol(&service, &graph).unwrap();
    assert!(!sides(&formats::from_mol(&service, &mol).unwrap()).contains(['E', 'Z']), "MOL");
    let d = document_of(&graph);
    let file = std::env::temp_dir().join(format!("chemuson-origen-{}.cmsn", std::process::id()));
    chemuson_document::save_file(&file, &d).unwrap();
    let again = chemuson_document::load_file(&file);
    std::fs::remove_file(&file).unwrap();
    assert_eq!(sides(again.unwrap().graph()), "????", "guardar y abrir");
    let atoms: BTreeSet<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    let mut chosen = Selection { atoms: atoms.clone(), ..Selection::default() };
    chosen.close_bonds(&graph);
    assert_eq!(sides(Fragment::capture(&d, &chosen).unwrap().document().graph()), "????", "copiar");
    // Mover los átomos, o volver a dibujar, tampoco lo declara.
    for layout in redraw::layouts(&service, &graph, &atoms, 40.0, Aim::Clean, &Cancel::new()).unwrap() {
        assert_eq!(sides(&redraw::apply(&graph, &layout)), "????", "Clean 2D");
    }
}

/// El mismo dibujo, trazado por una persona, sí dice lo que se ve: no se quitan las letras de todos los
/// macrociclos. Y el documento que no dice de dónde viene se lee como siempre.
#[test]
fn what_a_person_draws_is_still_read() {
    let service = service();
    let mut graph = formats::from_smiles(&service, PORPHYRIN).unwrap();
    for bond in graph.bonds().cloned().collect::<Vec<_>>() {
        let mut bond = bond;
        bond.ez_from_drawing = bond.order == 2;
        bond.normalize();
        assert!(bond.order != 2 || bond.ez_origin.is_none(), "declarar borra la procedencia");
        graph.put_bond(bond);
    }
    assert_eq!(sides(&graph), "ZZZZ");
    for bond in graph.bonds().cloned().collect::<Vec<_>>() {
        graph.put_bond(chemuson_document::Bond { ez_from_drawing: false, ..bond });
    }
    assert_eq!(sides(&graph), "ZZZZ", "un documento anterior");
}

/// RDKit reparte de nuevo los dobles enlaces de un anillo aromático: si el declarado cambia de sitio,
/// se dice.
#[test]
fn a_declaration_that_does_not_fit_is_told() {
    let service = service();
    let text = r"C1=C/C=C\C=C/C=C\C=C1";
    let (graph, told) = formats::from_smiles_telling(&service, text).unwrap();
    assert!(told.is_some() || sides(&graph).contains('Z'), "{} {told:?}", sides(&graph));
}
