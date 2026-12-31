//! Un aleno o un cumuleno declarado en el dibujo no se pierde: ni al redibujar, ni al guardar, ni
//! sin avisar al exportar a un formato que no lo recoge.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::redraw::{self, Aim};
use chemuson_chemistry::{cml, formats, worker, Format, Service};
use chemuson_document::perception;
use chemuson_document::{BondStereo, MolGraph};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Las letras de toda la molécula, por orden.
fn letters(graph: &MolGraph) -> Vec<&'static str> {
    let m = perception::structural(graph);
    let mut all: Vec<_> = perception::assign(graph, &m, 0).iter().filter_map(|one| one.letter()).collect();
    all.sort_unstable();
    all
}

/// El SMILES con una cuña en la primera punta de cada eje.
fn with_wedges(service: &Service, smiles: &str, ways: &[BondStereo]) -> MolGraph {
    let mut graph = formats::from_smiles(service, smiles).unwrap();
    let m = perception::structural(&graph);
    let layout = perception::layout(&graph, &m);
    for (chain, way) in layout.chains.iter().filter(|chain| chain.twisted()).zip(ways.iter().cycle()) {
        let tip = m.atom_id(chain.atoms[0]);
        let mut bond = graph.bonds_of(tip).find(|bond| bond.order == 1).unwrap().clone();
        redraw::set_wedge(&mut bond, Some((tip, *way)));
        graph.put_bond(bond);
    }
    graph
}

const CASES: &[&str] = &[
    "CC=C=CC",
    "CC(Cl)=C=C(Cl)C",
    "CC(Cl)=C=C=C=C(Cl)C",
    "C[C@H](O)C=C=C(C)CC",
    "CC=C=CC(O)C=C=CC",
    "OC(=O)C=C=Cc1ccccc1",
    "C1CCCC=C=CCCC1",
];

#[test]
fn no_new_drawing_changes_an_axis() {
    let service = service();
    for smiles in CASES {
        for ways in
            [[BondStereo::Up, BondStereo::Up], [BondStereo::Up, BondStereo::Down], [BondStereo::Down; 2]]
        {
            let graph = with_wedges(&service, smiles, &ways);
            let before = letters(&graph);
            assert!(
                before.iter().any(|letter| ["M", "P", "m", "p"].contains(letter)),
                "{smiles}: {before:?}"
            );
            let all = graph.atoms().map(|atom| atom.id).collect();
            for aim in [Aim::Clean, Aim::Tidy, Aim::Another] {
                let layouts = redraw::layouts(&service, &graph, &all, 40.0, aim, &Cancel::new()).unwrap();
                assert!(!layouts.is_empty(), "{smiles}: ninguna propuesta");
                for layout in layouts {
                    assert_eq!(letters(&redraw::apply(&graph, &layout)), before, "{smiles}, {}", layout.name);
                }
            }
        }
    }
}

#[test]
fn a_flat_chain_keeps_its_side() {
    let service = service();
    for smiles in ["CC=C=C=CC", "CC(Cl)=C=C=C(Cl)CC", "OC/C=C/C=C=C=CC"] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let before = letters(&graph);
        assert!(!before.is_empty(), "{smiles}");
        let all = graph.atoms().map(|atom| atom.id).collect();
        for layout in redraw::layouts(&service, &graph, &all, 40.0, Aim::Clean, &Cancel::new()).unwrap() {
            assert_eq!(letters(&redraw::apply(&graph, &layout)), before, "{smiles}, {}", layout.name);
        }
    }
}

#[test]
fn what_each_format_keeps_is_kept_and_the_rest_is_said() {
    let service = service();
    // El eje depende de un centro sin declarar: no tiene letra, y aun así se avisa de que se va.
    let graph = with_wedges(&service, "CC1CCC(=C=CC)CC1", &[BondStereo::Up]);
    assert!(letters(&graph).is_empty());
    assert_eq!(formats::export(&service, &graph, Format::Smiles).unwrap().losses.descriptors, 1);
    for smiles in CASES {
        let graph = with_wedges(&service, smiles, &[BondStereo::Up, BondStereo::Down]);
        let before = letters(&graph);
        let mol = formats::export(&service, &graph, Format::Mol).unwrap();
        assert_eq!(
            letters(&formats::from_mol(&service, &mol.text).unwrap()),
            before,
            "{smiles}\n{}",
            mol.text
        );
        assert!(mol.losses.none(), "{smiles}: {:?}", mol.losses);
        let own = cml::read(&service, &cml::write(&service, &graph)).unwrap().graph;
        assert_eq!(letters(&own), before, "{smiles}: CML propio");
        for format in [Format::Smiles, Format::Inchi] {
            let out = formats::export(&service, &graph, format).unwrap();
            assert!(out.losses.descriptors > 0, "{smiles}: se perdió el eje sin decirlo ({})", out.text);
            assert!(out.losses.warning("el formato").is_some());
        }
    }
}
