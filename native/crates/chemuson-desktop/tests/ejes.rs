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
    for smiles in ["C/C=C=C=C/C", r"C/C(Cl)=C=C=C(\Cl)CC", r"OC/C=C/C=C=C=C\C", r"C/C=C=C=C\C"] {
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
    // El eje depende de un centro sin declarar: no tiene letra, y aun así se avisa donde se va.
    let graph = with_wedges(&service, "CC1CCC(=C=CC)CC1", &[BondStereo::Up]);
    assert!(letters(&graph).is_empty());
    assert_eq!(formats::export(&service, &graph, Format::Inchi).unwrap().losses.descriptors, 1);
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
        let text = formats::export(&service, &graph, Format::Smiles).unwrap();
        assert!(text.losses.none(), "{smiles}: {:?}", text.losses);
        assert_eq!(letters(&formats::from_smiles(&service, &text.text).unwrap()), before, "{}", text.text);
        // El InChI que escribe RDKit no lleva los ejes: se dice.
        let out = formats::export(&service, &graph, Format::Inchi).unwrap();
        assert!(out.losses.descriptors > 0, "{smiles}: se perdió el eje sin decirlo ({})", out.text);
        assert!(out.losses.warning("el formato").is_some());
    }
}

/// Las letras no salen de aquí: las del 1,3-dicloropropadieno son las de P-93.4.2, y las demás, la
/// misma molécula escrita empezando por otro sitio.
#[test]
fn a_chain_declared_in_a_smiles_is_read_as_it_says() {
    let service = service();
    for (texts, expected) in [
        (
            &[
                "ClC=[C@]=CCl",
                "C(Cl)=[C@@]=CCl",
                "ClC=[C@@]=C(Cl)[H]",
                "[H]C(Cl)=[C@@]=CCl",
                "C1=[C@@]=CCl.Cl1",
            ][..],
            "M",
        ),
        (&["ClC=[C@@]=CCl", "[CH](Cl)=[C@]=CCl"], "P"),
        (&["[2H]C=[C@]=C[2H]", "[2H]C=[C@@]=C([2H])[H]"], "M"),
        (&["C/C=C=C=C/C", r"C\C=C=C=C\C", r"C(\C)=C=C=C/C"], "E"),
        (&[r"C/C=C=C=C\C", "C(/C)=C=C=C/C"], "Z"),
    ] {
        for text in texts {
            let (graph, warning) = formats::from_smiles_telling(&service, text).unwrap();
            assert_eq!((letters(&graph), warning), (vec![expected], None), "{text}");
        }
    }
}

#[test]
fn what_nobody_declared_is_not_invented() {
    let service = service();
    // Sin declarar, con ligandos iguales en una punta, y un cumuleno que el papel dibuja plano.
    for text in ["CC=C=CC", "CC=[C@]=C(C)C", "C=[C@]=CC", "CC=C=C=CC", "C/C=C=C=CC", "CC=C=C=C=CC"] {
        let (graph, warning) = formats::from_smiles_telling(&service, text).unwrap();
        assert_eq!((letters(&graph), warning), (vec![], None), "{text}");
        let again = formats::export(&service, &graph, Format::Smiles).unwrap();
        assert!(!again.text.contains(['@', '/', '\\']), "{text} -> {}", again.text);
    }
}

/// Un doble enlace declarado que el dibujo no deja leer no se calla.
#[test]
fn a_declared_double_bond_that_cannot_be_drawn_is_told() {
    let service = service();
    for (text, told) in [
        (r"CCC1=CC(=CN2C1=NC(=C2)C)/C/3=C/C(=O)N\4C=C(C=C/C4=C\C=C3)C5CCNCC5", true),
        (r"C/C=C/C", false),
        (r"C/C=N\O", false),
    ] {
        let (_, warning) = formats::from_smiles_telling(&service, text).unwrap();
        assert_eq!(warning.is_some(), told, "{text}: {warning:?}");
    }
}

/// Un sistema de puentes que RDKit dibuja con un átomo encima de un enlace: los siete centros, los mismos.
#[test]
fn a_bridged_system_drawn_over_itself_keeps_its_centres() {
    let service = service();
    let text = "C1[C@@H]2[C@H]3C=C([C@@H]2[C@@H]4[C@@H]1[C@@H]3[C@@H](C4=O)Br)Br";
    let (graph, warning) = formats::from_smiles_telling(&service, text).unwrap();
    assert_eq!(warning, None);
    let again = formats::export(&service, &graph, Format::Inchi).unwrap();
    // La capa de RDKit para ese texto, calculada aparte.
    assert!(again.text.contains("/t3-,4-,5+,7-,8-,9+,10+/m1/s1"), "{}", again.text);
}

#[test]
fn a_declared_chain_goes_everywhere_and_back() {
    let service = service();
    for text in [
        "CC=[C@]=CC",
        "C[C@H](O)C=[C@@]=C(C)CC",
        "[2H]C=[C@]=CC",
        "CC=[C@]=CC(O)C=[C@@]=CC",
        "C/C=C/C=[C@]=C(F)Cl",
        r"C/C(Cl)=C=C=C(F)/C=C\C",
        "C1CCCC=[C@]=CCCC1",
        // El centro del anillo sólo lo es por el eje.
        "CC=[C@]=C1CC[C@H](CC1)CC",
        "CC=[C@]=CC.CC=[C@]=CC",
    ] {
        let graph = formats::from_smiles(&service, text).unwrap();
        let before = letters(&graph);
        assert!(!before.is_empty(), "{text}");
        let smiles = formats::export(&service, &graph, Format::Smiles).unwrap();
        assert!(smiles.losses.none(), "{text}: {:?}", smiles.losses);
        assert_eq!(
            letters(&formats::from_smiles(&service, &smiles.text).unwrap()),
            before,
            "{}",
            smiles.text
        );
        let summary = formats::summary(&service, &graph, &Cancel::new()).unwrap();
        assert_eq!(summary["smiles"], smiles.text.as_str(), "el panel dice lo mismo que el archivo");
        let mol = formats::to_mol(&service, &graph).unwrap();
        assert_eq!(letters(&formats::from_mol(&service, &mol).unwrap()), before, "{text}\n{mol}");
        let own = cml::read(&service, &cml::write(&service, &graph)).unwrap().graph;
        assert_eq!(letters(&own), before, "{text}: CML");
        // Girar no cambia nada; en el espejo, los ejes y los centros sí y los dobles enlaces no.
        let moved = |place: fn(f64, f64) -> (f64, f64)| {
            let mut out = graph.clone();
            for atom in graph.atoms() {
                let (x, y) = place(atom.x, atom.y);
                out.put_atom(chemuson_document::Atom { x, y, ..atom.clone() });
            }
            letters(&out)
        };
        assert_eq!(moved(|x, y| (0.6 * x - 0.8 * y + 9.0, 0.8 * x + 0.6 * y)), before, "{text}: girada");
        let mut mirror: Vec<&str> = before
            .iter()
            .map(|letter| match *letter {
                "M" => "P",
                "P" => "M",
                "R" => "S",
                "S" => "R",
                same => same,
            })
            .collect();
        mirror.sort_unstable();
        assert_eq!(moved(|x, y| (-x, y)), mirror, "{text}: en el espejo");
    }
}

/// RDKit no lee la configuración de un aleno en un InChI. Que no se calle.
#[test]
fn an_inchi_that_says_more_than_is_read_is_told() {
    let service = service();
    let (_, told) =
        formats::from_inchi_telling(&service, "InChI=1S/C5H8/c1-3-5-4-2/h3-4H,1-2H3/t5-/m0/s1").unwrap();
    assert!(told.is_some());
    for whole in [
        "InChI=1S/C5H8/c1-3-5-4-2/h3-4H,1-2H3",
        "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
    ] {
        assert_eq!(formats::from_inchi_telling(&service, whole).unwrap().1, None, "{whole}");
    }
}
