//! La tabla de masas monoisotópicas de `elemental.rs` no se escribió a mano:
//! sale de preguntarle a RDKit átomo por átomo. Esta prueba vuelve a
//! preguntárselo para que la tabla no se quede atrás ni se corrompa.
#![cfg(feature = "rdkit")]
use chemuson_chemistry::{client::Cancel, elemental, formats, prepare, worker, Service};
use chemuson_document::{elements, Atom, MolGraph};
use std::time::Duration;

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// La masa que RDKit da a un átomo suelto, quitándole los hidrógenos que le
/// añade para completarle la valencia.
fn alone(service: &Service, element: &str) -> Option<f64> {
    let mut graph = MolGraph::new();
    graph.put_atom(Atom::new(element, 0.0, 0.0));
    // Sin pasar por la expansión de abreviaturas, que leería «Ac» como acetilo.
    let request = prepare::payload(&graph, "graph_summary");
    let value = service.request_with(&request, Duration::from_secs(10), &Cancel::default(), |_| {}).ok()?;
    let formula = value["formula"].as_str()?;
    let composition = elemental::parse(formula).ok()?;
    let hydrogens = composition.iter().find(|(e, _)| *e == "H").map_or(0.0, |(_, n)| n);
    let mass = value["exact_mass"].as_f64()?;
    if element == "H" {
        return Some(mass / hydrogens.max(1.0));
    }
    if !composition.iter().any(|(e, _)| e == element) {
        return None;
    }
    Some(mass - hydrogens * 1.007_825_032)
}

#[test]
fn the_table_of_exact_masses_is_the_one_rdkit_uses() {
    let service = service();
    let mut checked = 0;
    for element in elements::SYMBOLS {
        let Some(table) = elemental::monoisotopic(element) else { continue };
        let Some(asked) = alone(&service, element) else {
            panic!("de {element} hay masa en la tabla pero RDKit no la da");
        };
        assert!((table - asked).abs() < 5e-6, "{element}: la tabla dice {table} y RDKit {asked}");
        checked += 1;
    }
    assert!(checked >= 100, "sólo se comprobaron {checked} elementos");
}

#[test]
fn a_formula_weighs_the_same_as_the_molecule_drawn() {
    let service = service();
    // La masa de una fórmula escrita a mano tiene que salir igual que la que
    // RDKit calcula sobre la estructura; si no, el diálogo mentiría.
    for (smiles, formula) in [
        ("OCC1OC(O)C(O)C(O)C1O", "C6H12O6"),
        ("c1ccccc1", "C6H6"),
        ("ClC(Cl)Cl", "CHCl3"),
        ("O=S(=O)(O)O", "H2SO4"),
        ("[Fe](Cl)(Cl)Cl", "FeCl3"),
    ] {
        let graph = formats::from_smiles(&service, smiles).expect("lee el SMILES");
        let value = formats::summary(&service, &graph, &Cancel::default()).expect("resume");
        let composition = elemental::parse(formula).expect("lee la fórmula");
        let (mine, missing) = composition.monoisotopic_weight();
        assert!(missing.is_empty(), "{formula}: falta la masa de {missing:?}");
        let theirs = value["exact_mass"].as_f64().expect("masa exacta");
        assert!((mine - theirs).abs() < 1e-3, "{formula}: {mine} frente a {theirs}");
    }
}

#[test]
fn the_monoisotopic_mass_is_not_the_molar_mass() {
    // Dos números distintos que la gente confunde: el análisis elemental usa
    // la masa molar y el espectro de masas la del isótopo más abundante.
    let caffeine = elemental::parse("C8H10N4O2").expect("lee la fórmula");
    let (exact, missing) = caffeine.monoisotopic_weight();
    assert!(missing.is_empty());
    assert!((caffeine.weight() - 194.19).abs() < 0.01, "{}", caffeine.weight());
    assert!((exact - 194.080376).abs() < 1e-4, "{exact}");
}
