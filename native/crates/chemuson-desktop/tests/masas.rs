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

/// Los iones, los isótopos y las sales, contra números que no salen del programa: las masas de
/// los nucleidos (AME) sumadas a mano y menos los electrones que faltan (CODATA).
#[test]
fn ions_isotopes_and_salts_weigh_what_they_should() {
    const H: f64 = 1.007_825_032;
    const C: f64 = 12.0;
    const N: f64 = 14.003_074_004;
    const O: f64 = 15.994_914_620;
    const E: f64 = 0.000_548_579_909;
    let service = service();
    // SMILES, fórmula, masa de los átomos, carga, electrones.
    for (smiles, formula, atoms, charge, electrons) in [
        ("CC(=O)[O-]", "C2H3O2-", 2.0 * C + 3.0 * H + 2.0 * O, -1, 32),
        ("[NH4+]", "H4N+", N + 4.0 * H, 1, 10),
        ("[H+]", "H+", H, 1, 0),
        ("[NH3+]CC[NH3+]", "C2H10N2+2", 2.0 * C + 10.0 * H + 2.0 * N, 2, 34),
        ("[13CH4]", "CH4", 13.003_354_835 + 4.0 * H, 0, 10),
        ("[2H]O[2H]", "H2O", 2.0 * 2.014_101_778 + O, 0, 10),
        ("[NH3+]CC(=O)[O-]", "C2H5NO2", 2.0 * C + 5.0 * H + N + 2.0 * O, 0, 40),
        ("[CH3]", "CH3", C + 3.0 * H, 0, 9),
    ] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let value = formats::summary(&service, &graph, &Cancel::default()).unwrap();
        let species = elemental::Species::of_summary(&value).unwrap_or_else(|| panic!("{smiles}: {value}"));
        assert_eq!((species.formula().as_str(), species.charge), (formula, charge), "{smiles}");
        assert_eq!(species.electrons(), Some(electrons), "{smiles}");
        let (mass, missing) = species.composition.monoisotopic_weight();
        assert!(missing.is_empty() && (mass - atoms).abs() < 2e-5, "{smiles}: {mass} y es {atoms}");
        match species.ion() {
            None => assert_eq!(charge, 0, "{smiles}: es un ion"),
            Some((ion, mz)) => {
                assert!((ion - (atoms - f64::from(charge) * E)).abs() < 2e-5, "{smiles}: {ion}");
                assert!((mz - ion / f64::from(charge.abs())).abs() < 1e-9, "{smiles}: {mz}");
            }
        }
        // Todas las masas de la ficha son de la misma especie: la del motor, la del patrón y la del ion.
        let exact = value["exact_mass"].as_f64().unwrap();
        let mine = species.monoisotopic().unwrap();
        assert!((exact - mine).abs() < 1e-5, "{smiles}: el motor dice {exact} y la tabla {mine}");
        let pattern = elemental::Pattern::of_summary(&value).unwrap();
        assert_eq!((pattern.species.as_str(), pattern.mz), (formula, charge != 0), "{smiles}");
        let first = pattern.peaks[0].0 * if pattern.mz { f64::from(charge.abs()) } else { 1.0 };
        assert!((first - mine).abs() < 1e-5, "{smiles}: el patrón empieza en {first} y la masa es {mine}");
        // Lo que cuenta el documento por su lado es lo mismo.
        let drawn = elemental::Species::together(&elemental::Species::of_drawing(&graph, &value).unwrap());
        assert_eq!(drawn.formula(), formula, "{smiles}");
        assert!((drawn.composition.weight() - species.composition.weight()).abs() < 1e-9, "{smiles}");
        let theirs = value["descriptors"]["molecular_weight"].as_f64().unwrap();
        assert!((species.composition.weight() - theirs).abs() < 0.02, "{smiles}: masa molar {theirs}");
        let percent: f64 = species.composition.percentages().iter().map(|(_, p)| p).sum();
        assert!((percent - 100.0).abs() < 1e-9, "{smiles}: {percent}");
    }
}

/// Un m/z es de un ion. Dos piezas sueltas con carga no son uno: se dan masas.
#[test]
fn loose_charged_pieces_have_no_mass_to_charge() {
    let service = service();
    for (smiles, mz) in [("[NH3+]CC[NH3+].[Cl-]", false), ("[NH3+]CC[NH3+]", true), ("[Na+].[Cl-]", false)] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let value = formats::summary(&service, &graph, &Cancel::default()).unwrap();
        let pattern = elemental::Pattern::of_summary(&value).unwrap();
        assert_eq!(pattern.mz, mz, "{smiles}");
        let whole = value["exact_mass"].as_f64().unwrap() / if mz { 2.0 } else { 1.0 };
        assert!((pattern.peaks[0].0 - whole).abs() < 1e-4, "{smiles}: {pattern:?}");
    }
}

/// Un grupo R no pesa cero: no se sabe lo que pesa.
#[test]
fn an_undefined_part_has_no_mass() {
    let mut graph = MolGraph::new();
    let a = graph.put_atom(Atom::new("C", 0.0, 0.0));
    let b = graph.put_atom(Atom::new("R1", 40.0, 0.0));
    graph.put_bond(chemuson_document::Bond::new(a, b));
    let value = formats::summary(&service(), &graph, &Cancel::default()).unwrap();
    assert!(elemental::Species::of_summary(&value).is_none(), "{value}");
    assert!(elemental::Species::of_drawing(&graph, &value).is_none());
}

/// Lo que falta por decir en el dibujo se ve comparando las dos cuentas.
#[test]
fn an_undeclared_phosphorus_shows_as_two_formulas() {
    let mut graph = MolGraph::new();
    let p = graph.put_atom(Atom::new("P", 0.0, 0.0));
    let o = graph.put_atom(Atom::new("O", 40.0, 0.0));
    let c = graph.put_atom(Atom::new("C", -40.0, 0.0));
    let d = graph.put_atom(Atom::new("C", 0.0, 40.0));
    graph.put_bond(chemuson_document::Bond::new(p, d));
    graph.put_bond(chemuson_document::Bond::new(p, o).with_order(2));
    graph.put_bond(chemuson_document::Bond::new(p, c));
    let value = formats::summary(&service(), &graph, &Cancel::default()).unwrap();
    let engine = elemental::Species::of_summary(&value).unwrap();
    let drawn = elemental::Species::together(&elemental::Species::of_drawing(&graph, &value).unwrap());
    assert_eq!(drawn.formula(), "C2H6OP", "el documento no añade nada");
    assert_ne!(engine.formula(), drawn.formula(), "RDKit sí lo supone");
}

/// Un SMILES dice el elemento y sus hidrógenos: `[Ac]` no es un acetilo, y a un radical con tres electrones
/// sueltos no le falta ningún hidrógeno.
#[test]
fn a_bracketed_atom_is_what_it_says() {
    let service = service();
    for (smiles, formula) in [("[Ac]C", "CH3Ac"), ("[Ge]C", "CH3Ge"), ("[GeH]", "HGe"), ("[CH]C", "C2H4")] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let value = formats::summary(&service, &graph, &Cancel::default()).unwrap();
        assert_eq!(value["formula"], formula, "{smiles}");
        let drawn = elemental::Species::together(&elemental::Species::of_drawing(&graph, &value).unwrap());
        assert_eq!(drawn.formula(), formula, "{smiles}");
    }
}
