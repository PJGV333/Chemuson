//! Proyecciones: lo que el dibujo declara y lo que no.
//!
//! Una proyección de Haworth engruesa el borde anterior del anillo para dar
//! perspectiva. Esa línea gruesa es un recurso gráfico; no dice nada de la
//! configuración de ningún carbono, y el programa no puede entenderla como
//! una cuña.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::{formats, worker, Service};
use chemuson_document::{Atom, Bond, BondStereo, BondStyle, Document, MolGraph};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Un anillo de seis como se dibuja en perspectiva: los tres enlaces de
/// delante en trazo grueso, con un sustituyente colgando de dos carbonos.
fn haworth(front: BondStyle) -> Document {
    let mut document = Document::new();
    // Las seis posiciones del hexágono tumbado de una Haworth.
    let places = [(0.0, 0.0), (40.0, -14.0), (80.0, 0.0), (80.0, 30.0), (40.0, 44.0), (0.0, 30.0)];
    let ring: Vec<i64> = places.iter().map(|(x, y)| document.add_atom(Atom::new("C", *x, *y))).collect();
    for i in 0..6 {
        let mut bond = Bond::new(ring[i], ring[(i + 1) % 6]);
        // Los de delante —los de abajo en el dibujo— van gruesos.
        if (3..=5).contains(&i) {
            bond.style = front;
            if front == BondStyle::Wedge {
                bond.stereo = BondStereo::Up;
            }
        }
        document.add_bond(bond).expect("el enlace del anillo");
    }
    for (index, dy) in [(4_usize, 40.0), (5, -40.0)] {
        let anchor = document.graph().atom(ring[index]).expect("el carbono").clone();
        let branch = document.add_atom(Atom::new("O", anchor.x, anchor.y + dy));
        document.add_bond(Bond::new(ring[index], branch)).expect("el sustituyente");
    }
    document
}

fn graph_of(document: &Document) -> MolGraph {
    document.graph().clone()
}

#[test]
fn a_thick_front_edge_is_perspective_and_not_a_wedge() {
    let service = service();
    let drawn = haworth(BondStyle::Bold);
    let smiles = formats::to_smiles(&service, &graph_of(&drawn)).expect("el SMILES");
    assert!(
        !smiles.contains('@') && !smiles.contains('/') && !smiles.contains('\\'),
        "el borde grueso se leyó como estereoquímica: {smiles}"
    );
    // Y no es que el dibujo no tenga centros posibles: con cuñas sí los
    // declara. Lo que cambia es lo que dibujó el usuario, no el anillo.
    let wedged = haworth(BondStyle::Wedge);
    let other = formats::to_smiles(&service, &graph_of(&wedged)).expect("el SMILES");
    assert!(other.contains('@'), "con cuñas debería declarar configuración: {other}");
}

#[test]
fn a_thick_front_edge_does_not_change_the_formula_or_raise_warnings() {
    // El engrosamiento es editorial: ni suma enlaces ni quita hidrógenos.
    let thin = haworth(BondStyle::Plain);
    let thick = haworth(BondStyle::Bold);
    let hydrogens = |document: &Document| -> i32 {
        document.graph().atoms().map(|atom| document.graph().implicit_hydrogens(atom.id)).sum()
    };
    assert_eq!(hydrogens(&thin), hydrogens(&thick), "el grosor cambió los hidrógenos");
    assert!(thick.graph().valence_issues().is_empty(), "el grosor levantó un aviso de valencia");
}

#[test]
fn a_projection_is_left_alone_by_clean_2d() {
    // Volver a repartir los átomos de una Haworth la destruye: Clean 2D la
    // reconoce por el borde grueso del anillo y no la toca.
    let drawn = haworth(BondStyle::Bold);
    let molecule: std::collections::BTreeSet<i64> = drawn.graph().atoms().map(|atom| atom.id).collect();
    assert!(
        chemuson_chemistry::redraw::is_projection(drawn.graph(), &molecule),
        "no se reconoció la proyección"
    );
    let plain = haworth(BondStyle::Plain);
    let molecule: std::collections::BTreeSet<i64> = plain.graph().atoms().map(|atom| atom.id).collect();
    assert!(
        !chemuson_chemistry::redraw::is_projection(plain.graph(), &molecule),
        "un anillo corriente no es una proyección"
    );
}

#[test]
fn a_fischer_projection_is_a_projection_too() {
    // La de Fischer no lleva trazo grueso: lo que la distingue es la cruz de
    // cada centro, con los dos enlaces horizontales hacia quien mira.
    // Redibujarla como una cadena en zigzag la destruiría.
    let mut document = Document::new();
    chemuson_editor::projections::fischer(&mut document, "CHO", &[true, false, true, true], "CH2OH", 40.0);
    let molecule: std::collections::BTreeSet<i64> = document.graph().atoms().map(|a| a.id).collect();
    assert!(
        chemuson_chemistry::redraw::is_projection(document.graph(), &molecule),
        "no se reconoció la proyección de Fischer"
    );

    // Y una cadena corriente no lo es, aunque tenga carbonos con cuatro
    // enlaces: ahí los sustituyentes no están en cruz.
    let mut ordinary = Document::new();
    let places = [(0.0, 0.0), (40.0, 20.0), (80.0, 0.0), (120.0, 20.0), (160.0, 0.0)];
    let chain: Vec<i64> = places.iter().map(|(x, y)| ordinary.add_atom(Atom::new("C", *x, *y))).collect();
    for pair in chain.windows(2) {
        ordinary.add_bond(Bond::new(pair[0], pair[1])).expect("el enlace");
    }
    let molecule: std::collections::BTreeSet<i64> = ordinary.graph().atoms().map(|a| a.id).collect();
    assert!(
        !chemuson_chemistry::redraw::is_projection(ordinary.graph(), &molecule),
        "una cadena corriente no es una proyección"
    );
}

#[test]
fn a_fischer_cross_declares_nothing_by_itself() {
    // ChemUSON no inventa configuraciones: una cruz de Fischer dibujada con
    // trazos lisos no lleva cuñas, así que no declara R ni S. Lo que no puede
    // pasar es que se invente una, ni que el dibujo cambie de fórmula.
    let service = service();
    let mut document = Document::new();
    chemuson_editor::projections::fischer(&mut document, "CHO", &[true, false], "CH2OH", 40.0);
    let smiles = formats::to_smiles(&service, &graph_of(&document)).expect("el SMILES");
    assert!(!smiles.contains('@'), "se inventó una configuración: {smiles}");
    assert!(document.graph().valence_issues().is_empty(), "la cruz levantó un aviso de valencia");
}
