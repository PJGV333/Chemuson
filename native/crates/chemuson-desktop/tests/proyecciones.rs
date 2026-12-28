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

/// Las plantillas de proyección y la identidad química de lo que insertan.
/// La referencia está escrita aquí: un retoque gráfico que la cambie tiene que
/// notarse. Ninguna lleva capa estereoquímica, y es correcto: el dibujo dice
/// la cara de cada grupo por su posición, no con cuñas.
const TEMPLATES: [(&str, &str); 9] = [
    ("α-D-glucosa", "WQZGKKKJIJFFOK-UHFFFAOYSA-N"),
    ("β-D-glucosa", "WQZGKKKJIJFFOK-UHFFFAOYSA-N"),
    ("β-D-ribosa", "HMFHBZSHGGEWLO-UHFFFAOYSA-N"),
    ("Fischer de la glucosa", "GZCGUPFRVQAUEE-UHFFFAOYSA-N"),
    ("silla", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("bote", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("caballete alternado", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("caballete eclipsado", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("caballete del butano", "IJDNQMDRQITEOD-UHFFFAOYSA-N"),
];

fn template(index: usize) -> Document {
    let mut d = Document::new();
    match index {
        0 => chemuson_editor::projections::glucose(&mut d, false, 40.0),
        1 => chemuson_editor::projections::glucose(&mut d, true, 40.0),
        2 => chemuson_editor::projections::ribose(&mut d, 40.0),
        3 => chemuson_editor::projections::fischer(&mut d, "CHO", &[true, false, true, true], "CH2OH", 40.0),
        4 => chemuson_editor::projections::chair(&mut d, false, 40.0),
        5 => chemuson_editor::projections::boat(&mut d, 40.0),
        6 => chemuson_editor::projections::sawhorse(&mut d, &["H"; 3], &["H"; 3], true, 40.0),
        7 => chemuson_editor::projections::sawhorse(&mut d, &["H"; 3], &["H"; 3], false, 40.0),
        _ => {
            chemuson_editor::projections::sawhorse(&mut d, &["CH3", "H", "H"], &["CH3", "H", "H"], true, 40.0)
        }
    }
    d
}

#[test]
fn the_projection_templates_keep_their_chemistry() {
    let service = service();
    for (index, (name, key)) in TEMPLATES.iter().enumerate() {
        let document = template(index);
        let (_, got) = formats::to_inchi(&service, &graph_of(&document)).expect("el InChI");
        assert_eq!(&got, key, "{name} cambió de identidad química");
        assert!(document.graph().valence_issues().is_empty(), "{name} levanta un aviso de valencia");
    }
}

#[test]
fn the_sugar_templates_are_drawn_to_scale() {
    // Longitudes parejas y sustituyentes verticales: en una Haworth la
    // vertical es lo que dice de qué cara está cada grupo, así que no puede
    // inclinarse para hacer sitio.
    for index in [0usize, 1, 2] {
        let document = template(index);
        let graph = document.graph();
        let name = TEMPLATES[index].0;
        let rings = graph.ring_bonds();
        for bond in graph.bonds() {
            let (a, b) = (graph.atom(bond.a1_id).expect("a"), graph.atom(bond.a2_id).expect("b"));
            let length = (a.x - b.x).hypot(a.y - b.y);
            if rings.contains(&bond.id) {
                // En perspectiva los lados no son iguales a propósito: el del
                // frente se ve más largo que los oblicuos y que el del fondo.
                // Lo que no puede haber es un lado fuera de escala.
                assert!((26.0..=62.0).contains(&length), "{name}: lado del anillo de {length:.1}");
            } else {
                // Arriba o abajo se lee sin dudar: la vertical manda. Un
                // sustituyente puede separarse un poco para no pisar al
                // vecino, pero no hasta parecer que sale de lado.
                let (across, along) = ((a.x - b.x).abs(), (a.y - b.y).abs());
                assert!(along > across * 1.8, "{name}: sustituyente torcido {across:.1} por {along:.1}");
                assert!(length > 15.0, "{name}: sustituyente de {length:.1}");
            }
        }
        // El anillo es simétrico respecto de su eje vertical: si no lo fuera,
        // la perspectiva estaría torcida.
        let ring_atoms: Vec<_> = graph
            .atoms()
            .filter(|atom| graph.bonds_of(atom.id).filter(|b| rings.contains(&b.id)).count() == 2)
            .collect();
        let axis = ring_atoms.iter().map(|a| a.x).sum::<f64>() / ring_atoms.len() as f64;
        for atom in &ring_atoms {
            let mirrored = ring_atoms
                .iter()
                .any(|other| (other.x - (2.0 * axis - atom.x)).abs() < 0.5 && (other.y - atom.y).abs() < 0.5);
            assert!(mirrored, "{name}: el anillo no es simétrico en {},{}", atom.x, atom.y);
        }

        // Y los rótulos no se pisan.
        let labelled: Vec<_> = graph.atoms().filter(|atom| atom.element != "C").collect();
        for (i, one) in labelled.iter().enumerate() {
            for other in labelled.iter().skip(i + 1) {
                let apart = (one.x - other.x).hypot(one.y - other.y);
                assert!(apart > 15.0, "{name}: {} y {} a {apart:.1}", one.element, other.element);
            }
        }
    }
}

#[test]
fn a_sawhorse_shows_its_six_substituents() {
    // Ninguno puede caer encima del enlace central ni encima de otro: un
    // caballete sirve justamente para ver los seis a la vez.
    for index in [6usize, 7, 8] {
        let document = template(index);
        let graph = document.graph();
        let name = TEMPLATES[index].0;
        let ends: Vec<_> = graph.atoms().filter(|a| graph.bonds_of(a.id).count() == 1).collect();
        assert_eq!(ends.len(), 6, "{name}: no hay seis sustituyentes");
        for (i, one) in ends.iter().enumerate() {
            for other in ends.iter().skip(i + 1) {
                let apart = (one.x - other.x).hypot(one.y - other.y);
                assert!(apart > 20.0, "{name}: dos sustituyentes a {apart:.1}");
            }
        }
        // Y el enlace central se ve: ningún sustituyente lo tapa.
        let middle: Vec<_> = graph.atoms().filter(|a| graph.bonds_of(a.id).count() == 4).collect();
        assert_eq!(middle.len(), 2, "{name}: el eje no son dos carbonos");
        let (a, b) = (middle[0], middle[1]);
        let axis = ((b.x - a.x), (b.y - a.y));
        let span = axis.0.hypot(axis.1);
        for end in &ends {
            let from = if graph.bonds_of(a.id).any(|x| x.other(a.id) == end.id) { a } else { b };
            let arm = (end.x - from.x, end.y - from.y);
            let sign = if std::ptr::eq(from, a) { 1.0 } else { -1.0 };
            let along = (arm.0 * axis.0 + arm.1 * axis.1) * sign / span;
            let across = (arm.0 * axis.1 - arm.1 * axis.0).abs() / span;
            assert!(along < 0.0 || across > 10.0, "{name}: un sustituyente tapa el eje");
        }
    }
}
