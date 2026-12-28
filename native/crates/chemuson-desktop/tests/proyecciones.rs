//! Proyecciones: lo que el dibujo declara y lo que no.
//!
//! Una proyección de Haworth engruesa el borde anterior del anillo para dar
//! perspectiva, y los sustituyentes salen rectos hacia arriba o hacia abajo
//! de ese plano. Ese par de cosas **es** la declaración: el convenio dice de
//! qué cara está cada grupo, igual que una cuña lo dice en un dibujo plano.
//! El borde grueso por sí solo no es una cuña —no declara nada del carbono
//! que toca—, pero el conjunto del dibujo sí dice la configuración, y el
//! programa la lee (`chemuson_chemistry::projection`).
//!
//! Hasta la campaña D10 no la leía, y entonces la α-D-glucosa y la
//! β-D-glucosa eran para el motor la misma molécula: glucosa sin
//! estereoquímica. Eso era una pérdida de información química, no una
//! cautela.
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
fn a_thick_front_edge_is_perspective_read_as_perspective() {
    let service = service();
    // El anillo en perspectiva con un OH arriba y otro abajo dice que están
    // en caras opuestas: trans. Eso se lee.
    let drawn = haworth(BondStyle::Bold);
    let smiles = formats::to_smiles(&service, &graph_of(&drawn)).expect("el SMILES");
    assert!(smiles.contains('@'), "la perspectiva no se leyó: {smiles}");
    // Y sin el borde grueso no hay perspectiva que leer: un hexágono liso
    // con dos sustituyentes verticales es un dibujo plano sin declarar.
    let plain = haworth(BondStyle::Plain);
    let flat = formats::to_smiles(&service, &graph_of(&plain)).expect("el SMILES");
    assert!(!flat.contains('@'), "un anillo liso no declara nada: {flat}");
    // Con cuñas también declara, por el otro camino.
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
fn a_lone_cross_declares_nothing_but_a_fischer_chain_does() {
    // Cuatro enlaces en ángulo recto salen en cualquier dibujo hecho a
    // escuadra: una cruz suelta no es una proyección y no declara nada.
    let service = service();
    let mut lone = Document::new();
    let center = lone.add_atom(Atom::new("C", 0.0, 0.0));
    for (dx, dy, label) in [(0.0, -40.0, "CH3"), (0.0, 40.0, "CH3"), (-40.0, 0.0, "O"), (40.0, 0.0, "N")] {
        let arm = lone.add_atom(Atom::new(label, dx, dy));
        lone.add_bond(Bond::new(center, arm)).expect("el brazo");
    }
    let alone = formats::to_smiles(&service, &graph_of(&lone)).expect("el SMILES");
    assert!(!alone.contains('@'), "una cruz suelta se inventó una configuración: {alone}");

    // La cadena de cruces sí es una proyección de Fischer, y ahí los brazos
    // horizontales apuntan hacia quien mira: eso declara la configuración.
    let mut document = Document::new();
    chemuson_editor::projections::fischer(&mut document, "CHO", &[true, false], "CH2OH", 40.0);
    let smiles = formats::to_smiles(&service, &graph_of(&document)).expect("el SMILES");
    assert!(smiles.contains('@'), "la cruz de Fischer no se leyó: {smiles}");
    assert!(document.graph().valence_issues().is_empty(), "la cruz levantó un aviso de valencia");
}

/// Las plantillas de proyección y la identidad química de lo que insertan.
/// La referencia está escrita aquí: un retoque gráfico que la cambie tiene que
/// notarse.
///
/// Las de Haworth y la de Fischer llevan su capa estereoquímica, y las claves
/// son las de la molécula de verdad —comprobadas contra el SMILES de cada
/// azúcar y contra sus descriptores de libro—: α-D-glucopiranosa
/// (2S,3R,4S,5S,6R), β-D-glucopiranosa (2R,3R,4S,5S,6R), β-D-ribofuranosa
/// (2R,3R,4S,5R) y D-glucosa abierta (2R,3S,4R,5R). La silla, el bote y el
/// caballete no: son conformaciones, y de esas el dibujo no declara
/// configuración.
const TEMPLATES: [(&str, &str); 9] = [
    ("α-D-glucosa", "WQZGKKKJIJFFOK-DVKNGEFBSA-N"),
    ("β-D-glucosa", "WQZGKKKJIJFFOK-VFUOTHLCSA-N"),
    ("β-D-ribosa", "HMFHBZSHGGEWLO-TXICZTDVSA-N"),
    ("Fischer de la glucosa", "GZCGUPFRVQAUEE-SLPGGIOYSA-N"),
    ("silla", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("bote", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("caballete alternado", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("caballete eclipsado", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("caballete del butano", "IJDNQMDRQITEOD-UHFFFAOYSA-N"),
];

/// Las cuatro plantillas que declaran configuración: las tres de Haworth y
/// la de Fischer. Las demás son conformaciones.
fn projections() -> impl Iterator<Item = (&'static str, &'static str)> {
    TEMPLATES.iter().take(4).map(|(name, key)| (*name, *key))
}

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

/// Los descriptores que lee el motor en cada azúcar, uno a uno, contra los
/// del libro. Es la comprobación independiente: no se compara con otra
/// versión de ChemUSON, sino con la configuración que la química asigna a
/// cada carbono de esos azúcares.
#[test]
fn every_sugar_carbon_gets_the_configuration_the_books_give_it() {
    let service = service();
    // En la numeración del oxano, la posición 2 es el carbono anomérico.
    let expected: [(&str, usize, &[&str]); 4] = [
        // α-D-glucopiranosa, (2S,3R,4S,5S,6R).
        ("α-D-glucosa", 0, &["S", "R", "S", "S", "R"]),
        // β-D-glucopiranosa, (2R,3R,4S,5S,6R): sólo cambia el anomérico.
        ("β-D-glucosa", 1, &["R", "R", "S", "S", "R"]),
        // β-D-ribofuranosa, (2R,3R,4S,5R).
        ("β-D-ribosa", 2, &["R", "R", "S", "R"]),
        // D-glucosa de cadena abierta, (2R,3S,4R,5R).
        ("Fischer de la glucosa", 3, &["R", "S", "R", "R"]),
    ];
    for (name, index, descriptors) in expected {
        let document = template(index);
        let graph = graph_of(&document);
        let drawn = chemuson_chemistry::stereo::derive(&service, &graph, &Default::default())
            .expect("la estereoquímica del dibujo");
        let read: Vec<&str> = drawn.cip.values().map(|cip| cip.as_str()).collect();
        assert_eq!(read, descriptors, "{name} no sale con la configuración que le toca");
        assert!(drawn.unspecified_centers.is_empty(), "{name} dejó centros sin declarar");
    }
}

/// Y lo que no es una proyección sigue sin declarar nada: un dibujo plano
/// corriente no se vuelve estereoquímico por este camino.
#[test]
fn an_ordinary_drawing_is_not_touched_by_the_projection_reading() {
    let service = service();
    let mut document = Document::new();
    // Ciclohexano con dos OH, sin borde grueso ni cuñas.
    let places = [(0.0, 0.0), (40.0, -23.0), (80.0, 0.0), (80.0, 46.0), (40.0, 69.0), (0.0, 46.0)];
    let ring: Vec<i64> = places.iter().map(|(x, y)| document.add_atom(Atom::new("C", *x, *y))).collect();
    for i in 0..6 {
        document.add_bond(Bond::new(ring[i], ring[(i + 1) % 6])).expect("el anillo");
    }
    for (index, dy) in [(0_usize, -40.0), (3, 40.0)] {
        let anchor = document.graph().atom(ring[index]).expect("el carbono").clone();
        let branch = document.add_atom(Atom::new("O", anchor.x, anchor.y + dy));
        document.add_bond(Bond::new(ring[index], branch)).expect("el sustituyente");
    }
    let smiles = formats::to_smiles(&service, &graph_of(&document)).expect("el SMILES");
    assert!(!smiles.contains('@'), "un dibujo plano no declara configuración: {smiles}");
}

/// Mueve, gira o escala un documento entero. Es lo que hace el editor
/// cuando se arrastra una selección o se gira lo elegido.
fn moved(document: &Document, degrees: f64, scale: f64, dx: f64, dy: f64, mirror: bool) -> Document {
    let mut out = document.clone();
    let graph = document.graph().clone();
    let (sin, cos) = degrees.to_radians().sin_cos();
    let center = {
        let n = graph.atoms().len() as f64;
        (graph.atoms().map(|a| a.x).sum::<f64>() / n, graph.atoms().map(|a| a.y).sum::<f64>() / n)
    };
    out.amend(|out| {
        for atom in graph.atoms() {
            let (mut px, py) = (atom.x - center.0, atom.y - center.1);
            if mirror {
                px = -px;
            }
            let (rx, ry) = (px * cos - py * sin, px * sin + py * cos);
            out.move_atom(atom.id, center.0 + rx * scale + dx, center.1 + ry * scale + dy);
        }
    });
    out
}

fn key_of(service: &Service, document: &Document) -> String {
    formats::to_inchi(service, &graph_of(document)).expect("el InChI").1
}

/// Girar la hoja no cambia la molécula. Antes sí la cambiaba: la lectura de
/// una proyección se hacía contra la vertical de la pantalla, así que una
/// Haworth girada cuarenta y cinco grados dejaba de reconocerse y perdía su
/// estereoquímica sin decir nada.
#[test]
fn turning_the_paper_does_not_turn_the_molecule() {
    let service = service();
    for (index, (name, key)) in projections().enumerate() {
        let document = template(index);
        assert_eq!(key_of(&service, &document), key, "{name}: de partida");
        for degrees in [15.0, 30.0, 45.0, 60.0, 90.0, 120.0, 180.0, -37.5] {
            let turned = moved(&document, degrees, 1.0, 0.0, 0.0, false);
            assert_eq!(key_of(&service, &turned), key, "{name}: girada {degrees}°");
        }
        // Mover y escalar tampoco dicen nada de la configuración.
        let elsewhere = moved(&document, 0.0, 1.0, 500.0, -320.0, false);
        assert_eq!(key_of(&service, &elsewhere), key, "{name}: movida");
        for scale in [0.5, 1.75, 3.0] {
            let bigger = moved(&document, 0.0, scale, 0.0, 0.0, false);
            assert_eq!(key_of(&service, &bigger), key, "{name}: a escala {scale}");
        }
        // Y las dos cosas juntas, que es lo que pasa de verdad.
        let both = moved(&document, 63.0, 1.4, -210.0, 88.0, false);
        assert_eq!(key_of(&service, &both), key, "{name}: girada, movida y escalada");
    }
}

/// Las capas de un InChI, por su letra: `c` la conectividad, `h` los
/// hidrógenos, `t` las configuraciones relativas, `m` cuál de los dos
/// espejos y `s` el tipo de estereoquímica.
fn layers(inchi: &str) -> std::collections::BTreeMap<char, String> {
    inchi
        .split('/')
        .skip(2) // «InChI=1S» y la fórmula
        .filter_map(|layer| Some((layer.chars().next()?, layer[1..].to_owned())))
        .collect()
}

/// Reflejar no es girar: un dibujo reflejado es **el enantiómero**, y hay
/// que comprobar que es ése y no otra cosa.
///
/// Que la clave InChI cambie no basta: cambiaría igual si al reflejar se
/// perdiera una configuración, o si se invirtiera una sola. Lo que
/// distingue a un enantiómero en el InChI es que **todas** las capas sean
/// iguales —la conectividad, los hidrógenos, las configuraciones relativas
/// `t` y el tipo `s`— y que cambie sólo `m`, que es la que dice cuál de los
/// dos espejos es. Eso es lo que se comprueba aquí.
#[test]
fn a_mirror_is_not_a_turn() {
    let service = service();
    for (index, (name, key)) in projections().enumerate() {
        let document = template(index);
        let mirrored = moved(&document, 0.0, 1.0, 0.0, 0.0, true);
        let other = key_of(&service, &mirrored);
        assert_ne!(other, key, "{name}: reflejada tendría que ser el enantiómero");
        // El esqueleto es el mismo —primer bloque de la clave— y lo que
        // cambia es la estereoquímica.
        assert_eq!(
            other.split('-').next(),
            key.split('-').next(),
            "{name}: reflejar cambió la constitución, no sólo la configuración"
        );
        // Y ahora lo que de verdad importa: capa por capa.
        let before = layers(&formats::to_inchi(&service, &graph_of(&document)).expect("InChI").0);
        let after = layers(&formats::to_inchi(&service, &graph_of(&mirrored)).expect("InChI").0);
        for letter in ['c', 'h', 't', 's'] {
            assert_eq!(
                before.get(&letter),
                after.get(&letter),
                "{name}: la capa «{letter}» del InChI no debería cambiar al reflejar"
            );
        }
        let (one, two) = (before.get(&'m'), after.get(&'m'));
        assert!(one.is_some(), "{name}: la molécula de partida tiene que ser quiral");
        assert_ne!(one, two, "{name}: la capa «m» tiene que cambiar: es la del espejo");
        assert_eq!(
            [one.map(String::as_str), two.map(String::as_str)].map(|m| m == Some("0") || m == Some("1")),
            [true, true],
            "{name}: «m» sólo puede ser 0 o 1, y van cambiadas"
        );
        // Y reflejar dos veces devuelve la molécula de partida.
        let back = moved(&mirrored, 0.0, 1.0, 0.0, 0.0, true);
        assert_eq!(key_of(&service, &back), key, "{name}: dos reflejos no son la de partida");
        // Reflejar y girar sigue siendo el enantiómero, no otra cosa.
        let turned = moved(&mirrored, 70.0, 1.0, 0.0, 0.0, false);
        assert_eq!(key_of(&service, &turned), other, "{name}: el enantiómero girado cambió");
    }
}

/// Lo que se lee de una proyección sobrevive al camino de siempre: copiar,
/// pegar, guardar, reabrir y deshacer.
#[test]
fn the_configuration_survives_the_usual_handling() {
    let service = service();
    let folder = std::env::temp_dir().join(format!("chemuson-proyeccion-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    for (index, (name, key)) in projections().enumerate() {
        // Girada, para que todo el camino se haga con un dibujo que antes
        // no se habría reconocido.
        let document = moved(&template(index), 41.0, 1.0, 120.0, 60.0, false);
        assert_eq!(key_of(&service, &document), key, "{name}: girada");

        // Copiar y pegar, por el JSON del portapapeles.
        let copied = chemuson_document::fragment::Fragment::from_document(document.clone());
        let pasted = chemuson_document::fragment::Fragment::from_json(copied.to_json().as_bytes())
            .expect("lo copiado se lee");
        let mut target = Document::new();
        pasted.insert_into(&mut target, 17.0, -23.0);
        assert_eq!(key_of(&service, &target), key, "{name}: pegada");

        // Guardar y reabrir.
        let file = folder.join(format!("{index}.cmsn"));
        chemuson_document::persistence::save_file(&file, &document).expect("guardar");
        let reopened = chemuson_document::persistence::load_file(&file).expect("reabrir");
        assert_eq!(key_of(&service, &reopened), key, "{name}: reabierta");

        // Y deshacer un giro devuelve lo que había.
        let mut editable = template(index);
        let before = key_of(&service, &editable);
        let graph = editable.graph().clone();
        editable.begin("Girar");
        for atom in graph.atoms() {
            editable.move_atom(atom.id, atom.y, -atom.x);
        }
        editable.commit();
        assert_eq!(key_of(&service, &editable), before, "{name}: el giro cambió la molécula");
        editable.undo();
        assert_eq!(key_of(&service, &editable), before, "{name}: deshacer el giro la cambió");
    }
    _ = std::fs::remove_dir_all(&folder);
}

/// Un anillo corriente no declara estereoquímica por llevar un enlace grueso
/// y unos sustituyentes verticales. Un cambio sólo estético no puede decir
/// algo que quien dibuja no dijo.
#[test]
fn an_ordinary_ring_with_a_thick_bond_declares_nothing() {
    let service = service();
    // Hexágono regular, en sus dos orientaciones de siempre, con un enlace
    // grueso y dos sustituyentes verticales.
    for (name, turn) in [("de punta", 0.0_f64), ("de lado", 30.0)] {
        let mut document = Document::new();
        let ring: Vec<i64> = (0..6)
            .map(|i| {
                let angle = (turn + 60.0 * f64::from(i)).to_radians();
                document.add_atom(Atom::new("C", 40.0 * angle.cos(), 40.0 * angle.sin()))
            })
            .collect();
        for i in 0..6 {
            let mut bond = Bond::new(ring[i], ring[(i + 1) % 6]);
            if i == 0 {
                bond.style = BondStyle::Bold;
            }
            document.add_bond(bond).expect("el enlace");
        }
        for index in [2_usize, 4] {
            let anchor = document.graph().atom(ring[index]).expect("el carbono").clone();
            let branch = document.add_atom(Atom::new("O", anchor.x, anchor.y + 40.0));
            document.add_bond(Bond::new(ring[index], branch)).expect("el sustituyente");
        }
        let smiles = formats::to_smiles(&service, &graph_of(&document)).expect("el SMILES");
        assert!(!smiles.contains('@'), "el hexágono {name} se inventó una configuración: {smiles}");
    }
}
