//! El acortamiento de la segunda línea de un doble enlace en heterociclos.
//!
//! El propietario vio que en un C=N de la piridina la línea secundaria salía
//! casi tan larga como la principal: el recorte contra el rótulo se comía el
//! acortamiento editorial. Aquí se mide, anillo por anillo.
//!
//! Esto no toca el orden químico de los enlaces: la estructura de Kekulé de
//! cada anillo se escribe a mano y se deja como está.

use chemuson_document::{Atom, Bond, Document};
use chemuson_render::scene::{Prim, Scene};
use kurbo::PathEl;

/// Un anillo plano con los elementos y los órdenes que se le digan.
fn ring(elements: &[&str], orders: &[i32]) -> Document {
    let mut document = Document::new();
    let n = elements.len();
    let ids: Vec<_> = elements
        .iter()
        .enumerate()
        .map(|(i, element)| {
            let angle = std::f64::consts::TAU * (i as f64) / n as f64 - std::f64::consts::FRAC_PI_2;
            Atom::new(*element, 200.0 + 40.0 * angle.cos(), 200.0 + 40.0 * angle.sin())
        })
        .map(|atom| document.add_atom(atom))
        .collect();
    for (i, order) in orders.iter().enumerate() {
        let mut bond = Bond::new(ids[i], ids[(i + 1) % n]);
        bond.order = *order;
        document.add_bond(bond);
    }
    document
}

/// Longitud de cada tramo recto de un trazo.
fn lengths(prim: &Prim) -> Vec<f64> {
    let Prim::Stroke { path, .. } = prim else { return Vec::new() };
    let (mut last, mut lengths) = (None, Vec::new());
    for element in path.elements() {
        match element {
            PathEl::MoveTo(p) => last = Some(*p),
            PathEl::LineTo(p) => {
                if let Some(from) = last {
                    lengths.push(from.distance(*p));
                }
                last = Some(*p);
            }
            _ => last = None,
        }
    }
    lengths
}

/// Las parejas (principal, secundaria) de los dobles enlaces de la escena.
fn doubles(scene: &Scene) -> Vec<(f64, f64)> {
    scene
        .nodes
        .iter()
        .flat_map(|node| node.prims.iter())
        .map(lengths)
        .filter(|lengths| lengths.len() == 2)
        .map(|lengths| (lengths[0], lengths[1]))
        .collect()
}

const RINGS: [(&str, &[&str], &[i32]); 10] = [
    ("benceno", &["C", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("piridina", &["N", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("pirimidina", &["N", "C", "N", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("pirazina", &["N", "C", "C", "N", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("piridazina", &["N", "N", "C", "C", "C", "C"], &[1, 2, 1, 2, 1, 2]),
    ("1,3,5-triazina", &["N", "C", "N", "C", "N", "C"], &[2, 1, 2, 1, 2, 1]),
    ("imidazol", &["N", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
    ("pirazol", &["N", "N", "C", "C", "C"], &[1, 2, 1, 2, 1]),
    ("oxazol", &["O", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
    ("tiazol", &["S", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
];

#[test]
fn the_second_line_is_always_visibly_shorter() {
    for (name, elements, orders) in RINGS {
        let scene = chemuson_render::build(&ring(elements, orders));
        let pairs = doubles(&scene);
        let expected = orders.iter().filter(|order| **order == 2).count();
        assert_eq!(pairs.len(), expected, "{name}: un trazo de dos líneas por doble enlace");
        for (main, second) in pairs {
            let ratio = second / main;
            assert!(
                (0.55..=0.90).contains(&ratio),
                "{name}: la segunda línea mide {second:.2} y la principal {main:.2} (razón {ratio:.2}); \
                 ni tan larga que no se distinga ni tan corta que parezca un guion"
            );
            assert!(second < main - 4.0, "{name}: el acortamiento tiene que verse");
        }
    }
}

#[test]
fn a_label_at_one_end_does_not_eat_the_shortening() {
    // El caso del propietario: el C=N de la piridina. El rótulo del
    // nitrógeno recorta el trazo principal, y antes de la corrección ese
    // recorte dejaba la segunda línea entera, con razón 1,00.
    let scene = chemuson_render::build(&ring(RINGS[1].1, RINGS[1].2));
    let worst = doubles(&scene).into_iter().map(|(main, second)| second / main).fold(0.0_f64, f64::max);
    assert!(worst < 0.85, "la peor razón de la piridina es {worst:.2}");
}

#[test]
fn carbon_rings_keep_the_shortening_they_had() {
    // El benceno no cambia: la corrección es de los extremos con rótulo.
    let scene = chemuson_render::build(&ring(RINGS[0].1, RINGS[0].2));
    for (main, second) in doubles(&scene) {
        assert!((main - 40.0).abs() < 0.01, "la principal va de átomo a átomo");
        assert!((second - 26.0).abs() < 0.01, "y la segunda acortada por los dos lados");
    }
}
