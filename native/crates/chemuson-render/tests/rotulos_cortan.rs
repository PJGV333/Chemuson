//! El trazo de un enlace no atraviesa la palabra de un átomo que no es suyo.
//!
//! Es lo que hace cualquier editor químico: si la línea cruzara las letras no
//! se leerían ni la una ni las otras. La caja de cada rótulo se calcula una
//! sola vez al preparar el dibujo —antes se recalculaba en cada enlace—, así
//! que conviene que quede comprobado que el corte se sigue haciendo.

use chemuson_document::{Atom, Bond, Document, Point};
use chemuson_render::ObjectRef;

/// Puntos a lo largo de los trazos rectos de un enlace.
fn along(document: &Document, which: usize) -> Vec<Point> {
    let scene = chemuson_render::build(document);
    let node = scene
        .nodes
        .iter()
        .filter(|n| matches!(n.object, ObjectRef::Bond(_)))
        .nth(which)
        .expect("el enlace está dibujado");
    let mut out = Vec::new();
    for prim in &node.prims {
        let chemuson_render::Prim::Stroke { path, .. } = prim else { continue };
        let mut from: Option<Point> = None;
        for element in path.iter() {
            match element {
                kurbo::PathEl::MoveTo(to) => from = Some(Point::new(to.x, to.y)),
                kurbo::PathEl::LineTo(to) => {
                    let next = Point::new(to.x, to.y);
                    if let Some(start) = from {
                        for step in 0..=40 {
                            let t = f64::from(step) / 40.0;
                            out.push(Point::new(
                                start.x + (next.x - start.x) * t,
                                start.y + (next.y - start.y) * t,
                            ));
                        }
                    }
                    from = Some(next);
                }
                _ => {}
            }
        }
    }
    out
}

#[test]
fn a_bond_does_not_cross_a_word_that_is_not_its_own() {
    // Un enlace largo que pasa por encima de un nitrógeno ajeno, con sus
    // hidrógenos escritos para que la palabra ocupe sitio.
    let mut document = Document::new();
    let left = document.add_atom(Atom::new("C", -60.0, 0.0));
    let right = document.add_atom(Atom::new("C", 60.0, 0.0));
    let middle = document.add_atom(Atom::new("N", 0.0, 0.0));
    let hanging = document.add_atom(Atom::new("C", 0.0, 40.0));
    document.add_bond(Bond::new(left, right)).expect("el enlace largo");
    document.add_bond(Bond::new(middle, hanging)).expect("el enlace del nitrógeno");
    let points = along(&document, 0);
    assert!(!points.is_empty(), "el enlace largo tiene trazo");
    let near = points.iter().filter(|p| p.x.abs() < 6.0 && p.y.abs() < 6.0).count();
    assert_eq!(near, 0, "el trazo pasa por encima de la palabra del nitrógeno");
    // Y sigue habiendo trazo a los dos lados: cortar no es borrar.
    assert!(points.iter().any(|p| p.x < -20.0), "falta el trozo de la izquierda");
    assert!(points.iter().any(|p| p.x > 20.0), "falta el trozo de la derecha");
}

#[test]
fn a_bond_reaches_its_own_word() {
    // El enlace del propio nitrógeno llega hasta su rótulo: el hueco que deja
    // es el respiro de la tipografía, no un corte.
    let mut document = Document::new();
    let middle = document.add_atom(Atom::new("N", 0.0, 0.0));
    let hanging = document.add_atom(Atom::new("C", 0.0, 40.0));
    document.add_bond(Bond::new(middle, hanging)).expect("el enlace");
    let points = along(&document, 0);
    let closest = points.iter().map(|p| p.y.abs()).fold(f64::MAX, f64::min);
    assert!(closest < 14.0, "el enlace se queda a {closest:.1} de su propio rótulo");
}

#[test]
fn a_word_does_not_erase_anything_far_from_it() {
    // Dos trozos de dibujo lejos del origen: una amina con su rótulo y, a
    // ciento ochenta unidades, un enlace que no tiene nada que ver.
    //
    // La caja de tinta de un rótulo está en coordenadas del dibujo. Si al
    // usarla se le suma otra vez la posición del átomo, la caja aparece al
    // doble de distancia y borra lo que haya allí: un enlace de otra
    // molécula desaparece sin que nada lo explique, y cuanto más lejos del
    // origen esté el dibujo, más lejos cae el estropicio.
    let mut document = Document::new();
    let nitrogen = document.add_atom(Atom::new("N", 200.0, 0.0));
    let carbon = document.add_atom(Atom::new("C", 200.0, 40.0));
    document.add_bond(Bond::new(nitrogen, carbon)).expect("el enlace de la amina");
    let left = document.add_atom(Atom::new("C", 360.0, 0.0));
    let right = document.add_atom(Atom::new("C", 440.0, 0.0));
    document.add_bond(Bond::new(left, right)).expect("el enlace de al lado");

    let scene = chemuson_render::build(&document);
    let node = scene
        .nodes
        .iter()
        .find(|n| matches!(n.object, ObjectRef::Bond(id) if id == 2))
        .expect("el enlace de al lado está dibujado");
    let drawn: f64 = node.prims.iter().flat_map(|prim| prim.segments()).map(|(a, b)| a.distance(b)).sum();
    assert!(drawn > 79.0, "del enlace de al lado sólo se dibujan {drawn:.1} de 80");
}
