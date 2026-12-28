//! Tipografía química: lo que tiene que cumplir un rótulo para poder leerse.

use chemuson_document::{Atom, Bond, Document, Point};
use chemuson_render::{build, ObjectRef, Prim};

/// Un átomo con tres enlaces, como el carbono de un catión terciario.
fn trivalent(charge: i32, radical: i32) -> Document {
    let mut document = Document::new();
    let mut center = Atom::new("C", 0.0, 0.0);
    center.charge = charge;
    center.radical_electrons = radical;
    let id = document.add_atom(center);
    for degrees in [90.0_f64, 210.0, 330.0] {
        let r = degrees.to_radians();
        let far = document.add_atom(Atom::new("C", 40.0 * r.cos(), -40.0 * r.sin()));
        document.add_bond(Bond::new(id, far)).expect("el enlace");
    }
    document
}

/// La tinta de los nodos que cumplen la condición.
fn ink(document: &Document, want: impl Fn(ObjectRef) -> bool) -> Vec<kurbo::Rect> {
    build(document)
        .nodes
        .iter()
        .filter(|node| want(node.object))
        .flat_map(|node| &node.prims)
        .map(Prim::bounds)
        .collect()
}

#[test]
fn a_charge_on_a_hidden_carbon_is_readable_and_out_of_the_way() {
    // Un carbocatión terciario no tiene símbolo: el signo es todo lo que se
    // ve. Pequeño y encima del vértice no se lee, y encima de los enlaces
    // parece suciedad del dibujo.
    let document = trivalent(1, 0);
    let marks: Vec<kurbo::Rect> =
        ink(&document, |o| matches!(o, ObjectRef::Atom(_))).into_iter().filter(|r| r.area() > 0.0).collect();
    assert_eq!(marks.len(), 1, "debería haber un signo y sólo uno");
    let sign = marks[0];
    // Medio cuerpo de la letra: por debajo de eso el signo pasa por una
    // mota. Con el tamaño de exponente, que es lo que se usaba cuando hay
    // símbolo al que acompañar, no llega.
    let body = document.settings().font_size;
    assert!(sign.height() > body * 0.5, "el signo mide {:.2} y no se lee", sign.height());

    // Y no se mete entre los enlaces: el vértice está en el origen y las
    // líneas salen de él, así que basta mirar que el signo esté apartado.
    let center = Point::new(0.0, 0.0);
    let near = sign.center();
    let far = center.distance(Point::new(near.x, near.y));
    assert!(far > body * 0.6, "el signo está pegado al vértice: {far:.2}");
    for degrees in [90.0_f64, 210.0, 330.0] {
        let r = degrees.to_radians();
        let end = Point::new(40.0 * r.cos(), -40.0 * r.sin());
        // Distancia del centro del signo al segmento del enlace.
        let t = ((near.x * end.x + near.y * end.y) / (end.x * end.x + end.y * end.y)).clamp(0.0, 1.0);
        let on = Point::new(end.x * t, end.y * t);
        let gap = Point::new(near.x, near.y).distance(on);
        assert!(gap > body * 0.6, "el signo roza el enlace de {degrees}°: {gap:.2}");
    }
}

#[test]
fn a_radical_cation_is_written_as_one_piece() {
    // El punto va delante del signo y a su altura: NH₂•⁺. Si el punto se
    // coloca aparte, acaba sobre un hidrógeno y parece suyo.
    let document = trivalent(1, 1);
    let marks: Vec<kurbo::Rect> =
        ink(&document, |o| matches!(o, ObjectRef::Atom(_))).into_iter().filter(|r| r.area() > 0.0).collect();
    assert_eq!(marks.len(), 2, "el punto y el signo");
    let (first, second) = (marks[0], marks[1]);
    let apart = (first.center().y - second.center().y).abs();
    assert!(apart < first.height().max(second.height()), "el punto y el signo no van a la misma altura");
    let distance = (first.center().x - second.center().x).abs();
    assert!(distance < first.width() + second.width(), "el punto y el signo no van juntos");
}
