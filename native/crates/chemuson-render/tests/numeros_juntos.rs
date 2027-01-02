//! Los números de una hoja apretada: que no pisen nada, que se sepa de qué átomo son y que dos no se lean
//! como uno. Se mira en píxeles, no con las cuentas de quien los coloca.

use chemuson_document::{Atom, AtomId, Bond, Document, Point};
use chemuson_render::raster::{render, View};
use chemuson_render::{build, numbering, Color, Node, ObjectRef, Scene};

const SCALE: f64 = 4.0;

/// Dos cadenas en zigzag, una junto a otra, unidas por travesaños y cruzadas por enlaces largos: lo que
/// pasa al aplanar un macrociclo.
fn crowded(atoms: usize, step: f64, apart: f64) -> (Document, Vec<AtomId>) {
    let mut document = Document::new();
    let mut ids = Vec::new();
    for at in 0..atoms {
        let (column, row) = ((at / 2) as f64, (at % 2) as f64);
        let up = if (at / 2) % 2 == 0 { 0.0 } else { step * 0.45 };
        let atom = Atom::new("C", column * step, row * apart + up);
        ids.push(document.add_atom(atom));
    }
    let mut join = |a: usize, b: usize| {
        document.add_bond(Bond::new(ids[a], ids[b])).expect("enlace");
    };
    (0..atoms - 2).for_each(|at| join(at, at + 2));
    (0..atoms / 2).step_by(2).for_each(|at| join(at * 2, at * 2 + 1));
    join(0, atoms - 1);
    (document, ids)
}

fn numbers(document: &Document, ids: &[AtomId], size: f64) -> Vec<Node> {
    let tags: Vec<_> =
        ids.iter().enumerate().map(|(at, id)| (*id, (at + 8).to_string(), Color::rgb(0, 0, 0))).collect();
    numbering::nodes(document, &tags, size, 0.0)
}

/// Cuántos números pisan algo, cuántos podrían ser de otro átomo y cuántas parejas se leen como uno.
fn faults(document: &Document, nodes: &[Node], size: f64) -> (usize, usize, usize) {
    let drawing = build(document);
    let all = Scene { nodes: drawing.nodes.iter().chain(nodes).cloned().collect() };
    let area = all.bounds().expect("algo dibujado").grown(4.0);
    let view = View { origin: Point::new(area.x, area.y), scale: SCALE };
    let (w, h) = ((area.w * SCALE) as u32 + 1, (area.h * SCALE) as u32 + 1);
    let ink = |nodes: Vec<Node>| -> Vec<bool> {
        let map = render(&Scene { nodes }, view, w, h, None).expect("imagen");
        map.pixels().iter().map(|pixel| pixel.alpha() > 127).collect()
    };
    let mut seen = ink(drawing.nodes.clone());
    let (mut onto, mut vague, mut merged) = (0, 0, 0);
    for (at, node) in nodes.iter().enumerate() {
        let mine = ink(vec![node.clone()]);
        onto += usize::from(mine.iter().zip(&seen).filter(|(a, b)| **a && **b).count() > 2);
        mine.iter().zip(&mut seen).for_each(|(a, b)| *b |= *a);
        let ObjectRef::Number(own) = node.object else { panic!("no es un número") };
        let b = node.bounds;
        let center = Point::new(b.x + b.w / 2.0, b.y + b.h / 2.0);
        let far = |atom: &Atom| center.distance(Point::new(atom.x, atom.y));
        let graph = document.graph();
        let mine = far(graph.atom(own).expect("su átomo"));
        vague += usize::from(graph.atoms().any(|atom| atom.id != own && mine > 0.98 * far(atom)));
        merged += nodes[..at]
            .iter()
            .filter(|other| {
                let o = other.bounds;
                let level = (o.y + o.h / 2.0 - center.y).abs() < 0.3 * b.h.min(o.h);
                level && (o.x - b.x - b.w).max(b.x - o.x - o.w) < 0.2 * size
            })
            .count();
    }
    (onto, vague, merged)
}

#[test]
fn crowded_numbers_find_a_place_each() {
    // Hojas donde, colocándolos de uno en uno, alguno acababa pegado a otro o a medio camino de otro átomo.
    let cases = [
        (12, 22.0, 24.0, 18.0),
        (12, 22.0, 36.0, 18.0),
        (12, 22.0, 44.0, 18.0),
        (16, 22.0, 30.0, 18.0),
        (16, 26.0, 24.0, 12.0),
        (24, 22.0, 44.0, 18.0),
    ];
    for (atoms, step, apart, size) in cases {
        let (document, ids) = crowded(atoms, step, apart);
        let nodes = numbers(&document, &ids, size);
        assert_eq!(nodes.len(), atoms, "no falta ninguno");
        assert_eq!(faults(&document, &nodes, size), (0, 0, 0), "{atoms} átomos a {step}×{apart}, {size} pt");
    }
}

#[test]
fn the_same_sheet_is_always_numbered_the_same() {
    let (document, ids) = crowded(24, 22.0, 44.0);
    let first = numbers(&document, &ids, 18.0);
    for _ in 0..4 {
        assert_eq!(numbers(&document, &ids, 18.0), first);
    }
}

/// Donde no caben no se esconde ninguno ni se encoge la letra.
#[test]
fn numbers_that_do_not_fit_are_still_drawn_at_their_size() {
    let (document, ids) = crowded(24, 9.0, 9.0);
    let nodes = numbers(&document, &ids, 18.0);
    assert_eq!(nodes.len(), 24);
    let (loose, apart) = crowded(24, 90.0, 90.0);
    for (tight, free) in nodes.iter().zip(numbers(&loose, &apart, 18.0)) {
        assert!((tight.bounds.h - free.bounds.h).abs() < 1e-6, "misma altura");
        assert!((tight.bounds.w - free.bounds.w).abs() < 1e-6, "misma anchura");
    }
}
