//! El motor geométrico de las uniones: lo que debe cumplir una unión de
//! enlaces, comprobado sobre la geometría y sobre el dibujo acabado.
//!
//! Nada de esto compara píxel a píxel con una imagen guardada: se miden
//! propiedades —que no quede hueco, que no salga una púa, que girar el dibujo
//! gire la figura— que siguen valiendo cuando cambie el estilo editorial.

use chemuson_document::{Atom, Bond, BondStyle, Document, Point, Rect};
use chemuson_render::junction::{patch, Arm};
use chemuson_render::raster::{render, View};

fn arm(degrees: f64, half: f64) -> Arm {
    let r = degrees.to_radians();
    Arm { u: Point::new(r.cos(), r.sin()), half, cut: 0.0, joins: true }
}

fn turn(point: Point, center: Point, degrees: f64) -> Point {
    let (s, c) = degrees.to_radians().sin_cos();
    let (x, y) = (point.x - center.x, point.y - center.y);
    Point::new(center.x + x * c - y * s, center.y + x * s + y * c)
}

/// Los vértices que hay que mirar: ángulos cerrados, rectos, abiertos y
/// llanos, con dos, tres y cuatro enlaces, y con grosores distintos.
fn cases() -> Vec<Vec<Arm>> {
    let mut out = Vec::new();
    for angle in [15.0, 30.0, 45.0, 60.0, 90.0, 109.5, 120.0, 150.0, 175.0, 180.0] {
        out.push(vec![arm(0.0, 0.8), arm(angle, 0.8)]);
        out.push(vec![arm(0.0, 2.2), arm(angle, 0.8)]);
    }
    out.push(vec![arm(90.0, 0.8), arm(210.0, 0.8), arm(330.0, 0.8)]);
    out.push(vec![arm(0.0, 0.8), arm(90.0, 0.8), arm(180.0, 0.8), arm(270.0, 0.8)]);
    out.push(vec![arm(0.0, 2.2), arm(150.0, 2.2), arm(90.0, 0.8)]);
    out.push(vec![arm(0.0, 0.8), arm(5.0, 0.8), arm(180.0, 0.8)]);
    out
}

fn points(polygon: &[Point]) -> Vec<Point> {
    polygon.to_vec()
}

#[test]
fn a_junction_never_grows_a_spike() {
    // Entre dos enlaces casi alineados el inglete se iría al infinito. El
    // límite lo corta en bisel, así que ninguna figura se aleja del vértice
    // más que unas cuantas plumas.
    let center = Point::new(100.0, 100.0);
    for arms in cases() {
        let widest = arms.iter().map(|a| a.half).fold(0.0, f64::max);
        for point in points(&patch(center, &arms, 0.6)) {
            let far = center.distance(point);
            assert!(far <= widest * 4.5, "la unión se alarga {far:.2} con grosor {widest}");
        }
    }
}

#[test]
fn turning_the_drawing_turns_the_junction() {
    // La figura no depende de hacia dónde mire el vértice: girarlo da la misma
    // unión girada. Es lo que permite mover un átomo sin que el dibujo cambie
    // de forma al pasar por ciertos ángulos.
    let center = Point::new(100.0, 100.0);
    for arms in cases() {
        let first = patch(center, &arms, 0.6);
        for degrees in [17.0, 90.0, 123.5, 180.0, 270.0, 359.0] {
            let turned: Vec<Arm> =
                arms.iter().map(|a| Arm { u: turn(a.u, Point::new(0.0, 0.0), degrees), ..*a }).collect();
            let second = patch(center, &turned, 0.6);
            assert_eq!(first.len(), second.len(), "a {degrees}° salen otras piezas");
            let before: Vec<Point> = points(&first).into_iter().map(|p| turn(p, center, degrees)).collect();
            let after = points(&second);
            // Las piezas pueden empezar por otro enlace: se comparan como
            // conjunto, con la tolerancia de un giro en coma flotante.
            for point in &before {
                assert!(
                    after.iter().any(|other| other.distance(*point) < 1e-9),
                    "el giro de {degrees}° movió la unión"
                );
            }
        }
    }
}

#[test]
fn moving_the_drawing_moves_the_junction_and_nothing_else() {
    for arms in cases() {
        let here = patch(Point::new(0.0, 0.0), &arms, 0.6);
        let there = patch(Point::new(-317.25, 912.5), &arms, 0.6);
        for (a, b) in points(&here).into_iter().zip(points(&there)) {
            assert!((b.x - a.x + 317.25).abs() < 1e-9 && (b.y - a.y - 912.5).abs() < 1e-9);
        }
    }
}

#[test]
fn the_order_the_bonds_arrive_in_changes_nothing() {
    // Los enlaces se ordenan por ángulo, no por su número: dos documentos con
    // los mismos enlaces guardados al revés se dibujan igual.
    let center = Point::new(50.0, 50.0);
    for arms in cases() {
        let straight = points(&patch(center, &arms, 0.6));
        let mut backwards = arms.clone();
        backwards.reverse();
        let reversed = points(&patch(center, &backwards, 0.6));
        assert_eq!(straight.len(), reversed.len());
        for point in &straight {
            assert!(reversed.iter().any(|other| other.distance(*point) < 1e-12), "cambió con el orden");
        }
    }
}

#[test]
fn a_junction_is_a_simple_figure() {
    // Un polígono que se cruza a sí mismo deja agujeros al rellenar.
    fn crosses(a: (Point, Point), b: (Point, Point)) -> bool {
        let side = |p: Point, q: Point, r: Point| (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
        let (d1, d2) = (side(a.0, a.1, b.0), side(a.0, a.1, b.1));
        let (d3, d4) = (side(b.0, b.1, a.0), side(b.0, b.1, a.1));
        (d1 * d2 < -1e-12) && (d3 * d4 < -1e-12)
    }
    for arms in cases() {
        {
            let polygon = patch(Point::new(0.0, 0.0), &arms, 0.6);
            let n = polygon.len();
            let edges: Vec<(Point, Point)> = (0..n).map(|i| (polygon[i], polygon[(i + 1) % n])).collect();
            for (i, first) in edges.iter().enumerate() {
                for second in edges.iter().skip(i + 2) {
                    assert!(!crosses(*first, *second), "la unión se cruza consigo misma");
                }
            }
        }
    }
}

/// Dos enlaces que salen del mismo átomo, para mirar el dibujo acabado.
fn vertex(styles: (BondStyle, BondStyle), degrees: f64) -> Document {
    let mut document = Document::new();
    let center = document.add_atom(Atom::new("C", 0.0, 0.0));
    for (style, angle) in [(styles.0, 0.0), (styles.1, degrees)] {
        let r: f64 = angle.to_radians();
        let far = document.add_atom(Atom::new("C", 60.0 * r.cos(), -60.0 * r.sin()));
        let mut bond = Bond::new(center, far);
        bond.style = style;
        document.add_bond(bond).expect("el enlace");
    }
    document
}

/// Cuenta los píxeles claros dentro de un cuadrado centrado en el vértice.
fn pale_around(document: &Document, scale: f64, reach: f64) -> usize {
    let scene = chemuson_render::build(document);
    let area = Rect::new(-20.0, -20.0, 40.0, 40.0);
    let view = View { origin: Point::new(area.x, area.y), scale };
    let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
    let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
    let middle = (20.0 * scale) as i64;
    let radius = (reach * scale) as i64;
    let mut pale = 0;
    for y in (middle - radius)..=(middle + radius) {
        for x in (middle - radius)..=(middle + radius) {
            let at = ((y as u32) * w + x as u32) as usize * 4;
            // El azul basta: la tinta es negra y el fondo blanco.
            if pixmap.data()[at + 2] > 128 {
                pale += 1;
            }
        }
    }
    pale
}

#[test]
fn no_white_gap_is_left_where_two_bonds_meet() {
    // El vértice es tinta maciza: ni muesca blanca entre los dos trazos ni
    // pelo claro de suavizado. Se mira en una ventana de media pluma, que es
    // donde estaría el hueco.
    use BondStyle::{Bold, Plain};
    for angle in [30.0, 45.0, 60.0, 90.0, 109.5, 120.0, 150.0] {
        for styles in [(Plain, Plain), (Bold, Plain), (Bold, Bold)] {
            let document = vertex(styles, angle);
            let pale = pale_around(&document, 24.0, 0.3);
            assert_eq!(pale, 0, "hueco en la unión de {styles:?} a {angle}°: {pale} píxeles claros");
        }
    }
}

#[test]
fn the_junction_keeps_its_shape_at_any_zoom() {
    // La misma unión a cuatro aumentos distintos ocupa, en proporción, lo
    // mismo: la figura es geometría, no un adorno que crece con el zoom.
    let document = vertex((BondStyle::Plain, BondStyle::Plain), 109.5);
    let mut seen = Vec::new();
    for scale in [6.0, 12.0, 24.0, 48.0] {
        let pale = pale_around(&document, scale, 2.0);
        let side = 2.0 * 2.0 * scale + 1.0;
        seen.push(f64::from(u32::try_from(pale).expect("cabe")) / (side * side));
    }
    let (low, high) =
        (seen.iter().cloned().fold(f64::MAX, f64::min), seen.iter().cloned().fold(f64::MIN, f64::max));
    assert!(high - low < 0.06, "la unión cambia de forma con el zoom: {seen:?}");
}

#[test]
fn the_same_junction_comes_out_of_every_output() {
    // Pantalla y SVG salen de la misma escena, así que la unión debe verse
    // igual en las dos. Lo mismo vale para PDF, EMF, PNG y el portapapeles:
    // todos reciben esta escena, no una copia dibujada aparte.
    let document = vertex((BondStyle::Bold, BondStyle::Plain), 109.5);
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(4.0);
    let text = chemuson_render::svg::write(&scene, area, Some(chemuson_render::Color::WHITE));
    assert!(!text.contains("NaN"));
    let tree = resvg::usvg::Tree::from_str(&text, &resvg::usvg::Options::default()).expect("el svg");
    let direct =
        chemuson_render::png::image(&scene, area, 8.0, Some(chemuson_render::Color::WHITE)).expect("png");
    let mut other = resvg::tiny_skia::Pixmap::new(direct.width(), direct.height()).expect("mapa");
    resvg::render(&tree, resvg::tiny_skia::Transform::from_scale(8.0, 8.0), &mut other.as_mut());
    let different = direct.data().iter().zip(other.data()).filter(|(a, b)| a.abs_diff(**b) > 60).count();
    // Las diferencias que deja el suavizado de bordes están en el borde: un
    // punto distinto tiene al lado alguno que coincide. Si el dibujo fuera
    // otro habría manchas enteras distintas.
    let (w, h) = (direct.width() as usize, direct.height() as usize);
    let (bytes, theirs) = (direct.data(), other.data());
    let differs = |x: usize, y: usize| {
        let j = (y * w + x) * 4;
        bytes[j + 2].abs_diff(theirs[j + 2]) > 60
    };
    let mut inside = 0;
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            if differs(x, y) && differs(x - 1, y) && differs(x + 1, y) && differs(x, y - 1) && differs(x, y + 1)
            {
                inside += 1;
            }
        }
    }
    assert!(inside * 1000 < w * h, "{inside} de {} puntos son manchas, no bordes", w * h);

    // Y la unión está de verdad en la escena, no la pinta cada salida por su
    // cuenta: hay un relleno asociado al átomo del vértice.
    let fills = scene
        .nodes
        .iter()
        .filter(|node| matches!(node.object, chemuson_render::ObjectRef::Atom(_)))
        .flat_map(|node| &node.prims)
        .filter(|prim| matches!(prim, chemuson_render::Prim::Fill { .. }))
        .count();
    assert_eq!(fills, 1, "el vértice no dejó su figura en la escena");
}
