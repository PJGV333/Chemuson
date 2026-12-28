//! `uniones <carpeta> [escala]`
//!
//! Dibuja de cerca las uniones de enlaces: un vértice por imagen, con las
//! combinaciones de estilos y ángulos que hay que mirar con lupa. No decide
//! nada; sólo deja la prueba para comparar antes y después.

use chemuson_document::{Atom, Bond, BondStyle, Document, Point, Rect};
use chemuson_render::raster::{render, View};

/// Un vértice: el estilo de cada enlace que sale y su ángulo en grados.
struct Vertex {
    name: &'static str,
    arms: Vec<(BondStyle, f64)>,
}

fn vertex(name: &'static str, arms: &[(BondStyle, f64)]) -> Vertex {
    Vertex { name, arms: arms.to_vec() }
}

/// El vértice está en el centro; el primer átomo de cada enlace es el centro,
/// así que una cuña empieza estrecha ahí y se abre hacia fuera.
fn document_of(vertex: &Vertex, length: f64) -> Document {
    let mut document = Document::new();
    let center = document.add_atom(Atom::new("C", 0.0, 0.0));
    for (style, degrees) in &vertex.arms {
        let radians = degrees.to_radians();
        let (x, y) = (length * radians.cos(), -length * radians.sin());
        let far = document.add_atom(Atom::new("C", x, y));
        let mut bond = Bond::new(center, far);
        bond.style = *style;
        if *style == BondStyle::Plain {
            bond.order = 1;
        }
        document.add_bond(bond).expect("el enlace");
    }
    document
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let folder = std::path::PathBuf::from(args.first().expect("hace falta la carpeta"));
    let scale: f64 = args.get(1).map_or(14.0, |s| s.parse().expect("escala"));
    // Media ventana alrededor del vértice, en unidades del documento.
    let half: f64 = args.get(2).map_or(22.0, |s| s.parse().expect("ventana"));
    std::fs::create_dir_all(&folder).expect("la carpeta");

    use BondStyle::{Bold, Hashed, Plain, Wedge};
    let mut cases = vec![
        vertex("cuna-y-simple-120", &[(Wedge, 60.0), (Plain, 180.0)]),
        vertex("cuna-y-simple-30", &[(Wedge, 0.0), (Plain, 30.0)]),
        vertex("cuna-entre-tres", &[(Wedge, 90.0), (Plain, 210.0), (Plain, 330.0)]),
        vertex("cuna-contra-cuna", &[(Wedge, 60.0), (Wedge, 120.0)]),
        vertex("rayado-y-simple", &[(Hashed, 60.0), (Plain, 180.0)]),
        vertex("rayado-y-cuna", &[(Hashed, 60.0), (Wedge, 120.0)]),
        vertex("grueso-y-simple", &[(Bold, 0.0), (Plain, 90.0)]),
        vertex("grueso-y-grueso", &[(Bold, 0.0), (Bold, 180.0)]),
        vertex("haworth", &[(Bold, 0.0), (Bold, 150.0), (Plain, 90.0)]),
        vertex("cuatro-simples", &[(Plain, 0.0), (Plain, 90.0), (Plain, 180.0), (Plain, 270.0)]),
    ];
    for angle in [15.0, 30.0, 45.0, 60.0, 90.0, 120.0, 150.0, 180.0] {
        let name: &'static str = Box::leak(format!("simples-{angle:.0}").into_boxed_str());
        cases.push(vertex(name, &[(Plain, 0.0), (Plain, angle)]));
        let name: &'static str = Box::leak(format!("cuna-simple-{angle:.0}").into_boxed_str());
        cases.push(vertex(name, &[(Wedge, 0.0), (Plain, angle)]));
    }

    for case in &cases {
        let document = document_of(case, 60.0);
        let scene = chemuson_render::build(&document);
        // Siempre la misma ventana alrededor del vértice, para poder comparar.
        let area = Rect::new(-half, -half, half * 2.0, half * 2.0);
        let view = View { origin: Point::new(area.x, area.y), scale };
        let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
        let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
        let data = chemuson_render::png::encode(&pixmap, scale).expect("el png");
        std::fs::write(folder.join(format!("{}.png", case.name)), data).expect("escribir");
    }
    println!("{} uniones en {}", cases.len(), folder.display());
}
