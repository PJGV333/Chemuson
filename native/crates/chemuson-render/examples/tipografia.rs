//! `tipografia <salida.png> [escala]`
//!
//! Compone en una lámina los casos de tipografía química que hay que mirar:
//! símbolos, hidrógenos, subíndices, isótopos, cargas, radicales, pares de
//! electrones, grupos abreviados y etiquetas propias. Cada uno con su enlace,
//! que es como se ven de verdad.

use chemuson_document::{Atom, Bond, Document, Point, Rect};
use chemuson_render::raster::{render, View};

/// Un caso: la etiqueta, su carga, su isótopo y sus electrones desapareados.
struct Case {
    label: &'static str,
    charge: i32,
    isotope: Option<i32>,
    radical: i32,
    /// Hacia dónde sale el enlace, en grados.
    from: f64,
}

fn case(label: &'static str) -> Case {
    Case { label, charge: 0, isotope: None, radical: 0, from: 180.0 }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = std::path::PathBuf::from(args.first().expect("hace falta la salida"));
    let scale: f64 = args.get(1).map_or(4.0, |s| s.parse().expect("escala"));

    let charged = |label, charge| Case { charge, ..case(label) };
    let heavy = |label, isotope| Case { isotope: Some(isotope), ..case(label) };
    let cases = vec![
        case("C"),
        case("CH3"),
        case("CH2"),
        case("OH"),
        case("NH2"),
        case("NH"),
        case("N"),
        case("O"),
        case("S"),
        case("P"),
        case("Si"),
        case("Cl"),
        case("N(CH3)2"),
        case("OCH3"),
        case("COOH"),
        case("CO2H"),
        case("SO3H"),
        case("PO3H2"),
        case("NO2"),
        case("CF3"),
        case("OTBS"),
        case("OTf"),
        case("Boc"),
        case("R"),
        case("R1"),
        case("Ar"),
        charged("N", 1),
        charged("O", -1),
        charged("NH4", 1),
        charged("SO4", -2),
        charged("CH3COO", -1),
        charged("PO4", -3),
        charged("Fe", 3),
        charged("C", 1),
        charged("C", -1),
        heavy("C", 13),
        heavy("N", 15),
        heavy("O", 18),
        heavy("H", 2),
        heavy("H", 3),
        Case { radical: 1, ..case("C") },
        Case { radical: 1, ..case("O") },
        Case { radical: 2, ..case("C") },
        Case { radical: 1, charge: 1, ..case("N") },
        Case { from: 0.0, ..case("OH") },
        Case { from: 90.0, ..case("OH") },
        Case { from: 270.0, ..case("NH2") },
        Case { from: 45.0, ..case("NH") },
    ];

    let (columns, step) = (8.0, 130.0);
    let mut document = Document::new();
    for (index, item) in cases.iter().enumerate() {
        let (row, column) = ((index as f64 / columns).floor(), (index as f64) % columns);
        let (x, y) = (column * step, row * step);
        let mut atom = Atom::new(item.label, x, y);
        atom.charge = item.charge;
        atom.isotope = item.isotope;
        atom.radical_electrons = item.radical;
        atom.is_explicit = true;
        let id = document.add_atom(atom);
        let r = item.from.to_radians();
        let far = document.add_atom(Atom::new("C", x + 45.0 * r.cos(), y - 45.0 * r.sin()));
        document.add_bond(Bond::new(id, far)).expect("el enlace");
    }
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().unwrap_or(Rect::new(0.0, 0.0, 10.0, 10.0)).grown(12.0);
    let view = View { origin: Point::new(area.x, area.y), scale };
    let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
    let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
    std::fs::write(&out, chemuson_render::png::encode(&pixmap, scale).expect("el png")).expect("escribir");
    println!("{} casos, {w}x{h}, en {}", cases.len(), out.display());
}
