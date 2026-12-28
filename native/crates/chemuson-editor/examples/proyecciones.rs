//! `proyecciones <salida.png> [escala]`
//!
//! Dibuja las proyecciones que trae ChemUSON, una al lado de otra, para
//! poder juzgarlas como se juzga una figura de libro.

use chemuson_document::{Document, Point, Rect};
use chemuson_editor::projections;
use chemuson_render::raster::{render, View};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = std::path::PathBuf::from(args.first().expect("hace falta la salida"));
    let scale: f64 = args.get(1).map_or(3.0, |s| s.parse().expect("escala"));

    type Build = fn(&mut Document);
    let cases: Vec<(&str, Build)> = vec![
        ("α-D-glucosa", |d| projections::glucose(d, false, 40.0)),
        ("β-D-glucosa", |d| projections::glucose(d, true, 40.0)),
        ("β-D-ribosa", |d| projections::ribose(d, 40.0)),
        ("furanosa", |d| projections::haworth(d, 5, &[], 40.0)),
        ("silla", |d| projections::chair(d, false, 40.0)),
        ("la otra silla", |d| projections::chair(d, true, 40.0)),
        ("Fischer", |d| projections::fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0)),
        ("bote", |d| projections::boat(d, 40.0)),
        ("caballete alternado", |d| projections::sawhorse(d, &["H", "H", "H"], &["H", "H", "H"], true, 40.0)),
        ("caballete eclipsado", |d| {
            projections::sawhorse(d, &["H", "H", "H"], &["H", "H", "H"], false, 40.0)
        }),
        ("caballete del butano", |d| {
            projections::sawhorse(d, &["CH3", "H", "H"], &["CH3", "H", "H"], true, 40.0)
        }),
    ];

    let (columns, step) = (4.0, 280.0);
    let mut sheet = Document::new();
    for (index, (_, build)) in cases.iter().enumerate() {
        let mut one = Document::new();
        build(&mut one);
        let graph = one.graph();
        let atoms: Vec<_> = graph.atoms().cloned().collect();
        let middle = Point::new(
            atoms.iter().map(|a| a.x).sum::<f64>() / atoms.len() as f64,
            atoms.iter().map(|a| a.y).sum::<f64>() / atoms.len() as f64,
        );
        let (row, column) = ((index as f64 / columns).floor(), (index as f64) % columns);
        let (ox, oy) = (column * step - middle.x, row * step - middle.y);
        let mut ids = std::collections::HashMap::new();
        for atom in &atoms {
            let mut copy = atom.clone();
            copy.x += ox;
            copy.y += oy;
            ids.insert(atom.id, sheet.add_atom(copy));
        }
        for bond in graph.bonds() {
            let (Some(a), Some(b)) = (ids.get(&bond.a1_id), ids.get(&bond.a2_id)) else { continue };
            let mut copy = bond.clone();
            (copy.id, copy.a1_id, copy.a2_id) = (0, *a, *b);
            let _ = sheet.add_bond(copy);
        }
    }
    let scene = chemuson_render::build(&sheet);
    let area = scene.bounds().unwrap_or(Rect::new(0.0, 0.0, 10.0, 10.0)).grown(16.0);
    let view = View { origin: Point::new(area.x, area.y), scale };
    let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
    let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
    std::fs::write(&out, chemuson_render::png::encode(&pixmap, scale).expect("el png")).expect("escribir");
    println!("{} proyecciones, {w}x{h}, en {}", cases.len(), out.display());
}
