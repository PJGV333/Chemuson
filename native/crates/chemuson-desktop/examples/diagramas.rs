//! `diagramas <carpeta>` — la lámina de los diagramas de niveles.
use chemuson_document::{Document, Point};
use chemuson_editor::diagrams::{self, Geometry, Ordering};
use chemuson_editor::insert;

fn main() {
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    // El carbono excitado: un 2s sube al 2p, que es lo que explica la
    // hibridación. El diagrama lo avisa solo.
    let mut carbon = diagrams::atomic("C", 0, false).expect("C");
    diagrams::set_electrons(&mut carbon, 1, 1);
    diagrams::set_electrons(&mut carbon, 2, 3);
    let sheet: Vec<(&str, serde_json::Value)> = vec![
        ("hidrogeno", diagrams::molecular("H", "H", 0).expect("H₂")),
        ("helio", diagrams::molecular("He", "He", 0).expect("He₂")),
        ("nitrogeno", diagrams::molecular("N", "N", 0).expect("N₂")),
        ("oxigeno", diagrams::molecular("O", "O", 0).expect("O₂")),
        ("oxigeno-otro-orden", diagrams::molecular_as("O", "O", 0, Ordering::SigmaAbove).expect("O₂")),
        ("cromo", diagrams::atomic("Cr", 0, false).expect("Cr")),
        ("hierro-dos", diagrams::atomic("Fe", 2, false).expect("Fe²⁺")),
        ("carbono-excitado", carbon),
        ("octaedrico-alto", diagrams::ligand_field(6, Geometry::Octahedral, false)),
        ("octaedrico-bajo", diagrams::ligand_field(6, Geometry::Octahedral, true)),
        ("tetraedrico", diagrams::ligand_field(6, Geometry::Tetrahedral, false)),
        ("plano-cuadrado", diagrams::ligand_field(8, Geometry::SquarePlanar, true)),
    ];
    for (name, value) in sheet {
        let resumen = value["semantic_diagram"]["metadata"]["summary_lines"]
            .as_array()
            .map(|l| l.iter().filter_map(|v| v.as_str()).collect::<Vec<_>>().join(" · "))
            .unwrap_or_default();
        println!("{name:22} {resumen}");
        let mut document = Document::new();
        insert::composite(&mut document, value, Point::new(0.0, 0.0));
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().expect("algo ocupa").grown(24.0);
        let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
            .expect("la imagen");
        let png = chemuson_render::png::encode(&pixmap, 2.0).expect("png");
        std::fs::write(format!("{out}/{name}.png"), png).expect("escribir");
        std::fs::write(format!("{out}/{name}.svg"), chemuson_render::svg::write(&scene, area, None))
            .expect("escribir");
    }
}
