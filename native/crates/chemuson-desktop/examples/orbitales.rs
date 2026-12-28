//! `orbitales <carpeta>` — la lámina comparativa del catálogo.
use chemuson_document::{Annotation, AnnotationKind, Document, Orbital, Point};

fn main() {
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let mut document = Document::new();
    let mut y = 90.0;
    let mut x;
    let (step_x, step_y) = (150.0, 165.0);
    for row in chemuson_render::orbital::PALETTE {
        x = 90.0;
        for kind in row {
            let mut item = Annotation::new(AnnotationKind::Orbital(Orbital {
                kind: (*kind).to_owned(),
                anchor0: Point::new(x, y),
                anchor1: Point::new(x, y - 52.0),
                stroke_shaded_lobes: None,
                part_styles: serde_json::Value::Null,
            }));
            item.z = 1.0;
            document.add_annotation(item);
            x += step_x;
        }
        y += step_y;
    }
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("algo ocupa").grown(30.0);
    let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
        .expect("la imagen");
    std::fs::write(format!("{out}/catalogo.png"), chemuson_render::png::encode(&pixmap, 2.0).expect("png"))
        .expect("escribir");
    let svg = chemuson_render::svg::write(&scene, area, None);
    std::fs::write(format!("{out}/catalogo.svg"), &svg).expect("escribir");
    println!("{out}/catalogo.png y catalogo.svg — {} bytes de SVG", svg.len());
    for row in chemuson_render::orbital::PALETTE {
        for kind in row {
            println!("  {kind:26} {}", chemuson_render::orbital::display_name(kind));
        }
    }
}
