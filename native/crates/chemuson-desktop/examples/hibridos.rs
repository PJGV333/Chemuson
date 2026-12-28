//! `hibridos <carpeta>` — la lámina de los híbridos, grande.
//!
//! La observación E01 del propietario: los híbridos, y sobre todo los cuatro
//! sp³, se leen peor que en la edición histórica; los lóbulos se montan unos
//! sobre otros y la figura queda demasiado compacta. Esta lámina los dibuja
//! a buen tamaño para poder mirarlos, y mide de cada uno cuánto se solapan
//! los lóbulos y cuánto ocupa de su caja.
use chemuson_document::{Annotation, AnnotationKind, Document, Orbital, Point};
use chemuson_render::scene::Prim;

const KINDS: [&str; 6] =
    ["sp_lobe_shaded", "sp2_lobe_shaded", "sp3_lobe_shaded", "sp2_shaded", "sp3_shaded", "p_shaded"];

fn one(kind: &str, at: Point, extent: f64) -> Document {
    let mut document = Document::new();
    let mut item = Annotation::new(AnnotationKind::Orbital(Orbital {
        kind: kind.to_owned(),
        anchor0: at,
        anchor1: Point::new(at.x, at.y - extent),
        stroke_shaded_lobes: None,
        part_styles: serde_json::Value::Null,
    }));
    item.z = 1.0;
    document.add_annotation(item);
    document
}

/// Cuánto se montan los lóbulos y cuánto ocupa el dibujo de su caja.
fn measure(kind: &str) -> (usize, f64, f64) {
    use kurbo::Shape;
    let document = one(kind, Point::new(0.0, 0.0), 120.0);
    let scene = chemuson_render::build(&document);
    let paths: Vec<kurbo::BezPath> = scene
        .nodes
        .iter()
        .flat_map(|node| &node.prims)
        .filter_map(|prim| match prim {
            Prim::Fill { path, .. } => Some(path.clone()),
            _ => None,
        })
        .collect();
    // Área de cada lóbulo por separado y área de la silueta: lo que falta es
    // lo que se solapa. Se mide por muestreo, que para esto basta.
    let box_of = scene.bounds().expect("algo ocupa");
    let (w, h) = (box_of.w, box_of.h);
    let step = w.max(h) / 400.0;
    let (mut covered, mut sum) = (0_u32, 0_u32);
    let mut y = box_of.y;
    while y <= box_of.y + h {
        let mut x = box_of.x;
        while x <= box_of.x + w {
            let inside = paths.iter().filter(|p| p.contains(kurbo::Point::new(x, y))).count();
            if inside > 0 {
                covered += 1;
            }
            sum += inside as u32;
            x += step;
        }
        y += step;
    }
    let cells = (w / step).ceil() * (h / step).ceil();
    let overlap = if sum == 0 { 0.0 } else { 1.0 - f64::from(covered) / f64::from(sum) };
    (paths.len(), overlap, f64::from(covered) / cells)
}

fn main() {
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let mut document = Document::new();
    let mut x = 120.0;
    for kind in KINDS {
        let piece = one(kind, Point::new(x, 220.0), 150.0);
        for annotation in piece.annotations() {
            document.add_annotation(annotation.clone());
        }
        x += 260.0;
    }
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("algo ocupa").grown(30.0);
    let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
        .expect("la imagen");
    std::fs::write(format!("{out}/hibridos.png"), chemuson_render::png::encode(&pixmap, 2.0).expect("png"))
        .expect("escribir");
    println!("{out}/hibridos.png");
    println!("{:<18} {:>7} {:>10} {:>10}", "tipo", "lóbulos", "solape", "relleno");
    for kind in KINDS {
        let (lobes, overlap, fill) = measure(kind);
        println!("{kind:<18} {lobes:>7} {:>9.1} % {:>9.1} %", overlap * 100.0, fill * 100.0);
    }
}
