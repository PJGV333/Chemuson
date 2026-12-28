//! Lámina de los heterociclos, para mirar la segunda línea de los dobles.
//!
//! Escribe un PNG, un SVG y un PDF con los diez anillos y, en la consola, la
//! medida de cada doble enlace. Uso: `heterociclos CARPETA`.

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::print::Setup;
use chemuson_document::{Atom, Bond, Document, Point, Rect};
use chemuson_render::scene::Prim;
use kurbo::PathEl;

const RINGS: [(&str, &[&str], &[i32]); 10] = [
    ("benceno", &["C", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("piridina", &["N", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("pirimidina", &["N", "C", "N", "C", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("pirazina", &["N", "C", "C", "N", "C", "C"], &[2, 1, 2, 1, 2, 1]),
    ("piridazina", &["N", "N", "C", "C", "C", "C"], &[1, 2, 1, 2, 1, 2]),
    ("1,3,5-triazina", &["N", "C", "N", "C", "N", "C"], &[2, 1, 2, 1, 2, 1]),
    ("imidazol", &["N", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
    ("pirazol", &["N", "N", "C", "C", "C"], &[1, 2, 1, 2, 1]),
    ("oxazol", &["O", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
    ("tiazol", &["S", "C", "N", "C", "C"], &[1, 2, 1, 2, 1]),
];

/// Los diez anillos en dos filas de cinco, en un solo documento.
fn plate() -> Document {
    let mut document = Document::new();
    for (index, (_, elements, orders)) in RINGS.iter().enumerate() {
        let center = Point::new(140.0 + 200.0 * (index % 5) as f64, 150.0 + 220.0 * (index / 5) as f64);
        let n = elements.len();
        let ids: Vec<_> = elements
            .iter()
            .enumerate()
            .map(|(i, element)| {
                let angle = std::f64::consts::TAU * (i as f64) / n as f64 - std::f64::consts::FRAC_PI_2;
                let atom = Atom::new(*element, center.x + 45.0 * angle.cos(), center.y + 45.0 * angle.sin());
                document.add_atom(atom)
            })
            .collect();
        for (i, order) in orders.iter().enumerate() {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % n]);
            bond.order = *order;
            document.add_bond(bond);
        }
    }
    document
}

fn main() {
    let folder = std::env::args().nth(1).unwrap_or_else(|| ".".to_owned());
    let folder = std::path::PathBuf::from(folder);
    std::fs::create_dir_all(&folder).expect("la carpeta de salida");
    let document = plate();

    // Las medidas, anillo por anillo.
    for (name, elements, orders) in RINGS {
        let mut one = Document::new();
        let n = elements.len();
        let ids: Vec<_> = elements
            .iter()
            .enumerate()
            .map(|(i, element)| {
                let angle = std::f64::consts::TAU * (i as f64) / n as f64 - std::f64::consts::FRAC_PI_2;
                one.add_atom(Atom::new(*element, 200.0 + 40.0 * angle.cos(), 200.0 + 40.0 * angle.sin()))
            })
            .collect();
        for (i, order) in orders.iter().enumerate() {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % n]);
            bond.order = *order;
            one.add_bond(bond);
        }
        let scene = chemuson_render::build(&one);
        let pairs: Vec<(f64, f64)> = scene
            .nodes
            .iter()
            .flat_map(|node| node.prims.iter())
            .filter_map(|prim| {
                let Prim::Stroke { path, .. } = prim else { return None };
                let (mut last, mut lengths) = (None, Vec::new());
                for element in path.elements() {
                    match element {
                        PathEl::MoveTo(p) => last = Some(*p),
                        PathEl::LineTo(p) => {
                            if let Some(from) = last {
                                lengths.push(from.distance(*p));
                            }
                            last = Some(*p);
                        }
                        _ => last = None,
                    }
                }
                (lengths.len() == 2).then(|| (lengths[0], lengths[1]))
            })
            .collect();
        let razones: Vec<String> =
            pairs.iter().map(|(main, second)| format!("{:.2}", second / main)).collect();
        println!("{name:16} razones: {}", razones.join(" "));
    }

    // SVG.
    let scene = chemuson_render::build(&document);
    let area = Rect::new(40.0, 40.0, 1020.0, 500.0);
    let svg = chemuson_render::svg::write(&scene, area, Some(chemuson_render::Color::WHITE));
    std::fs::write(folder.join("heterociclos.svg"), svg).expect("el SVG");

    // PNG de la ventana, con el documento abierto: el lienzo de verdad.
    let temp = std::env::temp_dir().join(format!("chemuson-heterociclos-{}", std::process::id()));
    let folders = Folders { config: temp.join("config"), state: temp.join("estado") };
    let mut h = Harness::new(App::new(folders), 1366.0, 768.0, 2.0);
    h.app.tab_mut().expect("hay pestaña").editor.document = document.clone();
    h.settle();
    std::fs::write(folder.join("heterociclos-lienzo.png"), h.png()).expect("el PNG");

    // PDF, por el mismo camino que la impresión.
    if let Some(pdf) = h.app.print_pdf(Setup::default()) {
        std::fs::write(folder.join("heterociclos.pdf"), pdf).expect("el PDF");
    }
    println!("escrito en {}", folder.display());
}
