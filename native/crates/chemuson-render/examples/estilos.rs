//! `estilos <carpeta> [escala]`
//!
//! Un enlace de cada clase, solo y de cerca, para mirar el trazo: el grosor,
//! el remate, el reparto de las rayas, la forma de la cuña. Una imagen por
//! estilo y por orden de enlace, con el nombre del caso en el archivo.

use chemuson_document::{Atom, Bond, BondStyle, Document, Point, Rect};
use chemuson_render::raster::{render, View};

fn case(style: BondStyle, order: i32, aromatic: bool) -> Document {
    let mut document = Document::new();
    let a = document.add_atom(Atom::new("C", 0.0, 0.0));
    let b = document.add_atom(Atom::new("C", 60.0, 0.0));
    let mut bond = Bond::new(a, b);
    bond.style = style;
    bond.order = order;
    bond.is_aromatic = aromatic;
    document.add_bond(bond).expect("el enlace");
    document
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let folder = std::path::PathBuf::from(args.first().expect("hace falta la carpeta"));
    let scale: f64 = args.get(1).map_or(10.0, |s| s.parse().expect("escala"));
    std::fs::create_dir_all(&folder).expect("la carpeta");

    let mut cases: Vec<(String, Document)> = Vec::new();
    for style in BondStyle::ALL {
        for order in [1i32, 2, 3] {
            // Sólo el trazo liso y el grueso dibujan enlaces múltiples; los
            // demás estilos son de uno solo y repetirlos no diría nada.
            if order > 1 && !matches!(style, BondStyle::Plain | BondStyle::Bold) {
                continue;
            }
            let name = format!("{}-orden-{order}", style.name().to_lowercase().replace(' ', "-"));
            cases.push((name, case(style, order, false)));
        }
    }
    cases.push(("aromatico".into(), case(BondStyle::Plain, 1, true)));

    for (name, document) in &cases {
        let scene = chemuson_render::build(document);
        let area = Rect::new(-14.0, -20.0, 88.0, 40.0);
        let view = View { origin: Point::new(area.x, area.y), scale };
        let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
        let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
        let data = chemuson_render::png::encode(&pixmap, scale).expect("el png");
        std::fs::write(folder.join(format!("{name}.png")), data).expect("escribir");
    }
    println!("{} estilos en {}", cases.len(), folder.display());
}
