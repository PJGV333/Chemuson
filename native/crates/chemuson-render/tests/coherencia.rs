//! El mismo dibujo salga por donde salga.
//!
//! El lienzo, el PNG, el SVG, el PDF y el portapapeles beben todos de la
//! misma escena, pero cada uno la pinta con su propio código. Esta prueba
//! comprueba que lo que pintan es lo mismo: la tinta ocupa el mismo sitio,
//! con el mismo tamaño, en la misma proporción, a los aumentos que se usan
//! de verdad.
//!
//! Para mirarlo con los ojos —que es lo que pide el criterio editorial— se
//! puede pedir que deje las imágenes: `COHERENCIA=/ruta/carpeta`.

use chemuson_document::{Atom, Bond, BondStyle, Document, Rect};
use chemuson_render::scene::Scene;

/// Los aumentos de verdad: miniatura, pantalla y lupa.
const ZOOMS: [f64; 3] = [0.5, 1.0, 3.0];

/// Un trozo de molécula con los cuatro estilos de enlace, un enlace doble y
/// dos heteroátomos, que son los que llevan rótulo.
fn molecule() -> Document {
    let mut document = Document::new();
    let places =
        [(0.0, 0.0), (40.0, 0.0), (60.0, 34.6), (40.0, 69.2), (0.0, 69.2), (-20.0, 34.6), (80.0, -34.6)];
    let elements = ["C", "C", "C", "O", "C", "N", "C"];
    let atoms: Vec<_> = places
        .iter()
        .zip(elements)
        .map(|((x, y), element)| document.add_atom(Atom::new(element, *x, *y)))
        .collect();
    let bonds = [
        (0, 1, BondStyle::Plain, 1),
        (1, 2, BondStyle::Plain, 2),
        (2, 3, BondStyle::Wedge, 1),
        (3, 4, BondStyle::Plain, 1),
        (4, 5, BondStyle::Hashed, 1),
        (5, 0, BondStyle::Bold, 1),
        (1, 6, BondStyle::Plain, 1),
    ];
    for (a, b, style, order) in bonds {
        let mut bond = Bond::new(atoms[a], atoms[b]);
        bond.style = style;
        bond.order = order;
        document.add_bond(bond).expect("el enlace");
    }
    document
}

/// Lo que ocupa la tinta de una imagen: su caja y qué parte de la hoja cubre.
struct Ink {
    box_of: (f64, f64, f64, f64),
    share: f64,
}

fn measure(data: &[u8], w: u32, h: u32) -> Ink {
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    let mut sum = 0.0;
    for (index, pixel) in data.chunks_exact(4).enumerate() {
        // El azul distingue la tinta del papel con cualquier color de átomo.
        let ink = f64::from(255 - pixel[2]) / 255.0;
        sum += ink;
        if ink > 0.3 {
            let (x, y) = ((index as u32 % w) as f64, (index as u32 / w) as f64);
            (x0, y0, x1, y1) = (x0.min(x), y0.min(y), x1.max(x), y1.max(y));
        }
    }
    Ink { box_of: (x0, y0, x1, y1), share: sum / f64::from(w * h) }
}

fn keep(name: &str, bytes: &[u8]) {
    if let Some(folder) = std::env::var_os("COHERENCIA") {
        let folder = std::path::PathBuf::from(folder);
        _ = std::fs::create_dir_all(&folder);
        _ = std::fs::write(folder.join(name), bytes);
    }
}

fn from_raster(scene: &Scene, area: Rect, zoom: f64, name: &str) -> Ink {
    let pixmap = chemuson_render::png::image(scene, area, zoom, Some(chemuson_render::Color::WHITE))
        .expect("la imagen");
    keep(name, &pixmap.encode_png().expect("el png"));
    measure(pixmap.data(), pixmap.width(), pixmap.height())
}

fn from_svg(scene: &Scene, area: Rect, zoom: f64, name: &str) -> Ink {
    let text = chemuson_render::svg::write(scene, area, Some(chemuson_render::Color::WHITE));
    keep(&name.replace(".png", ".svg"), text.as_bytes());
    let tree = resvg::usvg::Tree::from_str(&text, &resvg::usvg::Options::default()).expect("el svg");
    let (w, h) = ((area.w * zoom).round() as u32, (area.h * zoom).round() as u32);
    let mut pixmap = resvg::tiny_skia::Pixmap::new(w.max(1), h.max(1)).expect("mapa");
    pixmap.fill(resvg::tiny_skia::Color::WHITE);
    resvg::render(
        &tree,
        resvg::tiny_skia::Transform::from_scale(zoom as f32, zoom as f32),
        &mut pixmap.as_mut(),
    );
    keep(name, &pixmap.encode_png().expect("el png"));
    measure(pixmap.data(), pixmap.width(), pixmap.height())
}

#[test]
fn the_png_and_the_svg_draw_the_same_thing() {
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(6.0);
    for zoom in ZOOMS {
        let tag = (zoom * 100.0) as u32;
        let raster = from_raster(&scene, area, zoom, &format!("png-{tag}.png"));
        let vector = from_svg(&scene, area, zoom, &format!("svg-{tag}.png"));

        // La tinta empieza y acaba en el mismo sitio, con un píxel de margen
        // por el suavizado de cada rasterizador.
        let margin = 1.0 + zoom;
        for (a, b, side) in [
            (raster.box_of.0, vector.box_of.0, "izquierda"),
            (raster.box_of.1, vector.box_of.1, "arriba"),
            (raster.box_of.2, vector.box_of.2, "derecha"),
            (raster.box_of.3, vector.box_of.3, "abajo"),
        ] {
            assert!(
                (a - b).abs() <= margin,
                "al {tag} % el png y el svg no empiezan igual por la {side}: {a} y {b}"
            );
        }

        // Y cubren la hoja en una proporción parecida. El rasterizador propio
        // y resvg no suavizan igual, así que se admite un 15 %; sirve para
        // ver si a uno le falta un trazo entero, que es de lo que se trata.
        let ratio = raster.share / vector.share;
        assert!(
            (0.85..=1.15).contains(&ratio),
            "al {tag} % el png pone {:.4} de tinta y el svg {:.4}",
            raster.share,
            vector.share
        );
    }
}

/// Lo que llevan dentro los flujos comprimidos del PDF, todo seguido.
fn streams(bytes: &[u8]) -> String {
    let mut out = String::new();
    let mut rest = bytes;
    while let Some(start) = find(rest, b"stream\n") {
        let body = &rest[start + 7..];
        let end = find(body, b"\nendstream").unwrap_or(body.len());
        out.push_str(&String::from_utf8_lossy(
            &miniz_oxide::inflate::decompress_to_vec_zlib(&body[..end]).unwrap_or_default(),
        ));
        out.push('\n');
        rest = &body[end.min(body.len())..];
    }
    out
}

fn find(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|window| window == needle)
}

#[test]
fn the_pdf_puts_the_drawing_where_it_says() {
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(6.0);
    let page = chemuson_render::pdf::Page {
        width: area.w + 40.0,
        height: area.h + 40.0,
        area,
        left: 20.0,
        top: 20.0,
        scale: 1.0,
    };
    let bytes = chemuson_render::pdf::write(&scene, &[page], Some(chemuson_render::Color::WHITE), "Prueba");
    keep("dibujo.pdf", &bytes);

    assert!(bytes.starts_with(b"%PDF-"), "no parece un PDF");
    assert!(bytes.ends_with(b"%%EOF\n") || bytes.ends_with(b"%%EOF"), "el PDF no está cerrado");
    let text = String::from_utf8_lossy(&bytes);
    let media = text
        .split_once("/MediaBox [")
        .and_then(|(_, rest)| rest.split_once(']'))
        .map(|(inside, _)| inside.to_owned())
        .expect("el PDF no dice el tamaño del papel");
    let corners: Vec<f64> = media.split_whitespace().filter_map(|n| n.parse().ok()).collect();
    assert_eq!(corners.len(), 4, "el papel del PDF no son cuatro números: «{media}»");
    for (got, want) in corners.iter().zip([0.0, 0.0, page.width, page.height]) {
        assert!((got - want).abs() < 0.01, "el papel del PDF es «{media}» y se pidió {want}");
    }
    assert!(!text.contains("NaN"), "el PDF trae un número que no es número");
    // Una página, y con dibujo dentro: los flujos van comprimidos, así que
    // hay que abrirlos para verlo.
    assert_eq!(text.matches("/Type /Page /Parent").count(), 1, "el PDF no tiene una página");
    let ops = streams(&bytes);
    let painted = ops.matches(" m\n").count() + ops.matches(" l\n").count();
    assert!(painted > 40, "el PDF sólo trae {painted} trazos: está casi vacío");
    for operator in ["re", "f\n", "W n"] {
        assert!(ops.contains(operator), "al PDF le falta el operador «{operator}»");
    }
}

#[test]
fn the_metafile_says_the_same_size_as_the_rest() {
    // El EMF es el que va a Office, y es el único que no se puede mirar
    // desde aquí. Al menos su cabecera tiene que decir el mismo papel que
    // los demás, y detrás tiene que haber dibujo.
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(6.0);
    let bytes = chemuson_render::emf::write(&scene, area);
    keep("dibujo.emf", &bytes);

    let word = |at: usize| i32::from_le_bytes(bytes[at..at + 4].try_into().expect("cuatro bytes"));
    assert_eq!(word(0), 1, "el EMF no empieza por su cabecera");
    assert_eq!(word(4), 108, "la cabecera del EMF no mide lo que debe");
    assert_eq!(word(40), 0x464d_4520, "al EMF le falta la firma « EMF»");
    assert_eq!(word(16), area.w.round() as i32 - 1, "el EMF no es tan ancho como el dibujo");
    assert_eq!(word(20), area.h.round() as i32 - 1, "el EMF no es tan alto como el dibujo");
    assert_eq!(word(48), bytes.len() as i32, "el EMF dice que pesa otra cosa");
    assert!(word(52) > 20, "el EMF sólo trae {} objetos: está casi vacío", word(52));
    assert!(bytes.len() > 108 + 2_000, "el EMF pesa {} bytes: está casi vacío", bytes.len());
}
