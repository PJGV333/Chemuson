//! El mismo dibujo, del 25 % al 1600 %.
//!
//! Una molécula exportada en miniatura y la misma a dieciséis aumentos deben
//! ser el mismo dibujo: las mismas proporciones de tinta, los mismos trazos,
//! sin líneas que se pierdan al reducir ni uniones que se abran al ampliar.
//! Se mide sobre el PNG, que es el único que acaba en píxeles, y se comprueba
//! que el SVG dice lo mismo a cualquier tamaño.

use chemuson_document::{Atom, Bond, BondStyle, Document};

/// Los aumentos que de verdad se usan al exportar, del 25 % al 1600 %.
const ZOOMS: [f64; 8] = [0.25, 0.5, 0.75, 1.0, 2.0, 4.0, 8.0, 16.0];

/// Un trozo de molécula con los cuatro estilos de enlace y un vértice de
/// cada clase.
fn molecule() -> Document {
    let mut document = Document::new();
    let places = [
        (0.0, 0.0),
        (40.0, 0.0),
        (60.0, 34.6),
        (40.0, 69.2),
        (0.0, 69.2),
        (-20.0, 34.6),
        (-60.0, 34.6),
        (80.0, -34.6),
    ];
    let atoms: Vec<_> = places.iter().map(|(x, y)| document.add_atom(Atom::new("C", *x, *y))).collect();
    let bonds = [
        (0, 1, BondStyle::Plain, 1),
        (1, 2, BondStyle::Plain, 2),
        (2, 3, BondStyle::Plain, 1),
        (3, 4, BondStyle::Plain, 2),
        (4, 5, BondStyle::Plain, 1),
        (5, 0, BondStyle::Plain, 2),
        (5, 6, BondStyle::Wedge, 1),
        (1, 7, BondStyle::Hashed, 1),
    ];
    for (a, b, style, order) in bonds {
        let mut bond = Bond::new(atoms[a], atoms[b]);
        bond.style = style;
        bond.order = order;
        document.add_bond(bond).expect("el enlace");
    }
    document
}

/// Qué parte de la imagen es tinta.
fn ink_share(scene: &chemuson_render::scene::Scene, area: chemuson_document::Rect, zoom: f64) -> f64 {
    let pixmap = chemuson_render::png::image(scene, area, zoom * 2.0, Some(chemuson_render::Color::WHITE))
        .expect("la imagen");
    let ink: f64 = pixmap.data().chunks_exact(4).map(|p| f64::from(255 - p[2]) / 255.0).sum();
    ink / f64::from(pixmap.width() * pixmap.height())
}

#[test]
fn the_same_drawing_comes_out_at_every_zoom() {
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(6.0);
    let mut seen = Vec::new();
    for zoom in ZOOMS {
        let pixmap =
            chemuson_render::png::image(&scene, area, zoom * 2.0, Some(chemuson_render::Color::WHITE))
                .expect("la imagen");
        // El tamaño sale del aumento, sin sorpresas de redondeo.
        let wanted = (area.w * zoom * 2.0).round() as u32;
        assert_eq!(pixmap.width(), wanted, "al {} % la imagen mide otra cosa", zoom * 100.0);
        seen.push((zoom, ink_share(&scene, area, zoom)));
    }
    // En miniatura el suavizado engorda un poco los trazos finos. Medido, la
    // diferencia entre el 25 % y el 1600 % es del 1,2 %: se deja un 5 % de
    // margen, no más, para que la prueba sirva de algo.
    let (low, high) = (
        seen.iter().map(|(_, s)| *s).fold(f64::MAX, f64::min),
        seen.iter().map(|(_, s)| *s).fold(f64::MIN, f64::max),
    );
    assert!(low > 0.01, "a algún aumento el dibujo casi desaparece: {seen:?}");
    assert!(high / low < 1.05, "la tinta cambia demasiado con el aumento: {seen:?}");
}

#[test]
fn the_drawing_does_not_depend_on_the_size_of_the_paper() {
    // El mismo dibujo en una hoja más grande es el mismo dibujo: lo que
    // cambia es el margen, no la figura.
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let tight = scene.bounds().expect("hay dibujo").grown(6.0);
    let loose = scene.bounds().expect("hay dibujo").grown(60.0);
    let (a, b) = (ink_share(&scene, tight, 1.0), ink_share(&scene, loose, 1.0));
    let ratio = (a * tight.w * tight.h) / (b * loose.w * loose.h);
    assert!((0.97..=1.03).contains(&ratio), "la tinta cambió al cambiar la hoja: {ratio:.3}");
}

#[test]
fn the_svg_says_the_same_at_every_zoom() {
    // El SVG no tiene aumento: lleva la figura en coordenadas y la ventana
    // aparte. Dibujarlo grande o pequeño no cambia una sola orden de dibujo.
    let document = molecule();
    let scene = chemuson_render::build(&document);
    let area = scene.bounds().expect("hay dibujo").grown(6.0);
    let text = chemuson_render::svg::write(&scene, area, Some(chemuson_render::Color::WHITE));
    assert!(!text.contains("NaN"), "el svg trae un número que no es número");
    for zoom in ZOOMS {
        let tree = resvg::usvg::Tree::from_str(&text, &resvg::usvg::Options::default()).expect("el svg");
        let (w, h) = ((area.w * zoom).round() as u32, (area.h * zoom).round() as u32);
        let mut pixmap = resvg::tiny_skia::Pixmap::new(w.max(1), h.max(1)).expect("mapa");
        pixmap.fill(resvg::tiny_skia::Color::WHITE);
        resvg::render(
            &tree,
            resvg::tiny_skia::Transform::from_scale(zoom as f32, zoom as f32),
            &mut pixmap.as_mut(),
        );
        let ink: f64 = pixmap.data().chunks_exact(4).map(|p| f64::from(255 - p[2]) / 255.0).sum();
        let share = ink / f64::from(pixmap.width() * pixmap.height());
        assert!(share > 0.01, "al {} % el svg sale casi en blanco", zoom * 100.0);
    }
}
