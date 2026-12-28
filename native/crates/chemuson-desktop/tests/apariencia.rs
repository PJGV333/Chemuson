//! El aspecto del trazo: perfiles de dibujo que cambian cómo se pinta, no lo
//! que la molécula es.
#![cfg(feature = "rdkit")]

use std::sync::{Mutex, MutexGuard};

use chemuson_desktop::prefs::{Drawing, Pen};
use chemuson_document::{Atom, Bond, BondStyle, Document};
use chemuson_render::{Prim, Scene};

/// El aspecto en uso es de todo el programa: las pruebas van de una en una y
/// lo dejan como estaba.
static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

struct Turn(#[allow(dead_code)] MutexGuard<'static, ()>);

impl Drop for Turn {
    fn drop(&mut self) {
        chemuson_render::use_style(chemuson_render::CLASSIC);
    }
}

fn turn() -> Turn {
    Turn(ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner()))
}

/// Un trozo de molécula con doble enlace y cuña.
fn molecule() -> Document {
    let mut document = Document::new();
    let a = document.add_atom(Atom::new("C", 0.0, 0.0));
    let b = document.add_atom(Atom::new("C", 40.0, 0.0));
    let c = document.add_atom(Atom::new("O", 80.0, 0.0));
    let mut single = Bond::new(a, b);
    single.style = BondStyle::Wedge;
    document.add_bond(single);
    let mut double = Bond::new(b, c);
    double.order = 2;
    document.add_bond(double);
    document
}

/// El trazo más fino que se pinta en una escena.
fn thinnest(scene: &Scene) -> f64 {
    scene
        .nodes
        .iter()
        .flat_map(|node| node.prims.iter())
        .filter_map(|prim| match prim {
            Prim::Stroke { width, .. } => Some(*width),
            _ => None,
        })
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn each_profile_draws_with_its_own_pen() {
    let _turn = turn();
    let document = molecule();
    let mut widths = Vec::new();
    for style in [chemuson_render::PUBLICATION, chemuson_render::CLASSIC, chemuson_render::TEACHING] {
        chemuson_render::use_style(style);
        widths.push(thinnest(&chemuson_render::build(&document)));
    }
    // Publicación < clásico < docencia, que es para lo que están.
    assert!(widths[0] < widths[1], "{widths:?}");
    assert!(widths[1] < widths[2], "{widths:?}");
}

#[test]
fn the_pen_never_touches_the_chemistry() {
    let _turn = turn();
    let document = molecule();
    let before = (
        document.graph().atoms().count(),
        document.graph().bonds().map(|b| (b.order, b.style)).collect::<Vec<_>>(),
        document.revisions().content,
        document.revisions().stereo,
    );
    chemuson_render::use_style(chemuson_render::TEACHING);
    let _ = chemuson_render::build(&document);
    let after = (
        document.graph().atoms().count(),
        document.graph().bonds().map(|b| (b.order, b.style)).collect::<Vec<_>>(),
        document.revisions().content,
        document.revisions().stereo,
    );
    assert_eq!(before, after);
}

#[test]
fn what_the_document_says_about_a_bond_still_rules() {
    let _turn = turn();
    let mut document = molecule();
    // El doble enlace, que se pinta con trazo; la cuña es una figura rellena.
    let bond = document.graph().bonds().find(|b| b.order == 2).expect("hay doble enlace").id;
    document.edit_bond(bond, |b| b.stroke_px = Some(6.0));
    let mut seen = Vec::new();
    for style in [chemuson_render::PUBLICATION, chemuson_render::TEACHING] {
        chemuson_render::use_style(style);
        let scene = chemuson_render::build(&document);
        let widest = scene
            .nodes
            .iter()
            .flat_map(|node| node.prims.iter())
            .filter_map(|prim| match prim {
                Prim::Stroke { width, .. } => Some(*width),
                _ => None,
            })
            .fold(0.0_f64, f64::max);
        seen.push(widest);
    }
    // El enlace que el documento manda dibujar a 6 px se dibuja igual con
    // cualquier perfil: la preferencia no pisa lo que dice el documento.
    assert!((seen[0] - seen[1]).abs() < 1e-9, "{seen:?}");
    assert!(seen[0] >= 6.0, "{seen:?}");
}

#[test]
fn the_pen_reaches_the_exports_too() {
    let _turn = turn();
    let document = molecule();
    let mut widths = Vec::new();
    for style in [chemuson_render::PUBLICATION, chemuson_render::TEACHING] {
        chemuson_render::use_style(style);
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().expect("algo ocupa");
        let svg = chemuson_render::svg::write(&scene, area, None);
        let width = svg
            .split("stroke-width=\"")
            .skip(1)
            .filter_map(|part| part.split('"').next()?.parse::<f64>().ok())
            .fold(f64::INFINITY, f64::min);
        widths.push(width);
        assert!(svg.contains("stroke-linecap=\"round\""), "los remates redondos llegan al SVG");
    }
    assert!(widths[0] < widths[1], "{widths:?}");
}

#[test]
fn a_pen_of_ones_own_starts_from_the_profile_in_use() {
    let _turn = turn();
    // Al pasar a «Personalizado» se parte de lo que hubiera puesto.
    let from = Drawing::of(&chemuson_render::TEACHING);
    assert!((from.stroke - chemuson_render::TEACHING.stroke).abs() < 1e-9);
    // Y lo que no se puede tocar se queda como en el clásico.
    let style = from.style();
    assert!((style.inner_trim - chemuson_render::CLASSIC.inner_trim).abs() < 1e-9);
    assert_eq!(Pen::Custom.style(&from), style);
    assert_eq!(Pen::Classic.style(&from), chemuson_render::CLASSIC);
}

/// Los tres remates y las tres uniones llegan al dibujo exportado, y no se
/// confunden entre sí: el remate es cómo acaba la línea y la unión es cómo
/// se encuentran dos tramos.
#[test]
fn the_three_endings_and_the_three_corners_reach_the_drawing() {
    use chemuson_desktop::prefs::{Corner, Ending};
    let _turn = turn();
    let document = molecule();
    let svg_of = |cap: Ending, join: Corner| {
        let mut pen = Drawing::of(&chemuson_render::CLASSIC);
        pen.cap = cap;
        pen.join = join;
        chemuson_render::use_style(pen.style());
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().expect("algo ocupa");
        chemuson_render::svg::write(&scene, area, None)
    };
    // El redondo es lo que viene puesto y lo que ChemUSON ha dibujado
    // siempre: eso no cambia.
    assert_eq!(Drawing::default().cap, Ending::Round);
    assert_eq!(Drawing::default().join, Corner::Round);
    let round = svg_of(Ending::Round, Corner::Round);
    assert!(round.contains("stroke-linecap=\"round\""), "{round}");
    // El plano no escribe remate, porque es lo que SVG hace sin que se lo
    // digan; y desde luego no escribe el redondo.
    let butt = svg_of(Ending::Butt, Corner::Round);
    assert!(!butt.contains("stroke-linecap"), "{butt}");
    let square = svg_of(Ending::Square, Corner::Round);
    assert!(square.contains("stroke-linecap=\"square\""), "{square}");
    // Las uniones son otra cosa: cambiarlas no toca el remate.
    let bevel = svg_of(Ending::Round, Corner::Bevel);
    assert!(bevel.contains("stroke-linejoin=\"bevel\""), "{bevel}");
    assert!(bevel.contains("stroke-linecap=\"round\""), "el remate sigue siendo el suyo");
    let miter = svg_of(Ending::Round, Corner::Miter);
    assert!(!miter.contains("stroke-linejoin"), "el angular es el de SVG: {miter}");
    assert!(miter.contains("stroke-miterlimit"), "pero con su límite: {miter}");
}

/// Las preferencias de antes sólo decían si el remate era redondo. Lo que
/// alguien eligiera entonces se respeta.
#[test]
fn what_the_old_preferences_said_is_not_lost() {
    let old = r#"{"stroke":2.0,"round_ends":false}"#;
    let pen: Drawing = serde_json::from_str(old).expect("leer");
    assert_eq!(pen.round_ends, Some(false));
    assert_eq!(pen.style().cap, chemuson_render::scene::Cap::Butt, "el remate a escuadra se conserva");
    // Y lo que se guarda ahora ya no lleva aquella clave.
    let written = serde_json::to_string(&pen).expect("escribir");
    assert!(!written.contains("round_ends"), "{written}");
    assert!(written.contains("\"cap\""), "{written}");
}
