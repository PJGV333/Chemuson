use std::path::{Path, PathBuf};

use chemuson_document::{
    load_file, Annotation, AnnotationKind, Atom, Bond, BondStyle, Document, Orbital, Point, Rect, RichText,
    TextItem, TextStyle,
};
use chemuson_render::raster::View;
use chemuson_render::{build, pdf, png, svg, Color, ObjectRef, Prim, Scene, EDITORIAL};

fn fixtures() -> Vec<PathBuf> {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures");
    let mut files: Vec<PathBuf> = std::fs::read_dir(folder)
        .unwrap()
        .filter_map(|entry| Some(entry.ok()?.path()))
        .filter(|path| path.extension().is_some_and(|e| e == "cmsn"))
        .collect();
    files.sort();
    assert!(files.len() >= 8);
    files
}

fn chain(style: BondStyle, label: &str) -> (Document, u64) {
    let mut document = Document::new();
    let a = document.add_atom(Atom::new("C", 0.0, 0.0));
    let b = document.add_atom(Atom::new(label, 40.0, 0.0));
    let mut bond = Bond::new(a, b);
    bond.style = style;
    let id = document.add_bond(bond).unwrap();
    (document, id as u64)
}

fn ink(scene: &Scene, object: impl Fn(ObjectRef) -> bool) -> kurbo::Rect {
    scene
        .nodes
        .iter()
        .filter(|node| object(node.object))
        .flat_map(|node| &node.prims)
        .map(Prim::bounds)
        .reduce(|a, b| a.union(b))
        .unwrap()
}

#[test]
fn historic_documents_draw_every_bond_with_finite_geometry() {
    for path in fixtures() {
        let document = load_file(&path).unwrap();
        let scene = build(&document);
        let bonds = scene.nodes.iter().filter(|n| matches!(n.object, ObjectRef::Bond(_))).count();
        assert_eq!(bonds, document.graph().bonds().count(), "{}", path.display());
        for node in &scene.nodes {
            let b = node.bounds;
            assert!(
                [b.x, b.y, b.w, b.h].iter().all(|v| v.is_finite()),
                "{} {:?}",
                path.display(),
                node.object
            );
        }
    }
}

#[test]
fn bonds_stop_at_the_same_gap_from_any_label() {
    for style in
        [BondStyle::Plain, BondStyle::Wedge, BondStyle::Hashed, BondStyle::Bold, BondStyle::Coordination]
    {
        for label in ["O", "N", "Br", "CO2Et", "S"] {
            let (document, _) = chain(style, label);
            let scene = build(&document);
            let bond = ink(&scene, |o| matches!(o, ObjectRef::Bond(_)));
            let text = ink(&scene, |o| matches!(o, ObjectRef::Atom(_)));
            // `bounds` ensancha el trazo por los cuatro lados, pero un
            // trazo recto termina a escuadra: por el extremo no asoma nada, y
            // el hueco de verdad es media pluma mayor que el que mide la caja.
            let butt = matches!(style, BondStyle::Plain | BondStyle::Bold);
            let slack = if butt { EDITORIAL.bond_width(&Bond::new(1, 2)) } else { 0.0 };
            let width = if style == BondStyle::Bold { (slack * 2.2).max(slack + 1.0) } else { slack };
            let gap = text.x0 - bond.x1 + width / 2.0;
            assert!((1.0..=5.5).contains(&gap), "{style:?} {label}: {gap}");
        }
    }
}

#[test]
fn isotopes_charges_and_radicals_are_visible() {
    let mut document = Document::new();
    let id = document.add_atom(Atom::new("C", 0.0, 0.0));
    let widths: Vec<f64> = [(None, 0, 0), (Some(13), 0, 0), (Some(13), 1, 0), (Some(13), 1, 1)]
        .into_iter()
        .map(|(isotope, charge, radicals)| {
            document.edit_atom(id, |atom| {
                atom.is_explicit = true;
                atom.isotope = isotope;
                atom.charge = charge;
                atom.radical_electrons = radicals;
            });
            build(&document).nodes.iter().flat_map(|n| &n.prims).count() as f64
        })
        .collect();
    assert!(widths.windows(2).all(|w| w[0] < w[1]), "{widths:?}");
}

#[test]
fn wedge_widens_towards_its_second_atom() {
    let (document, _) = chain(BondStyle::Wedge, "C");
    let scene = build(&document);
    let Prim::Fill { path, .. } = &scene.nodes[0].prims[0] else { panic!("la cuña es un relleno") };
    let width = |x: f64| {
        let hits: Vec<f64> = path
            .segments()
            .flat_map(|s| s.intersect_line(kurbo::Line::new((x, -50.0), (x, 50.0))))
            .map(|h| h.line_t)
            .collect();
        100.0 * (hits.iter().copied().fold(0.0, f64::max) - hits.iter().copied().fold(1.0, f64::min))
    };
    assert!(width(5.0) < width(20.0) && width(20.0) < width(35.0));
    assert!(width(38.0) > 7.0);
}

#[test]
fn a_ring_double_bond_keeps_its_second_line_inside() {
    let mut document = Document::new();
    let corner = |i: usize| {
        let angle = (60.0 * i as f64).to_radians();
        Point::new(40.0 * angle.cos(), 40.0 * angle.sin())
    };
    let atoms: Vec<_> = (0..6).map(|i| document.add_atom(Atom::new("C", corner(i).x, corner(i).y))).collect();
    for i in 0..6 {
        document.add_bond(Bond { order: 1 + (i as i32 % 2), ..Bond::new(atoms[i], atoms[(i + 1) % 6]) });
    }
    let mut doubles = 0;
    for node in &build(&document).nodes {
        for prim in &node.prims {
            let Prim::Stroke { path, .. } = prim else { continue };
            let middle = |s: kurbo::PathSeg| kurbo::ParamCurve::eval(&s, 0.5).to_vec2().hypot();
            let lines: Vec<f64> = path.segments().map(middle).collect();
            assert!(lines.iter().all(|distance| *distance < 34.8), "{lines:?}");
            doubles += usize::from(lines.len() == 2);
        }
    }
    assert_eq!(doubles, 3);
}

fn sample() -> Document {
    let mut document = load_file(&fixtures()[0]).unwrap();
    let style = TextStyle { size_pt: 12.0, ..TextStyle::default() };
    let text = TextItem {
        pos: Point::new(20.0, 20.0),
        rotation: 20.0,
        content: RichText::plain("", style).from_markup("H_{2}SO_{4}, Δ α→β"),
        width: -1.0,
        source_html: None,
        source_font: None,
    };
    document.add_annotation(Annotation::new(AnnotationKind::Text(text)));
    let orbital = Orbital {
        kind: "p_shaded".into(),
        anchor0: Point::new(0.0, -40.0),
        anchor1: Point::new(0.0, -80.0),
        stroke_shaded_lobes: None,
        part_styles: serde_json::Value::Null,
    };
    let mut orbital = Annotation::new(AnnotationKind::Orbital(orbital));
    orbital.opacity = Some(0.5);
    document.add_annotation(orbital);
    document
}

#[test]
fn svg_and_screen_show_the_same_drawing() {
    let scene = build(&sample());
    let area = scene.bounds().unwrap().grown(5.0);
    let text = svg::write(&scene, area, Some(Color::WHITE));
    assert!(!text.contains("NaN") && !text.contains("<text"));
    let tree = resvg::usvg::Tree::from_str(&text, &resvg::usvg::Options::default()).unwrap();
    let direct = png::image(&scene, area, 2.0, Some(Color::WHITE)).unwrap();
    let mut other = resvg::tiny_skia::Pixmap::new(direct.width(), direct.height()).unwrap();
    resvg::render(&tree, resvg::tiny_skia::Transform::from_scale(2.0, 2.0), &mut other.as_mut());
    let different = direct.data().iter().zip(other.data()).filter(|(a, b)| a.abs_diff(**b) > 60).count();
    assert!(different * 1000 < direct.data().len() * 2, "{different} de {}", direct.data().len());
}

#[test]
fn pdf_offsets_point_to_their_objects() {
    let scene = build(&sample());
    let area = scene.bounds().unwrap();
    let data = pdf::write(&scene, &[pdf::Page::fitted(area), pdf::Page::fitted(area)], None, "Síntesis");
    let text: Vec<u8> = data.clone();
    let find = |needle: &[u8]| text.windows(needle.len()).rposition(|w| w == needle).unwrap();
    let table = std::str::from_utf8(&data[find(b"\nxref\n") + 1..]).unwrap();
    let entries: Vec<usize> =
        table.lines().filter(|l| l.ends_with(" n ")).map(|l| l[..10].parse().unwrap()).collect();
    assert!(entries.len() > 6);
    for (index, offset) in entries.iter().enumerate() {
        let expected = format!("{} 0 obj", index + 1);
        assert_eq!(&data[*offset..*offset + expected.len()], expected.as_bytes());
    }
}

#[test]
fn view_round_trips_and_export_size_is_limited() {
    let view = View { origin: Point::new(-30.0, 12.5), scale: 1.75 };
    let p = Point::new(101.0, -7.0);
    assert!(view.to_scene(view.to_screen(p)).distance(p) < 1e-9);
    let scale = png::fitting_scale(Rect::new(0.0, 0.0, 20_000.0, 20_000.0), 10.0);
    assert!((20_000.0 * scale).powi(2) <= png::MAX_PIXELS * 1.001);
}
