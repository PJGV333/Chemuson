//! Los lóbulos de un orbital: color, opacidad y desplazamiento.
//!
//! El dibujo sabía pintarlos desde el principio; lo que faltaba era por dónde
//! pedirlos. Aquí se comprueba que lo que se pide llega al dibujo.

use chemuson_document::annotation::{Annotation, AnnotationKind, Orbital};
use chemuson_document::{Document, Point};
use chemuson_render::scene::Prim;

fn with_orbital(styles: serde_json::Value) -> Document {
    let mut d = Document::new();
    d.amend(|d| {
        d.add_annotation(Annotation::new(AnnotationKind::Orbital(Orbital {
            kind: "p".into(),
            anchor0: Point::new(200.0, 200.0),
            anchor1: Point::new(200.0, 260.0),
            stroke_shaded_lobes: None,
            part_styles: styles,
        })));
    });
    d
}

/// Dónde cae la tinta de cada trazo, para ver si un lóbulo se movió.
fn ink(document: &Document) -> Vec<(f64, f64)> {
    chemuson_render::build(document)
        .nodes
        .iter()
        .flat_map(|node| &node.prims)
        .filter_map(|prim| match prim {
            Prim::Stroke { .. } | Prim::Fill { .. } => {
                let b = prim.bounds();
                Some((b.center().x, b.center().y))
            }
            _ => None,
        })
        .collect()
}

#[test]
fn a_lobe_moves_where_it_is_told() {
    let plain = ink(&with_orbital(serde_json::json!({})));
    assert!(!plain.is_empty(), "el orbital no pintó nada");
    let parts = chemuson_render::orbital::parts("p");
    assert!(parts.len() >= 2, "un orbital p tiene dos lóbulos: {parts:?}");

    let moved = ink(&with_orbital(serde_json::json!({ parts[0]: { "offset_x": 40.0 } })));
    assert_eq!(moved.len(), plain.len(), "moverlo cambió el número de trazos");
    let away: Vec<f64> = plain.iter().zip(&moved).map(|((x, _), (u, _))| (u - x).abs()).collect();
    assert!(away.iter().any(|d| *d > 20.0), "ningún lóbulo se movió: {away:?}");
    assert!(away.iter().any(|d| *d < 1.0), "se movió todo el orbital, no un lóbulo: {away:?}");
}

#[test]
fn a_lobe_fades_where_it_is_told() {
    // La tinta de cada lóbulo: un trazo tiene color, un relleno puede ser
    // liso o un degradado, y en el degradado cuenta la parada más opaca.
    let alpha = |styles: serde_json::Value| -> Vec<u8> {
        use chemuson_render::scene::Paint;
        chemuson_render::build(&with_orbital(styles))
            .nodes
            .iter()
            .flat_map(|node| &node.prims)
            .filter_map(|prim| match prim {
                Prim::Stroke { color, .. } => Some(color.a),
                Prim::Fill { paint: Paint::Solid(color), .. } => Some(color.a),
                Prim::Fill { paint: Paint::Radial { stops, .. } | Paint::Linear { stops, .. }, .. } => {
                    stops.iter().map(|(_, color)| color.a).max()
                }
                _ => None,
            })
            .collect()
    };
    let plain = alpha(serde_json::json!({}));
    let parts = chemuson_render::orbital::parts("p");
    let faded = alpha(serde_json::json!({ parts[0]: { "opacity": 0.25 } }));
    assert_eq!(plain.len(), faded.len());
    assert!(plain.iter().all(|a| *a == 255), "el orbital no empieza opaco: {plain:?}");
    assert!(faded.iter().any(|a| *a < 100), "ningún lóbulo se aclaró: {faded:?}");
    assert!(faded.contains(&255), "se aclaró todo el orbital: {faded:?}");
}
