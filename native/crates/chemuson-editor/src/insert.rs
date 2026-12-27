//! Objetos que se añaden al documento con un clic.

use chemuson_document::{
    Annotation, AnnotationId, AnnotationKind, Arrow, AtomId, Bracket, Document, EnergyDiagram, ImageItem,
    Orbital, Point, Rect, RichText, TextItem, TextStyle, WavyAnchor,
};
use chemuson_render::{diagram, image, orbital, text};
use serde_json::{json, Value};

use crate::angles;
use crate::drawing;
use crate::placement::position;
use crate::tool::Symbol;

/// Estilo de los textos nuevos, tomado de las etiquetas del documento.
pub fn text_style(document: &Document) -> TextStyle {
    let s = document.settings();
    TextStyle {
        family: s.font_family.clone(),
        size_pt: s.font_size,
        bold: s.font_bold,
        italic: s.font_italic,
        underline: s.font_underline,
        ..TextStyle::default()
    }
}

pub fn text_item(pos: Point, content: RichText) -> Annotation {
    Annotation::new(AnnotationKind::Text(TextItem {
        pos,
        rotation: 0.0,
        content,
        width: -1.0,
        source_html: None,
        source_font: None,
    }))
}

/// Texto centrado en un punto.
pub fn centered_text(
    document: &mut Document,
    center: Point,
    content: RichText,
    rotation: f64,
) -> AnnotationId {
    let size = text::layout(&content, -1.0);
    let corner =
        Point::new(center.x - size.width / 2.0, center.y - size.height / 2.0).rotated(center, rotation);
    let mut item = text_item(corner, content);
    if let AnnotationKind::Text(text) = &mut item.kind {
        text.rotation = rotation;
    }
    document.add_annotation(item)
}

pub fn arrow(
    document: &mut Document,
    kind: &str,
    start: Point,
    end: Point,
    curve: Option<f64>,
) -> AnnotationId {
    document.add_annotation(Annotation::new(AnnotationKind::Arrow(Arrow {
        kind: kind.to_owned(),
        start,
        end,
        curve_factor: curve,
        stroke_px: None,
    })))
}

/// Corchetes; los pares se guardan como dos objetos que se pueden mover por separado.
pub fn brackets(document: &mut Document, kind: &str, rect: Rect) -> Vec<AnnotationId> {
    let sides: Vec<&str> = match kind {
        "[]" => vec!["[", "]"],
        "()" => vec!["(", ")"],
        "{}" => vec!["{", "}"],
        other => vec![other],
    };
    document.begin("Añadir corchetes");
    let ids = sides
        .into_iter()
        .map(|kind| {
            document.add_annotation(Annotation::new(AnnotationKind::Bracket(Bracket {
                kind: kind.to_owned(),
                rect,
                padding: 0.0,
                stroke_px: None,
                repeat_label: None,
            })))
        })
        .collect();
    document.commit();
    ids
}

pub fn orbital(document: &mut Document, kind: &str, at: Point) -> AnnotationId {
    let extent = orbital::default_extent(kind, document.settings().bond_length);
    document.add_annotation(Annotation::new(AnnotationKind::Orbital(Orbital {
        kind: kind.to_owned(),
        anchor0: at,
        anchor1: Point::new(at.x, at.y - extent),
        stroke_shaded_lobes: None,
        part_styles: json!({}),
    })))
}

pub fn energy(document: &mut Document, kind: &str, center: Point) -> AnnotationId {
    let (w, h) = diagram::default_size(kind, document.settings().bond_length);
    let preset = diagram::preset_of(kind);
    document.add_annotation(Annotation::new(AnnotationKind::Energy(EnergyDiagram {
        rect: Rect::new(center.x - w / 2.0, center.y - h / 2.0, w, h),
        rotation: 0.0,
        kind: kind.to_owned(),
        slot_count: preset.slots as i64,
        label: (!preset.label.is_empty()).then(|| preset.label.to_owned()),
        label_side: Some(if preset.right { "right" } else { "left" }.into()),
        occupancies: vec!["empty".into(); preset.slots],
        style: json!({}),
        metadata: json!({}),
    })))
}

/// Diagrama compuesto, centrado en un punto.
pub fn composite(document: &mut Document, mut value: Value, center: Point) -> AnnotationId {
    let (w, h) = diagram::natural_size(&value);
    value["x"] = (center.x - w / 2.0).into();
    value["y"] = (center.y - h / 2.0).into();
    value["width"] = w.into();
    value["height"] = h.into();
    value["rotation"] = 0.0.into();
    document.add_annotation(Annotation::new(AnnotationKind::Diagram(value)))
}

/// Imagen a su tamaño natural, reducida si no cabe en `limit`.
pub fn image(
    document: &mut Document,
    data: Vec<u8>,
    mime_type: &str,
    name: Option<String>,
    center: Point,
    limit: (f64, f64),
) -> Option<AnnotationId> {
    let data: std::sync::Arc<[u8]> = data.into();
    let (w, h) = image::natural_size(&data)?;
    let fit = (limit.0 / w).min(limit.1 / h).min(1.0);
    let (w, h) = (w * fit, h * fit);
    Some(document.add_annotation(Annotation::new(AnnotationKind::Image(ImageItem {
        rect: Rect::new(center.x - w / 2.0, center.y - h / 2.0, w, h),
        rotation: 0.0,
        mime_type: mime_type.to_owned(),
        data,
        source_name: name,
    }))))
}

/// Placa de TLC o gel con una muestra de ejemplo por calle.
pub fn plate(document: &mut Document, gel: bool, lanes: usize, corner: Point) -> AnnotationId {
    let lanes = lanes.clamp(1, 24);
    let value = if gel {
        let width = (56.0 * lanes as f64).max(120.0);
        let data: Vec<Value> = (0..lanes)
            .map(|i| json!({"bands": [{"x": 0.0, "y": 90.0 + 22.0 * (i % 5) as f64, "width": 32.0, "height": 7.0, "color": "#ff1e293b", "show_label": true}]}))
            .collect();
        json!({"type": "GelElectrophoresisItem", "lanes": lanes, "width": width, "height": 320.0, "pos": [corner.x, corner.y],
               "show_labels": true, "show_scale": true, "scale_min": 0.0, "scale_max": 1.0, "scale_unit": "Distance", "mass_min_kda": 10.0, "mass_max_kda": 250.0, "lanes_data": data})
    } else {
        let width = (60.0 * lanes as f64).max(100.0);
        let data: Vec<Value> = (0..lanes)
            .map(|i| json!({"spots": [{"x": 0.0, "y": 130.0 - 18.0 * (i % 4) as f64, "width": 18.0, "height": 10.0, "color": "#b30f172a", "show_rf_label": true}]}))
            .collect();
        json!({"type": "TLCPlateItem", "lanes": lanes, "width": width, "height": 220.0, "show_labels": true, "pos": [corner.x, corner.y], "lanes_data": data})
    };
    document.add_annotation(Annotation::new(AnnotationKind::Plate(value)))
}

/// Marca ondulada sobre el enlace más cercano al punto señalado.
pub fn wavy(document: &mut Document, atom: AtomId, p: Point) -> Option<AnnotationId> {
    let graph = document.graph();
    let origin = position(graph, atom)?;
    let bond = graph
        .bonds_of(atom)
        .filter_map(|bond| {
            let other = position(graph, bond.other(atom))?;
            Some((angles::point_to_segment(p, origin, other), bond.id, other))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0));
    let angle = bond.map_or(0.0, |(_, _, other)| (other.y - origin.y).atan2(other.x - origin.x).to_degrees());
    let length = (document.settings().bond_length * 1.5).max(18.0);
    let anchor = WavyAnchor { atom, bond: bond.map(|b| b.1), angle: angle + 90.0, length: Some(length) };
    Some(document.add_annotation(Annotation::new(AnnotationKind::Wavy(anchor))))
}

/// Símbolo electrónico. Cargas y electrones desapareados sobre un átomo
/// cambian la especie; el resto es sólo un signo.
pub fn symbol(
    document: &mut Document,
    symbol: Symbol,
    atom: Option<AtomId>,
    p: Point,
) -> Option<AnnotationId> {
    if let Some(id) = atom {
        let current = document.graph().atom(id)?;
        let (charge, radicals) = (current.charge, current.radical_electrons);
        let species = match symbol {
            Symbol::Radical => Some((charge, (radicals + 1) % 3)),
            Symbol::RadicalCation => Some((charge + 1, 1)),
            Symbol::RadicalAnion => Some((charge - 1, 1)),
            _ => None,
        };
        if let Some((charge, radicals)) = species {
            document.begin("Cambiar especie");
            drawing::set_charge(document, id, charge);
            document.edit_atom(id, |atom| atom.radical_electrons = radicals);
            document.commit();
            return None;
        }
    }
    let mut style = TextStyle { color: "#222222".into(), ..text_style(document) };
    let glyphs = match symbol {
        Symbol::Plus => "+",
        Symbol::Minus => "−",
        Symbol::Radical => "•",
        Symbol::LonePair => "••",
        Symbol::RadicalCation => "•+",
        Symbol::RadicalAnion => "•−",
        Symbol::PartialPlus => "δ+",
        Symbol::PartialMinus => "δ−",
    };
    if symbol == Symbol::LonePair {
        style.size_pt *= 0.85;
    }
    let (mut center, mut rotation) = (p, 0.0);
    if let Some(origin) = atom.and_then(|id| position(document.graph(), id)) {
        // Se coloca en la dirección señalada, a la distancia justa para no
        // tocar la etiqueta.
        let unit = document.settings().bond_length;
        let angle = if origin.distance(p) < 2.0 {
            let id = atom.unwrap_or_default();
            angles::widest_gap(&crate::placement::occupied(document.graph(), id, None))
        } else {
            angles::snap(angles::direction(origin, p), 15.0)
        };
        center = angles::endpoint(origin, angle, unit * if symbol == Symbol::LonePair { 0.32 } else { 0.42 });
        if symbol == Symbol::LonePair {
            rotation = 90.0 - angle;
        }
    }
    Some(centered_text(document, center, RichText::plain(glyphs, style), rotation))
}
