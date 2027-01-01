//! Formato `.cmsn`, compatible con la aplicación histórica en los dos sentidos.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use base64::engine::general_purpose::STANDARD;
use base64::Engine;
use serde_json::{json, Map, Value};

use crate::annotation::*;
use crate::document::{Document, StereoState};
use crate::graph::{Atom, AtomId, Bond, BondStereo, BondStyle, MolGraph};
use crate::numbering::Mark;
use crate::relation::Relation;
use crate::richtext::{apply_qfont, normalize_color, qfont_string, RichText, TextStyle};
use crate::settings::Settings;
use crate::stereo::legacy_reviews;

const VERSION: &str = "0.1.0";
const STEREO_CONVENTION: &str = "chemuson_qt_y_down_v1";
const EZ_CONVENTION: &str = "chemuson_ez_declared_v1";
/// Ningún documento real se acerca; evita agotar la memoria con un archivo dañado.
const MAX_FILE_BYTES: u64 = 512 << 20;

#[derive(Debug)]
pub enum LoadError {
    Io(std::io::Error),
    TooLarge(u64),
    Json(serde_json::Error),
    /// El JSON es correcto, pero no es un documento de ChemUSON.
    NotADocument,
    Invalid(String),
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "No se pudo leer el archivo: {error}"),
            Self::TooLarge(bytes) => write!(f, "El archivo ocupa {} MiB, más de lo admitido.", bytes >> 20),
            Self::Json(error) if error.is_eof() => {
                write!(f, "El archivo está incompleto: termina en la línea {}.", error.line())
            }
            Self::Json(error) => {
                write!(f, "El archivo está dañado (línea {}, columna {}).", error.line(), error.column())
            }
            Self::NotADocument => write!(f, "El archivo no es un documento de ChemUSON."),
            Self::Invalid(detail) => write!(f, "El documento contiene datos no válidos: {detail}"),
        }
    }
}

impl std::error::Error for LoadError {}

pub fn load_file(path: &Path) -> Result<Document, LoadError> {
    let size = std::fs::metadata(path).map_err(LoadError::Io)?.len();
    if size > MAX_FILE_BYTES {
        return Err(LoadError::TooLarge(size));
    }
    from_slice(&std::fs::read(path).map_err(LoadError::Io)?)
}

pub fn from_slice(bytes: &[u8]) -> Result<Document, LoadError> {
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
    from_value(serde_json::from_slice(bytes).map_err(LoadError::Json)?)
}

/// Escribe el documento en un archivo temporal y lo renombra: una
/// interrupción nunca deja a medias el archivo anterior.
pub fn save_file(path: &Path, document: &Document) -> std::io::Result<()> {
    write_atomic(path, to_string(document).as_bytes())
}

pub fn write_atomic(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    // Se sigue el enlace simbólico para no sustituirlo por un archivo normal.
    let target: PathBuf = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_owned());
    let name = target.file_name().ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidInput, "falta el nombre del archivo")
    })?;
    let mut temporary = name.to_owned();
    temporary.push(format!(".{}.tmp", std::process::id()));
    let temporary = target.with_file_name(temporary);
    let result = (|| {
        let mut file = std::fs::File::create(&temporary)?;
        file.write_all(bytes)?;
        file.sync_all()?;
        if let Ok(metadata) = std::fs::metadata(&target) {
            _ = file.set_permissions(metadata.permissions());
        }
        drop(file);
        std::fs::rename(&temporary, &target)
    })();
    if result.is_err() {
        _ = std::fs::remove_file(&temporary);
    }
    result
}

pub fn to_string(document: &Document) -> String {
    let mut out = Vec::new();
    let formatter = serde_json::ser::PrettyFormatter::with_indent(b"  ");
    let mut serializer = serde_json::Serializer::with_formatter(&mut out, formatter);
    serde::Serialize::serialize(&to_value(document), &mut serializer).expect("un Value siempre se serializa");
    String::from_utf8(out).expect("JSON es UTF-8")
}

fn atom_value(atom: &Atom) -> Value {
    let mut value = serde_json::to_value(atom).unwrap_or(Value::Null);
    value["formal_charge"] = atom.charge.into();
    value
}

fn bond_value(bond: &Bond) -> Value {
    let mut value = serde_json::to_value(bond).unwrap_or(Value::Null);
    value["type"] = bond.style.name().into();
    value
}

fn point_value(p: Point) -> Value {
    json!({"x": p.x, "y": p.y})
}

fn annotation_value(annotation: &Annotation) -> (&'static str, Value) {
    let (list, mut value) = match &annotation.kind {
        AnnotationKind::Arrow(a) => (
            "arrows",
            json!({"kind": a.kind, "start": point_value(a.start), "end": point_value(a.end),
                   "curve_factor": a.curve_factor, "stroke_px": a.stroke_px}),
        ),
        AnnotationKind::Bracket(b) => (
            "brackets",
            json!({"kind": b.kind, "rect": {"x": b.rect.x, "y": b.rect.y, "w": b.rect.w, "h": b.rect.h},
                   "padding": b.padding, "stroke_px": b.stroke_px, "repeat_label": b.repeat_label}),
        ),
        AnnotationKind::Text(t) => {
            let base = &t.content.base;
            let html = t.source_html.clone().unwrap_or_else(|| t.content.to_html());
            let font = t.source_font.clone().unwrap_or_else(|| qfont_string(base));
            (
                "text_items",
                json!({"text": t.content.text(), "html": html, "x": t.pos.x, "y": t.pos.y, "rotation": t.rotation,
                       "font": font, "color": base.color, "text_width": t.width}),
            )
        }
        AnnotationKind::Image(i) => (
            "images",
            json!({"x": i.rect.x, "y": i.rect.y, "width": i.rect.w, "height": i.rect.h, "rotation": i.rotation,
                   "z": annotation.z, "mime_type": i.mime_type, "data_b64": STANDARD.encode(&i.data),
                   "source_name": i.source_name}),
        ),
        AnnotationKind::Energy(e) => (
            "energy_diagrams",
            json!({"x": e.rect.x, "y": e.rect.y, "width": e.rect.w, "height": e.rect.h, "rotation": e.rotation,
                   "z": annotation.z, "kind": e.kind, "slot_count": e.slot_count, "label": e.label,
                   "label_side": e.label_side, "occupancies": e.occupancies, "style_payload": e.style,
                   "metadata": e.metadata}),
        ),
        AnnotationKind::Orbital(o) => (
            "orbitals",
            json!({"kind": o.kind, "anchor0": point_value(o.anchor0), "anchor1": point_value(o.anchor1),
                   "stroke_shaded_lobes": o.stroke_shaded_lobes, "part_styles": o.part_styles, "z": annotation.z}),
        ),
        AnnotationKind::Wavy(w) => (
            "wavy_anchors",
            json!({"anchor_id": w.atom, "angle": w.angle, "length": w.length.unwrap_or(24.0), "bond_id": w.bond}),
        ),
        AnnotationKind::Diagram(payload) => {
            let mut payload = payload.clone();
            payload["z"] = annotation.z.into();
            ("semantic_diagrams", payload)
        }
        // Las placas no guardan opacidad en el formato histórico.
        AnnotationKind::Plate(payload) => return ("plates", payload.clone()),
    };
    value["opacity"] = annotation.opacity.into();
    if let Some(object) = value.as_object_mut() {
        for (key, extra) in &annotation.extra {
            object.entry(key.clone()).or_insert_with(|| extra.clone());
        }
    }
    (list, value)
}

pub fn to_value(document: &Document) -> Value {
    let graph = document.graph();
    let mut model = document.extra_model.clone();
    model.insert("atoms".into(), graph.atoms().map(atom_value).collect());
    model.insert("bonds".into(), graph.bonds().map(bond_value).collect());
    model.insert("_next_atom_id".into(), graph.next_atom_id.into());
    model.insert("_next_bond_id".into(), graph.next_bond_id.into());

    let mut annotations = document.extra_annotations.clone();
    for list in [
        "arrows",
        "brackets",
        "energy_diagrams",
        "semantic_diagrams",
        "orbitals",
        "images",
        "text_items",
        "wavy_anchors",
        "plates",
    ] {
        annotations.insert(list.into(), json!([]));
    }
    for annotation in document.annotations() {
        let (list, value) = annotation_value(annotation);
        annotations[list].as_array_mut().expect("creada arriba").push(value);
    }
    let mut canvas = document.extra_canvas.clone();
    canvas.insert("settings".into(), serde_json::to_value(document.settings()).unwrap_or_default());
    canvas.insert("annotations".into(), annotations.into());
    let anchors: Map<String, Value> =
        document.label_anchors().iter().map(|(id, anchor)| (id.to_string(), anchor.clone().into())).collect();
    canvas.insert("label_anchors".into(), anchors.into());
    let numbers: Map<String, Value> =
        document.atom_numbers().iter().map(|(id, text)| (id.to_string(), text.clone().into())).collect();
    if !numbers.is_empty() {
        canvas.insert("atom_numbers".into(), numbers.into());
    }
    // La cifra va en texto: un número de JSON no guarda sesenta y cuatro bits en todas partes.
    let marks: Map<String, Value> = document
        .number_marks()
        .iter()
        .map(|(id, mark)| (id.to_string(), serde_json::json!([mark.level, format!("{:016x}", mark.of)])))
        .collect();
    if !marks.is_empty() {
        canvas.insert("atom_number_marks".into(), marks.into());
    }
    if let Some(geometry) = document.geometry3d() {
        canvas.insert("geometry3d".into(), geometry.clone());
    }

    let mut root = document.extra_root.clone();
    let relations: Vec<Value> = document
        .relations()
        .iter()
        .map(|one| serde_json::json!({"kind": one.kind.name(), "members": one.members}))
        .collect();
    if !relations.is_empty() {
        root.insert("component_relations".into(), relations.into());
    }
    root.insert("application".into(), "Chemuson".into());
    root.insert("version".into(), VERSION.into());
    root.insert("model".into(), model.into());
    root.insert("canvas".into(), canvas.into());
    let stereo = document.stereo();
    if stereo.pending_reviews.is_empty() && stereo.contradictions.is_empty() && stereo.convention_current {
        root.insert("stereo_convention".into(), STEREO_CONVENTION.into());
    }
    if !stereo.pending_reviews.is_empty() {
        root.insert("stereo_pending".into(), stereo.pending_reviews.clone().into());
    }
    if !stereo.contradictions.is_empty() {
        root.insert("stereo_pending_contradictions".into(), stereo.contradictions.clone().into());
    }
    // Sin revisar aún los dobles enlaces, el documento sigue siendo ambiguo.
    if !stereo.needs_ez_scan {
        root.insert("stereo_ez_convention".into(), EZ_CONVENTION.into());
        if !stereo.pending_ez.is_empty() {
            root.insert(
                "stereo_pending_ez".into(),
                stereo.pending_ez.iter().copied().collect::<Vec<_>>().into(),
            );
        }
    }
    root.into()
}

fn take_array(object: &mut Map<String, Value>, key: &str) -> Vec<Value> {
    match object.remove(key) {
        Some(Value::Array(list)) => list,
        _ => Vec::new(),
    }
}

fn take_object(object: &mut Map<String, Value>, key: &str) -> Map<String, Value> {
    match object.remove(key) {
        Some(Value::Object(map)) => map,
        _ => Map::new(),
    }
}

/// Quita los valores nulos y los de tipo inesperado que tienen valor por
/// defecto: un campo opcional dañado no impide abrir el resto del documento.
fn lenient<T: serde::de::DeserializeOwned>(
    mut object: Map<String, Value>,
    required: &[&str],
) -> Result<T, String> {
    match serde_json::from_value(Value::Object(object.clone())) {
        Ok(value) => return Ok(value),
        Err(error) if required.iter().any(|key| !object.contains_key(*key)) => return Err(error.to_string()),
        Err(_) => {}
    }
    let keys: Vec<String> = object.keys().filter(|k| !required.contains(&k.as_str())).cloned().collect();
    // Se añaden los campos de uno en uno y se descarta el que falle.
    let mut accepted: Map<String, Value> = Map::new();
    for key in required {
        if let Some(value) = object.remove(*key) {
            accepted.insert((*key).into(), value);
        }
    }
    let mut result: T = serde_json::from_value(Value::Object(accepted.clone())).map_err(|e| e.to_string())?;
    for key in keys {
        let mut trial = accepted.clone();
        trial.insert(key.clone(), object.remove(&key).expect("sigue ahí"));
        if let Ok(value) = serde_json::from_value(Value::Object(trial.clone())) {
            result = value;
            accepted = trial;
        }
    }
    Ok(result)
}

fn read_atom(value: Value) -> Result<Atom, String> {
    let Value::Object(mut object) = value else {
        return Err("un átomo no es un objeto".into());
    };
    if let Some(charge) = object.remove("formal_charge").filter(Value::is_i64) {
        object.insert("charge".into(), charge);
    }
    object.remove("implicit_h");
    let mut atom: Atom = lenient(object, &["id", "element", "x", "y"]).map_err(|e| format!("átomo: {e}"))?;
    atom.normalize();
    Ok(atom)
}

fn read_bond(value: Value, graph: &MolGraph) -> Result<Bond, String> {
    let Value::Object(mut object) = value else {
        return Err("un enlace no es un objeto".into());
    };
    let kind = object.remove("type");
    let style = object.get("style").filter(|v| !v.is_null()).cloned().or(kind);
    let style = style.as_ref().and_then(Value::as_str).and_then(BondStyle::parse).unwrap_or_default();
    object.insert("style".into(), style.name().into());
    let stereo = object.get("stereo").and_then(Value::as_str).and_then(BondStereo::parse);
    object.insert("stereo".into(), serde_json::to_value(stereo.unwrap_or_default()).unwrap_or_default());
    let mut bond: Bond = lenient(object, &["id", "a1_id", "a2_id"]).map_err(|e| format!("enlace: {e}"))?;
    if bond.style == BondStyle::Coordination && !bond.donor_atom_id.is_some_and(|id| bond.touches(id)) {
        let center = |id| graph.atom(id).is_some_and(|atom| atom.is_coordination_center);
        bond.donor_atom_id =
            Some(if center(bond.a1_id) && !center(bond.a2_id) { bond.a2_id } else { bond.a1_id });
    }
    bond.normalize();
    Ok(bond)
}

/// Lector de los campos de una anotación; lo que sobra se conserva.
struct Fields(Map<String, Value>);

impl Fields {
    fn number(&mut self, key: &str) -> Option<f64> {
        self.0.remove(key).as_ref().and_then(Value::as_f64).filter(|v| v.is_finite())
    }
    fn text(&mut self, key: &str) -> Option<String> {
        match self.0.remove(key) {
            Some(Value::String(text)) => Some(text),
            _ => None,
        }
    }
    fn point(&mut self, key: &str) -> Option<Point> {
        let value = self.0.remove(key)?;
        Some(Point::new(value.get("x")?.as_f64()?, value.get("y")?.as_f64()?))
    }
    fn rect(&mut self) -> Rect {
        let mut get = |key: &str, default| self.number(key).unwrap_or(default);
        Rect::new(get("x", 0.0), get("y", 0.0), get("width", 1.0).max(0.01), get("height", 1.0).max(0.01))
    }
}

fn read_annotation(list: &str, value: Value, graph: &MolGraph) -> Option<Annotation> {
    if list == "plates" {
        payload_rect(&value)?;
        return Some(Annotation::new(AnnotationKind::Plate(value)));
    }
    let Value::Object(object) = value else { return None };
    let mut f = Fields(object);
    let opacity = f.number("opacity").map(|v| v.clamp(0.0, 1.0));
    let mut z = None;
    let kind = match list {
        "arrows" => AnnotationKind::Arrow(Arrow {
            kind: f.text("kind").unwrap_or_else(|| "forward".into()),
            start: f.point("start")?,
            end: f.point("end")?,
            curve_factor: f.number("curve_factor"),
            stroke_px: f.number("stroke_px"),
        }),
        "brackets" => {
            let rect = f.0.remove("rect")?;
            let get = |key: &str| rect.get(key).and_then(Value::as_f64);
            AnnotationKind::Bracket(Bracket {
                kind: f.text("kind").unwrap_or_else(|| "[]".into()),
                rect: Rect::new(get("x")?, get("y")?, get("w")?, get("h")?),
                padding: f.number("padding").unwrap_or(8.0),
                stroke_px: f.number("stroke_px"),
                repeat_label: f.text("repeat_label").filter(|label| !label.is_empty()),
            })
        }
        "text_items" => {
            let mut base = TextStyle::default();
            let font = f.text("font");
            if let Some(font) = &font {
                apply_qfont(font, &mut base);
            }
            if let Some(color) = f.text("color").as_deref().and_then(normalize_color) {
                base.color = color;
            }
            let (plain, html) = (f.text("text").unwrap_or_default(), f.text("html"));
            let content = match &html {
                Some(html) => RichText::from_html(html, base),
                None => RichText::plain(&plain, base),
            };
            AnnotationKind::Text(TextItem {
                pos: Point::new(f.number("x")?, f.number("y")?),
                rotation: f.number("rotation").unwrap_or(0.0),
                content,
                width: f.number("text_width").unwrap_or(-1.0),
                source_html: html,
                source_font: font,
            })
        }
        "images" => {
            let data = STANDARD.decode(f.text("data_b64")?).ok()?;
            z = f.number("z");
            AnnotationKind::Image(ImageItem {
                rect: f.rect(),
                rotation: f.number("rotation").unwrap_or(0.0),
                mime_type: f.text("mime_type").unwrap_or_else(|| "image/png".into()),
                data: Arc::from(data),
                source_name: f.text("source_name"),
            })
        }
        "energy_diagrams" => {
            z = f.number("z");
            let occupancies = match f.0.remove("occupancies") {
                Some(Value::Array(items)) => items
                    .into_iter()
                    .map(|v| v.as_str().map(str::to_owned).unwrap_or_else(|| v.to_string()))
                    .collect(),
                _ => Vec::new(),
            };
            AnnotationKind::Energy(EnergyDiagram {
                rect: f.rect(),
                rotation: f.number("rotation").unwrap_or(0.0),
                kind: f.text("kind").unwrap_or_else(|| "sublevel_s".into()),
                slot_count: f.number("slot_count").map_or(1, |v| v as i64),
                label: f.text("label"),
                label_side: f.text("label_side"),
                occupancies,
                style: f.0.remove("style_payload").unwrap_or(Value::Null),
                metadata: f.0.remove("metadata").unwrap_or(Value::Null),
            })
        }
        "orbitals" => {
            z = f.number("z");
            AnnotationKind::Orbital(Orbital {
                kind: f.text("kind").unwrap_or_else(|| "p_shaded".into()),
                anchor0: f.point("anchor0")?,
                anchor1: f.point("anchor1")?,
                stroke_shaded_lobes: f.0.remove("stroke_shaded_lobes").as_ref().and_then(Value::as_bool),
                part_styles: f.0.remove("part_styles").unwrap_or(Value::Null),
            })
        }
        "wavy_anchors" => AnnotationKind::Wavy(WavyAnchor {
            atom: f
                .0
                .remove("anchor_id")
                .as_ref()
                .and_then(Value::as_i64)
                .filter(|id| graph.atom(*id).is_some())?,
            bond: f
                .0
                .remove("bond_id")
                .as_ref()
                .and_then(Value::as_i64)
                .filter(|id| graph.bond(*id).is_some()),
            angle: f.number("angle").unwrap_or(0.0),
            length: f.number("length"),
        }),
        "semantic_diagrams" => {
            z = f.number("z");
            let payload = Value::Object(std::mem::take(&mut f.0));
            payload_rect(&payload)?;
            AnnotationKind::Diagram(payload)
        }
        _ => return None,
    };
    let mut annotation = Annotation::new(kind);
    annotation.opacity = opacity;
    annotation.z = z.unwrap_or(annotation.z);
    annotation.extra = f.0;
    Some(annotation)
}

pub fn from_value(value: Value) -> Result<Document, LoadError> {
    let Value::Object(mut root) = value else {
        return Err(LoadError::NotADocument);
    };
    if root.remove("application").as_ref().and_then(Value::as_str) != Some("Chemuson") {
        return Err(LoadError::NotADocument);
    }
    root.remove("version");
    let mut document = Document::new();
    let mut model = take_object(&mut root, "model");
    for value in take_array(&mut model, "atoms") {
        let atom = read_atom(value).map_err(LoadError::Invalid)?;
        if atom.id <= 0 || !atom.x.is_finite() || !atom.y.is_finite() {
            return Err(LoadError::Invalid(format!("el átomo {} no tiene una posición válida", atom.id)));
        }
        document.graph_mut().put_atom(atom);
    }
    for value in take_array(&mut model, "bonds") {
        let bond = read_bond(value, document.graph()).map_err(LoadError::Invalid)?;
        let (id, a1, a2) = (bond.id, bond.a1_id, bond.a2_id);
        if document.graph_mut().put_bond(bond).is_none() {
            return Err(LoadError::Invalid(format!(
                "el enlace {id} une átomos que no existen ({a1} y {a2})"
            )));
        }
    }
    let next = |model: &mut Map<String, Value>, key: &str| model.remove(key).as_ref().and_then(Value::as_i64);
    let (next_atom, next_bond) = (next(&mut model, "_next_atom_id"), next(&mut model, "_next_bond_id"));
    let graph = document.graph_mut();
    graph.next_atom_id = graph.next_atom_id.max(next_atom.unwrap_or(1));
    graph.next_bond_id = graph.next_bond_id.max(next_bond.unwrap_or(1));

    let mut canvas = take_object(&mut root, "canvas");
    let mut settings: Settings = lenient(take_object(&mut canvas, "settings"), &[]).unwrap_or_default();
    let defaults = Settings::default();
    let sane = |value: f64, low: f64, high: f64, default: f64| {
        if (low..=high).contains(&value) {
            value
        } else {
            default
        }
    };
    settings.paper_width = sane(settings.paper_width, 10.0, 1e5, defaults.paper_width);
    settings.paper_height = sane(settings.paper_height, 10.0, 1e5, defaults.paper_height);
    settings.bond_length = sane(settings.bond_length, 2.0, 1000.0, defaults.bond_length);
    settings.font_size = sane(settings.font_size, 1.0, 400.0, 10.0);
    settings.canvas_opacity = settings.canvas_opacity.clamp(0.0, 1.0);

    let mut annotations = take_object(&mut canvas, "annotations");
    for list in [
        "arrows",
        "brackets",
        "text_items",
        "images",
        "energy_diagrams",
        "semantic_diagrams",
        "orbitals",
        "wavy_anchors",
        "plates",
    ] {
        let mut unreadable = Vec::new();
        for value in take_array(&mut annotations, list) {
            match read_annotation(list, value.clone(), document.graph()) {
                Some(annotation) => document.load_annotation(annotation),
                None => unreadable.push(value),
            }
        }
        if !unreadable.is_empty() {
            // Se conservan para no perderlos al guardar.
            annotations.insert(format!("{list}_ilegibles"), unreadable.into());
        }
    }
    let anchors: BTreeMap<AtomId, String> = take_object(&mut canvas, "label_anchors")
        .into_iter()
        .filter_map(|(id, anchor)| Some((id.parse().ok()?, anchor.as_str()?.to_owned())))
        .filter(|(id, anchor)| !anchor.is_empty() && document.graph().atom(*id).is_some())
        .collect();
    let numbers: BTreeMap<AtomId, String> = take_object(&mut canvas, "atom_numbers")
        .into_iter()
        .filter_map(|(id, text)| Some((id.parse().ok()?, text.as_str()?.to_owned())))
        .filter(|(id, text)| !text.is_empty() && document.graph().atom(*id).is_some())
        .collect();
    let marks: BTreeMap<AtomId, Mark> = take_object(&mut canvas, "atom_number_marks")
        .into_iter()
        .filter_map(|(id, mark)| {
            let level = u8::try_from(mark.get(0)?.as_u64()?).ok()?;
            let of = u64::from_str_radix(mark.get(1)?.as_str()?, 16).ok()?;
            Some((id.parse().ok()?, Mark { level, of }))
        })
        .filter(|(id, _)| numbers.contains_key(id))
        .collect();
    let geometry3d = canvas.remove("geometry3d").filter(Value::is_object);
    let mut relations = Vec::new();
    let mut unreadable = Vec::new();
    for value in take_array(&mut root, "component_relations") {
        match read_relation(&value, document.graph()) {
            Some(one) => relations.push(one),
            None => unreadable.push(value),
        }
    }
    if !unreadable.is_empty() {
        // De una versión posterior, quizá: se conservan sin usarlas.
        root.insert("component_relations_ilegibles".into(), unreadable.into());
    }

    let convention = root.remove("stereo_convention");
    let current = convention.as_ref().and_then(Value::as_str) == Some(STEREO_CONVENTION);
    let has_list = root.contains_key("stereo_pending") || root.contains_key("stereo_pending_contradictions");
    let mut pending_reviews = take_array(&mut root, "stereo_pending");
    if !has_list && !current {
        pending_reviews = legacy_reviews(document.graph());
    }
    let contradictions = take_array(&mut root, "stereo_pending_contradictions");
    let ez_current =
        root.remove("stereo_ez_convention").as_ref().and_then(Value::as_str) == Some(EZ_CONVENTION);
    let pending_ez = take_array(&mut root, "stereo_pending_ez")
        .iter()
        .filter_map(Value::as_i64)
        .filter(|id| document.graph().bond(*id).is_some_and(is_undeclared_double))
        .collect();
    let stereo = StereoState {
        convention_current: pending_reviews.is_empty(),
        pending_reviews,
        contradictions,
        pending_ez,
        needs_ez_scan: !ez_current,
    };
    document.load_shared(settings, anchors, (numbers, marks), relations, stereo, geometry3d);
    document.extra_root = root;
    document.extra_model = model;
    document.extra_canvas = canvas;
    document.extra_annotations = annotations;
    Ok(document)
}

fn read_relation(value: &Value, graph: &MolGraph) -> Option<Relation> {
    let kind = crate::relation::Kind::from_name(value.get("kind")?.as_str()?)?;
    let member = |one: &Value| -> Option<BTreeSet<AtomId>> {
        let atoms: BTreeSet<AtomId> = one.as_array()?.iter().map(Value::as_i64).collect::<Option<_>>()?;
        atoms.iter().all(|id| graph.atom(*id).is_some()).then_some(atoms)
    };
    let members: Vec<_> = value.get("members")?.as_array()?.iter().map(member).collect::<Option<_>>()?;
    (members.len() > 1).then_some(Relation { kind, members })
}

/// Doble enlace liso del que no se sabe si su geometría es intencionada.
pub fn is_undeclared_double(bond: &Bond) -> bool {
    bond.order == 2
        && !bond.is_aromatic
        && bond.style == BondStyle::Plain
        && bond.stereo == BondStereo::None
        && bond.stereo_ez.is_none()
        && !bond.ez_from_drawing
        && bond.ez_origin.is_none()
}
