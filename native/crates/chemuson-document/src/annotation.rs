//! Objetos gráficos del documento que no pertenecen al grafo molecular.

use std::sync::Arc;

use serde_json::{Map, Value};

use crate::graph::{AtomId, BondId};
use crate::richtext::RichText;

/// Identificador de una anotación dentro de su documento. No se guarda.
pub type AnnotationId = u64;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub const fn new(x: f64, y: f64) -> Self {
        Point { x, y }
    }
    pub fn distance(self, other: Point) -> f64 {
        (self.x - other.x).hypot(self.y - other.y)
    }
    /// Giro en grados alrededor de un centro, en el sentido de la pantalla.
    pub fn rotated(self, center: Point, degrees: f64) -> Point {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let (dx, dy) = (self.x - center.x, self.y - center.y);
        Point::new(center.x + dx * cos - dy * sin, center.y + dx * sin + dy * cos)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Rect {
    pub x: f64,
    pub y: f64,
    pub w: f64,
    pub h: f64,
}

impl Rect {
    pub const fn new(x: f64, y: f64, w: f64, h: f64) -> Self {
        Rect { x, y, w, h }
    }
    pub fn from_points(points: impl IntoIterator<Item = Point>) -> Option<Rect> {
        let mut iter = points.into_iter();
        let first = iter.next()?;
        let (mut x0, mut y0, mut x1, mut y1) = (first.x, first.y, first.x, first.y);
        for p in iter {
            x0 = x0.min(p.x);
            y0 = y0.min(p.y);
            x1 = x1.max(p.x);
            y1 = y1.max(p.y);
        }
        Some(Rect::new(x0, y0, x1 - x0, y1 - y0))
    }
    pub fn right(self) -> f64 {
        self.x + self.w
    }
    pub fn bottom(self) -> f64 {
        self.y + self.h
    }
    pub fn center(self) -> Point {
        Point::new(self.x + self.w / 2.0, self.y + self.h / 2.0)
    }
    pub fn grown(self, margin: f64) -> Rect {
        Rect::new(self.x - margin, self.y - margin, self.w + 2.0 * margin, self.h + 2.0 * margin)
    }
    pub fn union(self, other: Rect) -> Rect {
        let (x, y) = (self.x.min(other.x), self.y.min(other.y));
        Rect::new(x, y, self.right().max(other.right()) - x, self.bottom().max(other.bottom()) - y)
    }
    pub fn contains(self, p: Point) -> bool {
        p.x >= self.x && p.x <= self.right() && p.y >= self.y && p.y <= self.bottom()
    }
    pub fn intersects(self, other: Rect) -> bool {
        self.x <= other.right()
            && other.x <= self.right()
            && self.y <= other.bottom()
            && other.y <= self.bottom()
    }
    pub fn corners(self) -> [Point; 4] {
        [
            Point::new(self.x, self.y),
            Point::new(self.right(), self.y),
            Point::new(self.right(), self.bottom()),
            Point::new(self.x, self.bottom()),
        ]
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Arrow {
    pub kind: String,
    pub start: Point,
    pub end: Point,
    pub curve_factor: Option<f64>,
    pub stroke_px: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Bracket {
    pub kind: String,
    pub rect: Rect,
    pub padding: f64,
    pub stroke_px: Option<f64>,
    pub repeat_label: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TextItem {
    pub pos: Point,
    pub rotation: f64,
    pub content: RichText,
    /// Ancho de línea fijado por el usuario; negativo si es automático.
    pub width: f64,
    /// HTML original: se vuelve a guardar igual mientras no se edite el texto.
    pub source_html: Option<String>,
    pub source_font: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ImageItem {
    pub rect: Rect,
    pub rotation: f64,
    pub mime_type: String,
    /// Compartido entre copias e historial; nunca se modifica.
    pub data: Arc<[u8]>,
    pub source_name: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct EnergyDiagram {
    pub rect: Rect,
    pub rotation: f64,
    pub kind: String,
    pub slot_count: i64,
    pub label: Option<String>,
    pub label_side: Option<String>,
    pub occupancies: Vec<String>,
    pub style: Value,
    pub metadata: Value,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Orbital {
    pub kind: String,
    pub anchor0: Point,
    pub anchor1: Point,
    pub stroke_shaded_lobes: Option<bool>,
    pub part_styles: Value,
}

/// Marca ondulada de punto de unión, ligada a un átomo.
#[derive(Clone, Debug, PartialEq)]
pub struct WavyAnchor {
    pub atom: AtomId,
    pub bond: Option<BondId>,
    pub angle: f64,
    pub length: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum AnnotationKind {
    Arrow(Arrow),
    Bracket(Bracket),
    Text(TextItem),
    Image(ImageItem),
    Energy(EnergyDiagram),
    Orbital(Orbital),
    Wavy(WavyAnchor),
    /// Diagrama compuesto de orbitales moleculares o campo ligando.
    Diagram(Value),
    /// Placa de TLC o gel de electroforesis.
    Plate(Value),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Annotation {
    pub id: AnnotationId,
    pub z: f64,
    pub opacity: Option<f64>,
    pub kind: AnnotationKind,
    pub extra: Map<String, Value>,
}

impl Annotation {
    pub fn new(kind: AnnotationKind) -> Self {
        let z = match &kind {
            AnnotationKind::Image(_) => 8.0,
            AnnotationKind::Energy(_) | AnnotationKind::Orbital(_) | AnnotationKind::Diagram(_) => 44.0,
            AnnotationKind::Plate(_) => 0.0,
            AnnotationKind::Bracket(_) => 2.0,
            AnnotationKind::Arrow(_) => 5.0,
            AnnotationKind::Text(_) => 10.0,
            AnnotationKind::Wavy(_) => -6.5,
        };
        Annotation { id: 0, z, opacity: None, kind, extra: Map::new() }
    }

    pub fn translate(&mut self, dx: f64, dy: f64) {
        self.map_points(|p| Point::new(p.x + dx, p.y + dy), 0.0);
    }

    pub fn rotate(&mut self, center: Point, degrees: f64) {
        self.map_points(|p| p.rotated(center, degrees), degrees);
    }

    /// Recoloca el objeto. Los que tienen rectángulo se mueven por su centro
    /// y suman `turn` a su propio giro.
    pub fn map_points(&mut self, map: impl Fn(Point) -> Point, turn: f64) {
        let place = |rect: &mut Rect| {
            let c = map(rect.center());
            rect.x = c.x - rect.w / 2.0;
            rect.y = c.y - rect.h / 2.0;
        };
        match &mut self.kind {
            AnnotationKind::Arrow(arrow) => {
                arrow.start = map(arrow.start);
                arrow.end = map(arrow.end);
            }
            AnnotationKind::Orbital(orbital) => {
                orbital.anchor0 = map(orbital.anchor0);
                orbital.anchor1 = map(orbital.anchor1);
            }
            AnnotationKind::Bracket(bracket) => place(&mut bracket.rect),
            AnnotationKind::Image(image) => {
                place(&mut image.rect);
                image.rotation += turn;
            }
            AnnotationKind::Energy(energy) => {
                place(&mut energy.rect);
                energy.rotation += turn;
            }
            AnnotationKind::Text(text) => {
                text.pos = map(text.pos);
                text.rotation += turn;
            }
            AnnotationKind::Wavy(wavy) => wavy.angle += turn.to_radians(),
            AnnotationKind::Diagram(value) | AnnotationKind::Plate(value) => {
                if let Some(mut rect) = payload_rect(value) {
                    place(&mut rect);
                    set_payload_origin(value, rect.x, rect.y);
                    if turn != 0.0 && value.get("pos").is_none() {
                        let rotation = number(value, "rotation").unwrap_or(0.0) + turn;
                        value["rotation"] = rotation.into();
                    }
                }
            }
        }
    }

    pub fn type_name(&self) -> &'static str {
        match self.kind {
            AnnotationKind::Arrow(_) => "Flecha",
            AnnotationKind::Bracket(_) => "Corchetes",
            AnnotationKind::Text(_) => "Texto",
            AnnotationKind::Image(_) => "Imagen",
            AnnotationKind::Energy(_) => "Diagrama de orbitales",
            AnnotationKind::Orbital(_) => "Orbital",
            AnnotationKind::Wavy(_) => "Punto de unión",
            AnnotationKind::Diagram(_) => "Diagrama",
            AnnotationKind::Plate(_) => "Placa",
        }
    }
}

fn number(value: &Value, key: &str) -> Option<f64> {
    value.get(key)?.as_f64()
}

/// Rectángulo de una placa (`pos`) o de un diagrama (`x`, `y`).
pub fn payload_rect(value: &Value) -> Option<Rect> {
    let (x, y) = match value.get("pos") {
        Some(pos) => (pos.get(0)?.as_f64()?, pos.get(1)?.as_f64()?),
        None => (number(value, "x")?, number(value, "y")?),
    };
    let size = |key| number(value, key).unwrap_or(1.0).max(1.0);
    Some(Rect::new(x, y, size("width"), size("height")))
}

fn set_payload_origin(value: &mut Value, x: f64, y: f64) {
    if let Some(object) = value.as_object_mut() {
        if object.contains_key("pos") {
            object.insert("pos".into(), serde_json::json!([x, y]));
        } else {
            object.insert("x".into(), x.into());
            object.insert("y".into(), y.into());
        }
    }
}
