//! Lista de dibujo común al lienzo y a los formatos exportados.

use std::sync::Arc;

use chemuson_document::{AnnotationId, AtomId, BondId, Point, Rect};
use kurbo::{Affine, BezPath, Shape};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Color {
    pub r: u8,
    pub g: u8,
    pub b: u8,
    pub a: u8,
}

impl Color {
    pub const BLACK: Color = Color::rgb(0, 0, 0);
    pub const WHITE: Color = Color::rgb(255, 255, 255);

    pub const fn rgb(r: u8, g: u8, b: u8) -> Color {
        Color { r, g, b, a: 255 }
    }

    /// Interpreta `#rgb`, `#rrggbb` y `#aarrggbb`.
    pub fn parse(text: &str) -> Option<Color> {
        let hex = text.trim().strip_prefix('#')?;
        let value = u32::from_str_radix(hex, 16).ok()?;
        let byte = |shift: u32| (value >> shift) as u8;
        match hex.len() {
            3 => {
                let wide = |shift: u32| ((value >> shift) & 15) as u8 * 17;
                Some(Color::rgb(wide(8), wide(4), wide(0)))
            }
            6 => Some(Color::rgb(byte(16), byte(8), byte(0))),
            8 => Some(Color { r: byte(16), g: byte(8), b: byte(0), a: byte(24) }),
            _ => None,
        }
    }

    pub fn or(text: Option<&str>, default: Color) -> Color {
        text.and_then(Color::parse).unwrap_or(default)
    }

    pub fn with_alpha(self, alpha: f64) -> Color {
        Color { a: (f64::from(self.a) * alpha.clamp(0.0, 1.0)).round() as u8, ..self }
    }

    /// Mezcla con otro color; `t` es la proporción del otro.
    pub fn mix(self, other: Color, t: f64) -> Color {
        let blend = |a: u8, b: u8| (f64::from(a) + (f64::from(b) - f64::from(a)) * t).round() as u8;
        Color {
            r: blend(self.r, other.r),
            g: blend(self.g, other.g),
            b: blend(self.b, other.b),
            a: blend(self.a, other.a),
        }
    }

    pub fn hex(self) -> String {
        format!("#{:02x}{:02x}{:02x}", self.r, self.g, self.b)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Paint {
    Solid(Color),
    /// Degradado del centro al borde del círculo unidad colocado por `place`.
    Radial {
        place: Affine,
        stops: Vec<(f64, Color)>,
    },
    Linear {
        from: Point,
        to: Point,
        stops: Vec<(f64, Color)>,
    },
}

/// Cómo **termina** un trazo. No es lo mismo que cómo se unen dos tramos:
/// eso es `Join`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Cap {
    /// Plano: la tinta acaba justo en el punto final.
    Butt,
    /// Redondo: una semicircunferencia de media pluma de radio.
    #[default]
    Round,
    /// Cuadrado: como el plano, pero sobresaliendo media pluma.
    Square,
}

/// Cómo se **unen** dos tramos seguidos de un mismo trazo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Join {
    /// Redondeada: el vértice se cierra con un arco.
    #[default]
    Round,
    /// Biselada: se corta la esquina con una recta.
    Bevel,
    /// Angular: se prolongan los dos bordes hasta cruzarse. En un ángulo muy
    /// agudo sale una punta larga, y por eso se limita.
    Miter,
}

/// Imagen decodificada en RGBA con alfa sin premultiplicar.
#[derive(Debug, PartialEq)]
pub struct Bitmap {
    pub width: u32,
    pub height: u32,
    pub rgba: Vec<u8>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Prim {
    Fill {
        path: BezPath,
        paint: Paint,
    },
    Stroke {
        path: BezPath,
        width: f64,
        color: Color,
        cap: Cap,
        join: Join,
        dash: Vec<f64>,
    },
    Image {
        /// Lleva el cuadrado unidad a la posición de la imagen.
        place: Affine,
        bitmap: Arc<Bitmap>,
        /// Archivo original, para incrustarlo sin recodificar.
        source: Arc<[u8]>,
        mime_type: String,
    },
}

impl Prim {
    pub fn fill(path: BezPath, color: Color) -> Prim {
        Prim::Fill { path, paint: Paint::Solid(color) }
    }
    pub fn stroke(path: BezPath, width: f64, color: Color) -> Prim {
        Prim::Stroke { path, width, color, cap: Cap::Round, join: Join::Round, dash: Vec::new() }
    }
    pub fn dashed(path: BezPath, width: f64, color: Color, dash: &[f64]) -> Prim {
        Prim::Stroke { path, width, color, cap: Cap::Round, join: Join::Round, dash: dash.to_vec() }
    }
    pub fn line(from: Point, to: Point, width: f64, color: Color) -> Prim {
        Prim::stroke(polyline(&[from, to]), width, color)
    }

    /// Los tramos rectos que dibuja este trazo, de uno en uno.
    ///
    /// Un trazo puede venir partido en varios trozos —un enlace cortado al
    /// pasar por un rótulo— y las curvas se saltan. Sirve para mirar qué se
    /// dibuja de verdad sin repetir el recorrido del camino en cada prueba.
    pub fn segments(&self) -> Vec<(Point, Point)> {
        let (Prim::Stroke { path, .. } | Prim::Fill { path, .. }) = self else { return Vec::new() };
        let mut out = Vec::new();
        let mut current: Option<Point> = None;
        for element in path.iter() {
            match element {
                kurbo::PathEl::MoveTo(to) => current = Some(Point::new(to.x, to.y)),
                kurbo::PathEl::LineTo(to) => {
                    let next = Point::new(to.x, to.y);
                    if let Some(from) = current {
                        out.push((from, next));
                    }
                    current = Some(next);
                }
                _ => current = None,
            }
        }
        out
    }

    pub fn bounds(&self) -> kurbo::Rect {
        match self {
            Prim::Fill { path, .. } => path.bounding_box(),
            Prim::Stroke { path, width, .. } => path.bounding_box().inflate(width / 2.0, width / 2.0),
            Prim::Image { place, .. } => {
                (*place * kurbo::Rect::new(0.0, 0.0, 1.0, 1.0).to_path(0.1)).bounding_box()
            }
        }
    }

    pub fn transform(&mut self, transform: Affine) {
        match self {
            Prim::Fill { path, paint } => {
                path.apply_affine(transform);
                match paint {
                    Paint::Solid(_) => {}
                    Paint::Radial { place, .. } => *place = transform * *place,
                    Paint::Linear { from, to, .. } => {
                        *from = apply(transform, *from);
                        *to = apply(transform, *to);
                    }
                }
            }
            Prim::Stroke { path, width, dash, .. } => {
                path.apply_affine(transform);
                let scale = transform.determinant().abs().sqrt();
                *width *= scale;
                dash.iter_mut().for_each(|d| *d *= scale);
            }
            Prim::Image { place, .. } => *place = transform * *place,
        }
    }

    /// Distancia de un punto a la tinta; cero si la toca.
    pub fn distance(&self, p: Point) -> f64 {
        let point = kurbo::Point::new(p.x, p.y);
        let to_path = |path: &BezPath| {
            path.segments()
                .map(|segment| kurbo::ParamCurveNearest::nearest(&segment, point, 0.1).distance_sq)
                .fold(f64::INFINITY, f64::min)
                .sqrt()
        };
        match self {
            Prim::Fill { path, .. } if path.winding(point) != 0 => 0.0,
            Prim::Fill { path, .. } => to_path(path),
            Prim::Stroke { path, width, .. } => (to_path(path) - width / 2.0).max(0.0),
            Prim::Image { place, .. } => {
                let path = *place * kurbo::Rect::new(0.0, 0.0, 1.0, 1.0).to_path(0.1);
                if path.winding(point) != 0 {
                    0.0
                } else {
                    to_path(&path)
                }
            }
        }
    }
}

pub fn apply(transform: Affine, p: Point) -> Point {
    let q = transform * kurbo::Point::new(p.x, p.y);
    Point::new(q.x, q.y)
}

pub fn polyline(points: &[Point]) -> BezPath {
    let mut path = BezPath::new();
    for (i, p) in points.iter().enumerate() {
        if i == 0 {
            path.move_to((p.x, p.y));
        } else {
            path.line_to((p.x, p.y));
        }
    }
    path
}

pub fn polygon(points: &[Point]) -> BezPath {
    let mut path = polyline(points);
    path.close_path();
    path
}

/// El punto cae dentro del contorno cerrado.
pub fn encloses(path: &BezPath, p: Point) -> bool {
    path.winding((p.x, p.y).into()) != 0
}

/// Objeto del documento al que pertenece un nodo.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ObjectRef {
    Atom(AtomId),
    Bond(BondId),
    Annotation(AnnotationId),
    /// Círculo de un anillo aromático, identificado por un átomo.
    Ring(AtomId),
    /// Número de un átomo o de una estructura.
    Number(AtomId),
}

/// Dibujo de un objeto.
#[derive(Clone, Debug, PartialEq)]
pub struct Node {
    pub object: ObjectRef,
    pub z: f64,
    pub opacity: f64,
    pub bounds: Rect,
    pub prims: Vec<Prim>,
    /// Contorno que también cuenta como parte del objeto al señalarlo.
    pub area: Option<[Point; 4]>,
}

impl Node {
    pub fn new(object: ObjectRef, z: f64, opacity: f64, prims: Vec<Prim>) -> Node {
        let bounds = prims
            .iter()
            .map(Prim::bounds)
            .reduce(|a, b| a.union(b))
            .map(|r| Rect::new(r.x0, r.y0, r.width(), r.height()))
            .unwrap_or_default();
        Node { object, z, opacity, bounds, prims, area: None }
    }

    pub fn with_area(mut self, area: [Point; 4]) -> Node {
        let path = polygon(&area).bounding_box();
        self.bounds = self.bounds.union(Rect::new(path.x0, path.y0, path.width(), path.height()));
        self.area = Some(area);
        self
    }

    pub fn distance(&self, p: Point) -> f64 {
        if self.area.is_some_and(|area| polygon(&area).winding((p.x, p.y).into()) != 0) {
            return 0.0;
        }
        self.prims.iter().map(|prim| prim.distance(p)).fold(f64::INFINITY, f64::min)
    }
}

/// Nodos en orden de pintado.
#[derive(Clone, Debug, Default)]
pub struct Scene {
    pub nodes: Vec<Node>,
}

impl Scene {
    pub fn sort(&mut self) {
        self.nodes.sort_by(|a, b| a.z.total_cmp(&b.z).then(a.object.cmp(&b.object)));
    }

    /// Rectángulo de toda la tinta visible.
    pub fn bounds(&self) -> Option<Rect> {
        self.nodes
            .iter()
            .filter(|node| !node.prims.is_empty() && node.opacity > 0.0)
            .map(|node| node.bounds)
            .reduce(Rect::union)
    }

    pub fn node(&self, object: ObjectRef) -> Option<&Node> {
        self.nodes.iter().find(|node| node.object == object)
    }
}
