//! Dibujo de las anotaciones: flechas, corchetes, textos, imágenes y las
//! figuras compuestas.

use chemuson_document::{Annotation, AnnotationKind, Arrow, Bracket, Document, Point, Rect, WavyAnchor};
use kurbo::{Affine, BezPath, Shape};

use crate::font::Font;
use crate::scene::{apply, polygon, polyline, Color, Node, ObjectRef, Prim};
use crate::{bond, diagram, image, orbital, plate, text};

/// Rectángulo propio de una anotación y su giro alrededor de `pivot`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub rect: Rect,
    pub rotation: f64,
    pub pivot: Point,
}

impl Frame {
    fn centered(rect: Rect, rotation: f64) -> Frame {
        Frame { rect, rotation, pivot: rect.center() }
    }

    pub fn corners(&self) -> [Point; 4] {
        self.rect.corners().map(|p| p.rotated(self.pivot, self.rotation))
    }

    /// Lleva las coordenadas del rectángulo, con origen en su esquina, a la escena.
    pub fn place(&self) -> Affine {
        Affine::translate((self.pivot.x, self.pivot.y))
            * Affine::rotate(self.rotation.to_radians())
            * Affine::translate((self.rect.x - self.pivot.x, self.rect.y - self.pivot.y))
    }

    pub fn to_local(&self, p: Point) -> Point {
        apply(self.place().inverse(), p)
    }
}

/// Marco de las anotaciones que lo tienen; las demás se tratan por sus puntos.
pub fn frame(annotation: &Annotation) -> Option<Frame> {
    match &annotation.kind {
        AnnotationKind::Image(image) => Some(Frame::centered(image.rect, image.rotation)),
        AnnotationKind::Energy(energy) => Some(Frame::centered(energy.rect, energy.rotation)),
        AnnotationKind::Text(item) => {
            let layout = text::layout(&item.content, item.width);
            let rect = Rect::new(item.pos.x, item.pos.y, layout.width, layout.height);
            Some(Frame { rect, rotation: item.rotation, pivot: item.pos })
        }
        AnnotationKind::Diagram(value) => {
            let rotation = value.get("rotation").and_then(|v| v.as_f64()).unwrap_or(0.0);
            Some(Frame::centered(chemuson_document::payload_rect(value)?, rotation))
        }
        AnnotationKind::Plate(value) => Some(Frame::centered(chemuson_document::payload_rect(value)?, 0.0)),
        AnnotationKind::Bracket(bracket) => Some(Frame::centered(bracket.rect.grown(bracket.padding), 0.0)),
        AnnotationKind::Arrow(_) | AnnotationKind::Orbital(_) | AnnotationKind::Wavy(_) => None,
    }
}

pub fn node(document: &Document, annotation: &Annotation) -> Option<Node> {
    let frame = frame(annotation);
    let (mut prims, solid) = match &annotation.kind {
        AnnotationKind::Arrow(item) => (arrow(item), false),
        AnnotationKind::Bracket(item) => (bracket(item), false),
        AnnotationKind::Wavy(item) => (wavy(document, item)?, false),
        AnnotationKind::Orbital(item) => (orbital::draw(item), false),
        AnnotationKind::Text(item) => (text::layout(&item.content, item.width).prims, true),
        AnnotationKind::Image(item) => (image::draw(item), true),
        AnnotationKind::Energy(item) => (diagram::draw_energy(item), true),
        AnnotationKind::Diagram(value) => (diagram::draw(value), true),
        AnnotationKind::Plate(value) => (plate::draw(value), true),
    };
    let area = frame.filter(|_| solid).map(|frame| {
        let place = frame.place();
        prims.iter_mut().for_each(|prim| prim.transform(place));
        frame.corners()
    });
    let node = Node::new(
        ObjectRef::Annotation(annotation.id),
        annotation.z,
        annotation.opacity.unwrap_or(1.0).clamp(0.0, 1.0),
        prims,
    );
    match area {
        Some(area) => Some(node.with_area(area)),
        None => (!node.prims.is_empty()).then_some(node),
    }
}

/// Anclajes de una marca ondulada: perpendicular a su enlace.
pub fn wavy_ends(document: &Document, item: &WavyAnchor) -> Option<(Point, Point)> {
    let graph = document.graph();
    let atom = graph.atom(item.atom)?;
    let along = item
        .bond
        .and_then(|id| graph.bond(id))
        .filter(|bond| bond.touches(item.atom))
        .and_then(|bond| graph.atom(bond.other(item.atom)))
        .map_or(item.angle.to_radians(), |other| (other.y - atom.y).atan2(other.x - atom.x));
    let half = item.length.unwrap_or_else(|| (document.settings().bond_length * 1.5).max(18.0)) / 2.0;
    let (nx, ny) = (-along.sin() * half, along.cos() * half);
    Some((Point::new(atom.x - nx, atom.y - ny), Point::new(atom.x + nx, atom.y + ny)))
}

fn wavy(document: &Document, item: &WavyAnchor) -> Option<Vec<Prim>> {
    let (from, to) = wavy_ends(document, item)?;
    let stroke = crate::style::current().stroke;
    let wavelength = (stroke * 3.5).max(8.0);
    let amplitude = (stroke * 0.9).max(wavelength * 0.28);
    Some(vec![Prim::stroke(bond::wave(from, to, amplitude, wavelength), stroke, Color::BLACK)])
}

pub const DEFAULT_CURVE: f64 = 0.36;
pub const CURVE_LIMIT: f64 = 2.2;

pub fn is_curved(arrow: &Arrow) -> bool {
    matches!(arrow.kind.as_str(), "curved" | "curved_fishhook")
}

/// Curvatura efectiva: flecha relativa a la longitud, con signo.
pub fn curve_of(arrow: &Arrow) -> f64 {
    let curve = arrow.curve_factor.filter(|c| c.abs() > 1e-9).unwrap_or(DEFAULT_CURVE);
    curve.clamp(-CURVE_LIMIT, CURVE_LIMIT)
}

/// Punto de control de una flecha curva.
pub fn curve_control(arrow: &Arrow) -> Point {
    let (a, b, c) = (arrow.start, arrow.end, curve_of(arrow));
    Point::new((a.x + b.x) / 2.0 - (b.y - a.y) * c, (a.y + b.y) / 2.0 + (b.x - a.x) * c)
}

/// Trazos discontinuos con extremos redondos: el hueco incluye el grosor.
fn dash_pattern(stroke: f64) -> [f64; 2] {
    [(stroke * 2.8).max(5.0) - stroke * 0.5, (stroke * 1.9).max(3.5) + stroke * 0.8]
}

#[derive(Clone, Copy, PartialEq)]
enum Head {
    Filled,
    Open,
}

struct ArrowPen {
    stroke: f64,
    length: f64,
    half: f64,
    head: Head,
    prims: Vec<Prim>,
}

impl ArrowPen {
    /// Dibuja la punta y devuelve dónde termina el asta.
    fn head(&mut self, tip: Point, u: Point) -> Point {
        let base = Point::new(tip.x - u.x * self.length, tip.y - u.y * self.length);
        let corner = |side: f64| Point::new(base.x - u.y * self.half * side, base.y + u.x * self.half * side);
        let points = [corner(1.0), tip, corner(-1.0)];
        match self.head {
            Head::Filled => {
                // Dorso algo entrante; el trazo redondea las esquinas.
                let notch = Point::new(base.x + u.x * self.length * 0.18, base.y + u.y * self.length * 0.18);
                let shape = polygon(&[points[0], points[1], points[2], notch]);
                self.prims.push(Prim::fill(shape.clone(), Color::BLACK));
                self.prims.push(Prim::stroke(shape, self.stroke * 0.5, Color::BLACK));
                notch
            }
            Head::Open => {
                self.prims.push(Prim::stroke(polyline(&points), self.stroke, Color::BLACK));
                tip
            }
        }
    }

    fn stem(&mut self, path: BezPath, dashed: bool) {
        self.prims.push(if dashed {
            Prim::dashed(path, self.stroke, Color::BLACK, &dash_pattern(self.stroke))
        } else {
            Prim::stroke(path, self.stroke, Color::BLACK)
        });
    }
}

pub fn arrow(arrow: &Arrow) -> Vec<Prim> {
    let (start, end) = (arrow.start, arrow.end);
    let length = start.distance(end);
    if length < 1e-6 {
        return Vec::new();
    }
    let stroke = arrow.stroke_px.map_or(crate::style::current().stroke, |s| s.max(0.6)).max(1.0);
    let u = Point::new((end.x - start.x) / length, (end.y - start.y) / length);
    let back = Point::new(-u.x, -u.y);
    let beside = |p: Point, d: f64| Point::new(p.x - u.y * d, p.y + u.x * d);
    let kind = arrow.kind.as_str();
    let open = kind.ends_with("_open") || kind == "retrosynthetic";
    let dashed = kind.ends_with("_dashed");
    let mut pen = ArrowPen {
        stroke,
        length: (stroke * 5.8).max(10.0),
        half: (stroke * 2.35).max(4.6),
        head: if open { Head::Open } else { Head::Filled },
        prims: Vec::new(),
    };
    match kind {
        "line" | "line_dashed" => pen.stem(polyline(&[start, end]), dashed),
        "both" | "both_open" | "both_dashed" => {
            let to = pen.head(end, u);
            let from = pen.head(start, back);
            pen.stem(polyline(&[from, to]), dashed);
        }
        "equilibrium" | "equilibrium_open" | "equilibrium_dashed" => {
            let offset = (stroke * 1.55).max(4.0);
            pen.half *= 0.8;
            let to = pen.head(beside(end, -offset), u);
            pen.stem(polyline(&[beside(start, -offset), to]), dashed);
            let from = pen.head(beside(start, offset), back);
            pen.stem(polyline(&[beside(end, offset), from]), dashed);
        }
        "retrosynthetic" => {
            let offset = stroke.max(2.5);
            pen.half = pen.half.max(offset * 2.6);
            pen.head(end, u);
            // Las dos astas llegan a la punta abierta sin sobresalir.
            let inset = pen.length * offset / pen.half;
            let stop = Point::new(end.x - u.x * inset, end.y - u.y * inset);
            for side in [-offset, offset] {
                pen.stem(polyline(&[beside(start, side), beside(stop, side)]), false);
            }
        }
        "curved" | "curved_fishhook" => curved(&mut pen, arrow, kind == "curved_fishhook"),
        "retro" | "retro_open" | "retro_dashed" => {
            let to = pen.head(start, back);
            pen.stem(polyline(&[end, to]), dashed);
        }
        _ => {
            let to = pen.head(end, u);
            pen.stem(polyline(&[start, to]), dashed);
        }
    }
    pen.prims
}

fn curved(pen: &mut ArrowPen, arrow: &Arrow, fishhook: bool) {
    let control = curve_control(arrow);
    let curve = kurbo::QuadBez::new(
        (arrow.start.x, arrow.start.y),
        (control.x, control.y),
        (arrow.end.x, arrow.end.y),
    );
    let tip = arrow.end;
    // La punta sigue la cuerda de su propio tramo final, no la tangente
    // límite, para que asiente sobre curvas cerradas.
    let near = |distance: f64| {
        let total = kurbo::ParamCurveArclen::arclen(&curve, 0.1);
        let at = (total - distance).max(0.0);
        kurbo::ParamCurveArclen::inv_arclen(&curve, at, 0.1)
    };
    let t = near(pen.length * 0.9);
    let q = kurbo::ParamCurve::eval(&curve, t);
    let d = tip.distance(Point::new(q.x, q.y)).max(1e-6);
    let u = Point::new((tip.x - q.x) / d, (tip.y - q.y) / d);
    if !fishhook {
        pen.head(tip, u);
        let shaft = kurbo::ParamCurve::subsegment(&curve, 0.0..near(pen.length * 0.7));
        pen.stem(kurbo::PathSeg::Quad(shaft).to_path(0.1), false);
        return;
    }
    pen.stem(kurbo::PathSeg::Quad(curve).to_path(0.1), false);
    // El medio arpón va por fuera de la curva.
    let bend =
        (tip.x - control.x) * (arrow.start.y - control.y) - (tip.y - control.y) * (arrow.start.x - control.x);
    let side = if bend >= 0.0 { -1.0 } else { 1.0 };
    let (long, out) = (pen.length * 0.9, pen.half * 1.15);
    let barb = Point::new(tip.x - u.x * long - u.y * out * side, tip.y - u.y * long + u.x * out * side);
    let root = kurbo::ParamCurve::eval(&curve, near(pen.length * 0.58));
    let shape = polygon(&[Point::new(root.x, root.y), tip, barb]);
    pen.prims.push(Prim::fill(shape.clone(), Color::BLACK));
    pen.prims.push(Prim::stroke(shape, pen.stroke * 0.4, Color::BLACK));
}

pub fn bracket(item: &Bracket) -> Vec<Prim> {
    let r = item.rect.grown(item.padding);
    let (left, right, top, bottom) = (r.x, r.right(), r.y, r.bottom());
    let middle = (top + bottom) / 2.0;
    let stroke = item.stroke_px.map_or(crate::style::current().stroke, |s| s.max(0.6)).max(1.0);
    let kind = item.kind.as_str();
    let opens = !matches!(kind, ")" | "]" | "}");
    let closes = !matches!(kind, "(" | "[" | "{");
    let mut path = BezPath::new();
    // Cada mitad se describe hacia dentro: `s` vale +1 a la izquierda.
    let mut sides: Vec<(f64, f64)> = Vec::new();
    if opens {
        sides.push((left, 1.0));
    }
    if closes {
        sides.push((right, -1.0));
    }
    match kind {
        "corner" => {
            path = polyline(&[Point::new(left, top), Point::new(right, top), Point::new(right, bottom)])
        }
        "frame" => path = polygon(&r.corners()),
        "rounded_frame" => {
            let radius = (r.w.min(r.h) * 0.12).max(4.0).min(r.w * 0.45).min(r.h * 0.45);
            path = kurbo::RoundedRect::new(left, top, right, bottom, radius).to_path(0.05);
        }
        "()" | "(" | ")" => {
            let depth = (r.h * 0.12).max(8.0);
            for (x, s) in sides {
                path.move_to((x + depth * s, top));
                path.quad_to((x, top + r.h * 0.25), (x, middle));
                path.quad_to((x, bottom - r.h * 0.25), (x + depth * s, bottom));
            }
        }
        "{}" | "{" | "}" => {
            let total = (r.h * 0.18).clamp(10.0, 22.0);
            let corner = (r.h * 0.08).min(total * 0.4);
            let neck = (r.h * 0.05).max(4.0);
            for (x, s) in sides {
                let (tip, spine) = (x + total * s, x + total * 0.45 * s);
                path.move_to((tip, top));
                path.quad_to((spine, top), (spine, top + corner));
                path.line_to((spine, middle - neck));
                path.curve_to((spine, middle - neck * 0.25), (x, middle - neck * 0.05), (x, middle));
                path.curve_to(
                    (x, middle + neck * 0.05),
                    (spine, middle + neck * 0.25),
                    (spine, middle + neck),
                );
                path.line_to((spine, bottom - corner));
                path.quad_to((spine, bottom), (tip, bottom));
            }
        }
        _ => {
            let arm = (r.h * 0.08).max(6.0);
            for (x, s) in sides {
                path.move_to((x + arm * s, top));
                path.line_to((x, top));
                path.line_to((x, bottom));
                path.line_to((x + arm * s, bottom));
            }
        }
    }
    let mut prims = vec![Prim::stroke(path, stroke, Color::BLACK)];
    if let Some(label) = item.repeat_label.as_deref().filter(|label| !label.is_empty()) {
        let font = Font::resolve("Arial", 9.0, false, false);
        let mut outline = font.outline(label);
        outline.apply_affine(Affine::translate((right + stroke / 2.0 + 2.5, bottom + font.descent())));
        prims.push(Prim::fill(outline, Color::BLACK));
    }
    prims
}
