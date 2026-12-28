//! Rasterizado por CPU con suavizado, para el lienzo y el PNG.

use chemuson_document::{Point, Rect};
use kurbo::{Affine, BezPath, PathEl};
use tiny_skia as sk;

use crate::scene::{Bitmap, Cap, Color, Join, Node, Paint, Prim, Scene};

/// Zona del documento que se dibuja y su escala en píxeles por unidad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct View {
    pub origin: Point,
    pub scale: f64,
}

impl View {
    pub fn affine(self) -> Affine {
        Affine::scale(self.scale) * Affine::translate((-self.origin.x, -self.origin.y))
    }
    pub fn to_screen(self, p: Point) -> Point {
        Point::new((p.x - self.origin.x) * self.scale, (p.y - self.origin.y) * self.scale)
    }
    pub fn to_scene(self, p: Point) -> Point {
        Point::new(p.x / self.scale + self.origin.x, p.y / self.scale + self.origin.y)
    }
    /// Zona visible en un lienzo del tamaño dado.
    pub fn visible(self, width: u32, height: u32) -> Rect {
        Rect::new(self.origin.x, self.origin.y, f64::from(width) / self.scale, f64::from(height) / self.scale)
    }
}

fn path(path: &BezPath) -> Option<sk::Path> {
    let mut builder = sk::PathBuilder::new();
    for el in path.elements() {
        match *el {
            PathEl::MoveTo(p) => builder.move_to(p.x as f32, p.y as f32),
            PathEl::LineTo(p) => builder.line_to(p.x as f32, p.y as f32),
            PathEl::QuadTo(a, p) => builder.quad_to(a.x as f32, a.y as f32, p.x as f32, p.y as f32),
            PathEl::CurveTo(a, b, p) => {
                builder.cubic_to(a.x as f32, a.y as f32, b.x as f32, b.y as f32, p.x as f32, p.y as f32);
            }
            PathEl::ClosePath => builder.close(),
        }
    }
    builder.finish()
}

fn sk_color(color: Color, opacity: f64) -> sk::Color {
    let c = color.with_alpha(opacity);
    sk::Color::from_rgba8(c.r, c.g, c.b, c.a)
}

fn sk_stops(stops: &[(f64, Color)], opacity: f64) -> Vec<sk::GradientStop> {
    stops.iter().map(|(t, color)| sk::GradientStop::new(*t as f32, sk_color(*color, opacity))).collect()
}

fn sk_transform(affine: Affine) -> sk::Transform {
    let [a, b, c, d, e, f] = affine.as_coeffs();
    sk::Transform::from_row(a as f32, b as f32, c as f32, d as f32, e as f32, f as f32)
}

fn draw_prim(target: &mut sk::PixmapMut<'_>, prim: &Prim, opacity: f64, view: View) {
    // La geometría se transforma en doble precisión: lejos del origen o con
    // mucho aumento, `f32` movería los trazos.
    let affine = view.affine();
    match prim {
        Prim::Fill { path: shape, paint } => {
            let Some(shape) = path(&(affine * shape)) else { return };
            let shader = match paint {
                Paint::Solid(color) => sk::Shader::SolidColor(sk_color(*color, opacity)),
                Paint::Radial { place, stops } => {
                    let center = sk::Point::from_xy(0.0, 0.0);
                    let place = sk_transform(affine * *place);
                    let stops = sk_stops(stops, opacity);
                    match sk::RadialGradient::new(center, 0.0, center, 1.0, stops, sk::SpreadMode::Pad, place)
                    {
                        Some(shader) => shader,
                        None => return,
                    }
                }
                Paint::Linear { from, to, stops } => {
                    let point = |p: &Point| {
                        let p = view.to_screen(*p);
                        sk::Point::from_xy(p.x as f32, p.y as f32)
                    };
                    let stops = sk_stops(stops, opacity);
                    let none = sk::Transform::identity();
                    match sk::LinearGradient::new(point(from), point(to), stops, sk::SpreadMode::Pad, none) {
                        Some(shader) => shader,
                        None => return,
                    }
                }
            };
            let paint = sk::Paint { shader, anti_alias: true, ..sk::Paint::default() };
            target.fill_path(&shape, &paint, sk::FillRule::Winding, sk::Transform::identity(), None);
        }
        Prim::Stroke { path: shape, width, color, cap, join, dash } => {
            let Some(shape) = path(&(affine * shape)) else { return };
            let paint = sk::Paint {
                shader: sk::Shader::SolidColor(sk_color(*color, opacity)),
                anti_alias: true,
                ..sk::Paint::default()
            };
            let pattern: Vec<f32> = dash.iter().map(|d| (d * view.scale).max(0.01) as f32).collect();
            let stroke = sk::Stroke {
                width: (width * view.scale) as f32,
                line_cap: match cap {
                    Cap::Round => sk::LineCap::Round,
                    Cap::Butt => sk::LineCap::Butt,
                    Cap::Square => sk::LineCap::Square,
                },
                line_join: match join {
                    Join::Round => sk::LineJoin::Round,
                    Join::Bevel => sk::LineJoin::Bevel,
                    Join::Miter => sk::LineJoin::Miter,
                },
                dash: if pattern.is_empty() { None } else { sk::StrokeDash::new(pattern, 0.0) },
                ..sk::Stroke::default()
            };
            target.stroke_path(&shape, &paint, &stroke, sk::Transform::identity(), None);
        }
        Prim::Image { place, bitmap, .. } => draw_image(target, bitmap, affine * *place, opacity),
    }
}

fn draw_image(target: &mut sk::PixmapMut<'_>, bitmap: &Bitmap, place: Affine, opacity: f64) {
    let Some(size) = sk::IntSize::from_wh(bitmap.width, bitmap.height) else {
        return;
    };
    let mut data = bitmap.rgba.clone();
    for pixel in data.chunks_exact_mut(4) {
        let alpha = u16::from(pixel[3]);
        if alpha != 255 {
            for channel in &mut pixel[..3] {
                *channel = ((u16::from(*channel) * alpha + 127) / 255) as u8;
            }
        }
    }
    let Some(pixmap) = sk::Pixmap::from_vec(data, size) else {
        return;
    };
    let unit = Affine::scale_non_uniform(1.0 / f64::from(bitmap.width), 1.0 / f64::from(bitmap.height));
    let paint = sk::PixmapPaint {
        opacity: opacity as f32,
        quality: sk::FilterQuality::Bicubic,
        ..sk::PixmapPaint::default()
    };
    target.draw_pixmap(0, 0, pixmap.as_ref(), &paint, sk_transform(place * unit), None);
}

/// Un nodo translúcido se compone aparte para que sus trazos no se sumen.
fn draw_node(target: &mut sk::PixmapMut<'_>, node: &Node, view: View) {
    if node.opacity <= 0.0 {
        return;
    }
    if node.opacity >= 1.0 || node.prims.len() == 1 {
        for prim in &node.prims {
            draw_prim(target, prim, node.opacity, view);
        }
        return;
    }
    let grown = node.bounds.grown(2.0 / view.scale);
    let from = view.to_screen(Point::new(grown.x, grown.y));
    let to = view.to_screen(Point::new(grown.right(), grown.bottom()));
    let x0 = from.x.floor().clamp(0.0, f64::from(target.width()));
    let y0 = from.y.floor().clamp(0.0, f64::from(target.height()));
    let x1 = to.x.ceil().clamp(0.0, f64::from(target.width()));
    let y1 = to.y.ceil().clamp(0.0, f64::from(target.height()));
    let Some(mut layer) = sk::Pixmap::new((x1 - x0) as u32, (y1 - y0) as u32) else {
        return;
    };
    let shifted =
        View { origin: Point::new(view.origin.x + x0 / view.scale, view.origin.y + y0 / view.scale), ..view };
    for prim in &node.prims {
        draw_prim(&mut layer.as_mut(), prim, 1.0, shifted);
    }
    let paint = sk::PixmapPaint { opacity: node.opacity as f32, ..sk::PixmapPaint::default() };
    target.draw_pixmap(x0 as i32, y0 as i32, layer.as_ref(), &paint, sk::Transform::identity(), None);
}

/// Dibuja los nodos visibles sobre un lienzo existente.
pub fn draw<'a>(target: &mut sk::PixmapMut<'_>, nodes: impl IntoIterator<Item = &'a Node>, view: View) {
    let visible = view.visible(target.width(), target.height()).grown(1.0 / view.scale);
    for node in nodes {
        if node.bounds.intersects(visible) {
            draw_node(target, node, view);
        }
    }
}

/// Dibuja la escena en una imagen nueva; sin fondo queda transparente.
pub fn render(
    scene: &Scene,
    view: View,
    width: u32,
    height: u32,
    background: Option<Color>,
) -> Option<sk::Pixmap> {
    let mut pixmap = sk::Pixmap::new(width, height)?;
    if let Some(color) = background {
        pixmap.fill(sk_color(color, 1.0));
    }
    draw(&mut pixmap.as_mut(), &scene.nodes, view);
    Some(pixmap)
}
