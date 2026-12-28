//! Exportación a SVG. El texto se escribe como contornos: el dibujo es
//! idéntico en cualquier equipo, tenga o no las fuentes.

use std::fmt::Write;

use base64::prelude::{Engine, BASE64_STANDARD};
use chemuson_document::Rect;
use kurbo::{BezPath, PathEl};

use crate::scene::{Cap, Color, Join, Node, Paint, Prim, Scene};

/// Número con tres decimales como mucho, sin ceros sobrantes.
pub(crate) fn number(out: &mut String, value: f64) {
    let rounded = (value * 1000.0).round() / 1000.0;
    // Evita «-0».
    _ = write!(out, "{}", if rounded == 0.0 { 0.0 } else { rounded });
}

fn path_data(path: &BezPath) -> String {
    let mut out = String::new();
    let mut put = |command: char, points: &[kurbo::Point]| {
        out.push(command);
        for (i, p) in points.iter().enumerate() {
            if i > 0 {
                out.push(' ');
            }
            number(&mut out, p.x);
            out.push(',');
            number(&mut out, p.y);
        }
    };
    for el in path.elements() {
        match *el {
            PathEl::MoveTo(p) => put('M', &[p]),
            PathEl::LineTo(p) => put('L', &[p]),
            PathEl::QuadTo(a, p) => put('Q', &[a, p]),
            PathEl::CurveTo(a, b, p) => put('C', &[a, b, p]),
            PathEl::ClosePath => put('Z', &[]),
        }
    }
    out
}

fn paint(out: &mut String, name: &str, color: Color) {
    _ = write!(out, " {name}=\"{}\"", color.hex());
    if color.a != 255 {
        _ = write!(out, " {name}-opacity=\"");
        number(out, f64::from(color.a) / 255.0);
        out.push('"');
    }
}

fn stops(out: &mut String, stops: &[(f64, Color)]) {
    for (at, color) in stops {
        out.push_str("<stop offset=\"");
        number(out, *at);
        out.push('"');
        _ = write!(out, " stop-color=\"{}\"", color.hex());
        if color.a != 255 {
            out.push_str(" stop-opacity=\"");
            number(out, f64::from(color.a) / 255.0);
            out.push('"');
        }
        out.push_str("/>");
    }
}

struct Writer {
    body: String,
    defs: String,
    gradients: usize,
}

impl Writer {
    fn gradient(&mut self, fill: &Paint) -> String {
        self.gradients += 1;
        let id = format!("g{}", self.gradients);
        let mut list = String::new();
        let defs = &mut self.defs;
        match fill {
            Paint::Solid(_) => {}
            Paint::Radial { place, stops: colors } => {
                stops(&mut list, colors);
                _ = write!(
                    defs,
                    "<radialGradient id=\"{id}\" gradientUnits=\"userSpaceOnUse\" cx=\"0\" cy=\"0\" r=\"1\""
                );
                defs.push_str(" gradientTransform=\"matrix(");
                matrix(defs, *place);
                _ = write!(defs, ")\">{list}</radialGradient>");
            }
            Paint::Linear { from, to, stops: colors } => {
                stops(&mut list, colors);
                _ = write!(defs, "<linearGradient id=\"{id}\" gradientUnits=\"userSpaceOnUse\"");
                for (name, value) in [("x1", from.x), ("y1", from.y), ("x2", to.x), ("y2", to.y)] {
                    _ = write!(defs, " {name}=\"");
                    number(defs, value);
                    defs.push('"');
                }
                _ = write!(defs, ">{list}</linearGradient>");
            }
        }
        id
    }

    fn prim(&mut self, prim: &Prim) {
        match prim {
            Prim::Fill { path, paint: fill } => {
                let fill = match fill {
                    Paint::Solid(color) => {
                        let mut out = String::new();
                        paint(&mut out, "fill", *color);
                        out
                    }
                    gradient => format!(" fill=\"url(#{})\"", self.gradient(gradient)),
                };
                _ = writeln!(self.body, "<path d=\"{}\"{fill}/>", path_data(path));
            }
            Prim::Stroke { path, width, color, cap, join, dash } => {
                let out = &mut self.body;
                _ = write!(out, "<path d=\"{}\" fill=\"none\" stroke-width=\"", path_data(path));
                number(out, *width);
                out.push('"');
                paint(out, "stroke", *color);
                // El plano es el valor por omisión de SVG: no se escribe.
                match cap {
                    Cap::Round => out.push_str(" stroke-linecap=\"round\""),
                    Cap::Square => out.push_str(" stroke-linecap=\"square\""),
                    Cap::Butt => {}
                }
                match join {
                    Join::Round => out.push_str(" stroke-linejoin=\"round\""),
                    Join::Bevel => out.push_str(" stroke-linejoin=\"bevel\""),
                    // El angular es el valor por omisión; se escribe el
                    // límite para que una punta no se dispare.
                    Join::Miter => out.push_str(" stroke-miterlimit=\"4\""),
                }
                if !dash.is_empty() {
                    out.push_str(" stroke-dasharray=\"");
                    for (i, value) in dash.iter().enumerate() {
                        if i > 0 {
                            out.push(' ');
                        }
                        number(out, *value);
                    }
                    out.push('"');
                }
                out.push_str("/>\n");
            }
            Prim::Image { place, bitmap, source, mime_type } => {
                let known = ["image/png", "image/jpeg", "image/gif", "image/webp", "image/svg+xml"];
                let (kind, data) = if known.contains(&mime_type.as_str()) {
                    (mime_type.as_str(), BASE64_STANDARD.encode(source))
                } else {
                    (
                        "image/png",
                        BASE64_STANDARD.encode(crate::png::encode_bitmap(bitmap).unwrap_or_default()),
                    )
                };
                let out = &mut self.body;
                let (w, h) = (bitmap.width, bitmap.height);
                _ = write!(
                    out,
                    "<image width=\"{w}\" height=\"{h}\" preserveAspectRatio=\"none\" transform=\"matrix("
                );
                matrix(
                    out,
                    *place * kurbo::Affine::scale_non_uniform(1.0 / f64::from(w), 1.0 / f64::from(h)),
                );
                _ = writeln!(out, ")\" xlink:href=\"data:{kind};base64,{data}\"/>");
            }
        }
    }

    fn node(&mut self, node: &Node) {
        let group = node.opacity < 1.0;
        if group {
            self.body.push_str("<g opacity=\"");
            number(&mut self.body, node.opacity);
            self.body.push_str("\">\n");
        }
        node.prims.iter().for_each(|prim| self.prim(prim));
        if group {
            self.body.push_str("</g>\n");
        }
    }
}

fn matrix(out: &mut String, place: kurbo::Affine) {
    for (i, value) in place.as_coeffs().into_iter().enumerate() {
        if i > 0 {
            out.push(' ');
        }
        // Las matrices de imágenes diminutas necesitan más precisión.
        _ = write!(out, "{}", (value * 1e6).round() / 1e6);
    }
}

/// Escribe la zona pedida. Una unidad de escena es un píxel CSS (1/96 in).
pub fn write(scene: &Scene, area: Rect, background: Option<Color>) -> String {
    let mut writer = Writer { body: String::new(), defs: String::new(), gradients: 0 };
    for node in scene.nodes.iter().filter(|node| node.opacity > 0.0 && node.bounds.intersects(area)) {
        writer.node(node);
    }
    let mut out = String::from(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" \
         xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"",
    );
    number(&mut out, area.w);
    out.push_str("\" height=\"");
    number(&mut out, area.h);
    out.push_str("\" viewBox=\"");
    for value in [area.x, area.y, area.w, area.h] {
        number(&mut out, value);
        out.push(' ');
    }
    out.pop();
    out.push_str("\">\n");
    if !writer.defs.is_empty() {
        _ = writeln!(out, "<defs>{}</defs>", writer.defs);
    }
    if let Some(color) = background {
        out.push_str("<rect");
        for (name, value) in [("x", area.x), ("y", area.y), ("width", area.w), ("height", area.h)] {
            _ = write!(out, " {name}=\"");
            number(&mut out, value);
            out.push('"');
        }
        paint(&mut out, "fill", color);
        out.push_str("/>\n");
    }
    out.push_str(&writer.body);
    out.push_str("</svg>\n");
    out
}
