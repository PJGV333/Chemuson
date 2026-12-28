//! Exportación a PDF vectorial de una o varias páginas.

use std::fmt::Write;

use chemuson_document::Rect;
use kurbo::{Affine, BezPath, PathEl};
use miniz_oxide::deflate::compress_to_vec_zlib;

use crate::scene::{Bitmap, Cap, Color, Join, Paint, Prim, Scene};

/// Puntos PDF por unidad de escena.
pub const POINTS: f64 = 72.0 / 96.0;

/// Página: qué zona de la escena muestra y dónde cae en el papel.
#[derive(Clone, Copy, Debug)]
pub struct Page {
    /// Tamaño del papel en puntos.
    pub width: f64,
    pub height: f64,
    /// Zona de la escena que se dibuja.
    pub area: Rect,
    /// Esquina superior izquierda de la zona en el papel, en puntos.
    pub left: f64,
    pub top: f64,
    /// Puntos por unidad de escena.
    pub scale: f64,
}

impl Page {
    /// Página del tamaño exacto de la zona.
    pub fn fitted(area: Rect) -> Page {
        Page { width: area.w * POINTS, height: area.h * POINTS, area, left: 0.0, top: 0.0, scale: POINTS }
    }
}

#[derive(Default)]
struct File {
    objects: Vec<Vec<u8>>,
}

impl File {
    fn reserve(&mut self) -> usize {
        self.objects.push(Vec::new());
        self.objects.len()
    }
    fn set(&mut self, id: usize, body: Vec<u8>) {
        self.objects[id - 1] = body;
    }
    fn add(&mut self, body: String) -> usize {
        let id = self.reserve();
        self.set(id, body.into_bytes());
        id
    }
    fn stream(&mut self, dictionary: &str, data: &[u8]) -> usize {
        let packed = compress_to_vec_zlib(data, 6);
        let mut body = format!("<< {dictionary} /Filter /FlateDecode /Length {} >>\nstream\n", packed.len())
            .into_bytes();
        body.extend(packed);
        body.extend(b"\nendstream");
        let id = self.reserve();
        self.set(id, body);
        id
    }

    fn finish(self, root: usize, info: usize) -> Vec<u8> {
        let mut out = b"%PDF-1.7\n%\xe2\xe3\xcf\xd3\n".to_vec();
        let mut offsets = Vec::new();
        for (index, body) in self.objects.iter().enumerate() {
            offsets.push(out.len());
            out.extend(format!("{} 0 obj\n", index + 1).bytes());
            out.extend(body);
            out.extend(b"\nendobj\n");
        }
        let start = out.len();
        let mut tail = format!("xref\n0 {}\n0000000000 65535 f \n", offsets.len() + 1);
        for offset in &offsets {
            _ = writeln!(tail, "{offset:010} 00000 n ");
        }
        _ = write!(
            tail,
            "trailer\n<< /Size {} /Root {root} 0 R /Info {info} 0 R >>\nstartxref\n{start}\n%%EOF\n",
            offsets.len() + 1
        );
        out.extend(tail.bytes());
        out
    }
}

/// Contenido de una página o de un grupo, con los recursos que usa.
#[derive(Default)]
struct Content {
    ops: String,
    states: Vec<(String, usize)>,
    patterns: Vec<(String, usize)>,
    objects: Vec<(String, usize)>,
}

fn numbers(out: &mut String, values: &[f64]) {
    for value in values {
        let rounded = (value * 10_000.0).round() / 10_000.0;
        _ = write!(out, "{} ", if rounded == 0.0 { 0.0 } else { rounded });
    }
}

fn rgb(color: Color) -> [f64; 3] {
    [color.r, color.g, color.b].map(|c| f64::from(c) / 255.0)
}

impl Content {
    fn path(&mut self, path: &BezPath) {
        let mut last = kurbo::Point::ZERO;
        for el in path.elements() {
            match *el {
                PathEl::MoveTo(p) => {
                    numbers(&mut self.ops, &[p.x, p.y]);
                    self.ops.push_str("m\n");
                    last = p;
                }
                PathEl::LineTo(p) => {
                    numbers(&mut self.ops, &[p.x, p.y]);
                    self.ops.push_str("l\n");
                    last = p;
                }
                PathEl::QuadTo(a, p) => {
                    let cubic = kurbo::QuadBez::new(last, a, p).raise();
                    numbers(&mut self.ops, &[cubic.p1.x, cubic.p1.y, cubic.p2.x, cubic.p2.y, p.x, p.y]);
                    self.ops.push_str("c\n");
                    last = p;
                }
                PathEl::CurveTo(a, b, p) => {
                    numbers(&mut self.ops, &[a.x, a.y, b.x, b.y, p.x, p.y]);
                    self.ops.push_str("c\n");
                    last = p;
                }
                PathEl::ClosePath => self.ops.push_str("h\n"),
            }
        }
    }

    fn state(&mut self, file: &mut File, alpha: f64) {
        let key = format!("a{}", (alpha * 255.0).round() as u32);
        if !self.states.iter().any(|(name, _)| *name == key) {
            let id = file.add(format!("<< /Type /ExtGState /ca {alpha:.4} /CA {alpha:.4} >>"));
            self.states.push((key.clone(), id));
        }
        _ = writeln!(self.ops, "/{key} gs");
    }

    /// Degradado como patrón. Las paradas translúcidas se mezclan con blanco.
    fn gradient(&mut self, file: &mut File, paint: &Paint, base: Affine) {
        let (kind, coords, place, stops) = match paint {
            Paint::Solid(_) => return,
            Paint::Radial { place, stops } => (3, "0 0 0 0 0 1".to_owned(), base * *place, stops),
            Paint::Linear { from, to, stops } => {
                let mut coords = String::new();
                numbers(&mut coords, &[from.x, from.y, to.x, to.y]);
                (2, coords, base, stops)
            }
        };
        let color = |c: Color| {
            let mut out = String::new();
            let opaque = Color::WHITE.mix(Color { a: 255, ..c }, f64::from(c.a) / 255.0);
            numbers(&mut out, &rgb(opaque));
            out
        };
        let pieces: Vec<String> = stops
            .windows(2)
            .map(|w| {
                format!(
                    "<< /FunctionType 2 /Domain [0 1] /C0 [{}] /C1 [{}] /N 1 >>",
                    color(w[0].1),
                    color(w[1].1)
                )
            })
            .collect();
        let mut bounds = String::new();
        numbers(&mut bounds, &stops[1..stops.len() - 1].iter().map(|s| s.0).collect::<Vec<_>>());
        let function = format!(
            "<< /FunctionType 3 /Domain [0 1] /Functions [{}] /Bounds [{bounds}] /Encode [{}] >>",
            pieces.join(" "),
            "0 1 ".repeat(pieces.len())
        );
        let mut matrix = String::new();
        numbers(&mut matrix, &place.as_coeffs());
        let id = file.add(format!(
            "<< /Type /Pattern /PatternType 2 /Matrix [{matrix}] /Shading << /ShadingType {kind} /ColorSpace /DeviceRGB \
             /Coords [{coords}] /Function {function} /Extend [true true] >> >>"
        ));
        let name = format!("p{id}");
        _ = writeln!(self.ops, "/Pattern cs /{name} scn");
        self.patterns.push((name, id));
    }

    fn prim(&mut self, file: &mut File, prim: &Prim, base: Affine, page: Affine) {
        self.ops.push_str("q\n");
        let transform = |ops: &mut String, matrix: Affine| {
            numbers(ops, &matrix.as_coeffs());
            ops.push_str("cm\n");
        };
        match prim {
            Prim::Fill { path, paint } => {
                match paint {
                    Paint::Solid(color) => {
                        if color.a != 255 {
                            self.state(file, f64::from(color.a) / 255.0);
                        }
                        numbers(&mut self.ops, &rgb(*color));
                        self.ops.push_str("rg\n");
                    }
                    gradient => self.gradient(file, gradient, page),
                }
                self.path(&(base * path));
                self.ops.push_str("f\n");
            }
            Prim::Stroke { path, width, color, cap, join, dash } => {
                if color.a != 255 {
                    self.state(file, f64::from(color.a) / 255.0);
                }
                numbers(&mut self.ops, &rgb(*color));
                self.ops.push_str("RG\n");
                let scale = base.determinant().abs().sqrt();
                numbers(&mut self.ops, &[width * scale]);
                let cap = match cap {
                    Cap::Butt => 0,
                    Cap::Round => 1,
                    Cap::Square => 2,
                };
                let join = match join {
                    Join::Miter => 0,
                    Join::Round => 1,
                    Join::Bevel => 2,
                };
                _ = writeln!(self.ops, "w {cap} J {join} j");
                if !dash.is_empty() {
                    self.ops.push('[');
                    numbers(&mut self.ops, &dash.iter().map(|d| d * scale).collect::<Vec<_>>());
                    self.ops.push_str("] 0 d\n");
                }
                self.path(&(base * path));
                self.ops.push_str("S\n");
            }
            Prim::Image { place, bitmap, .. } => {
                let id = image(file, bitmap);
                // El cuadrado unidad de una imagen PDF tiene el origen abajo.
                transform(&mut self.ops, base * *place * Affine::new([1.0, 0.0, 0.0, -1.0, 0.0, 1.0]));
                _ = writeln!(self.ops, "/x{id} Do");
                self.objects.push((format!("x{id}"), id));
            }
        }
        self.ops.push_str("Q\n");
    }

    fn resources(&self) -> String {
        let mut out = String::from("<<");
        for (key, entries) in
            [("ExtGState", &self.states), ("Pattern", &self.patterns), ("XObject", &self.objects)]
        {
            if !entries.is_empty() {
                _ = write!(out, " /{key} <<");
                for (name, id) in entries {
                    _ = write!(out, " /{name} {id} 0 R");
                }
                out.push_str(" >>");
            }
        }
        out.push_str(" >>");
        out
    }
}

fn image(file: &mut File, bitmap: &Bitmap) -> usize {
    let size = format!(
        "/Type /XObject /Subtype /Image /Width {} /Height {} /BitsPerComponent 8",
        bitmap.width, bitmap.height
    );
    let alpha: Vec<u8> = bitmap.rgba.chunks_exact(4).map(|p| p[3]).collect();
    let mask = if alpha.iter().all(|a| *a == 255) {
        String::new()
    } else {
        let id = file.stream(&format!("{size} /ColorSpace /DeviceGray"), &alpha);
        format!(" /SMask {id} 0 R")
    };
    let colors: Vec<u8> = bitmap.rgba.chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
    file.stream(&format!("{size} /ColorSpace /DeviceRGB{mask}"), &colors)
}

/// Texto PDF en UTF-16 para títulos con acentos.
fn text(value: &str) -> String {
    let mut out = String::from("<FEFF");
    for unit in value.encode_utf16() {
        _ = write!(out, "{unit:04X}");
    }
    out.push('>');
    out
}

pub fn write(scene: &Scene, pages: &[Page], background: Option<Color>, title: &str) -> Vec<u8> {
    let mut file = File::default();
    let (catalog, tree) = (file.reserve(), file.reserve());
    let mut kids = String::new();
    for page in pages {
        // De escena a papel, con el eje vertical hacia arriba.
        let base = Affine::new([
            page.scale,
            0.0,
            0.0,
            -page.scale,
            page.left - page.area.x * page.scale,
            page.height - page.top + page.area.y * page.scale,
        ]);
        let mut content = Content::default();
        let clip = (page.left, page.height - page.top - page.area.h * page.scale);
        numbers(&mut content.ops, &[clip.0, clip.1, page.area.w * page.scale, page.area.h * page.scale]);
        content.ops.push_str("re W n\n");
        if let Some(color) = background {
            numbers(&mut content.ops, &rgb(color));
            content.ops.push_str("rg\n");
            numbers(&mut content.ops, &[0.0, 0.0, page.width, page.height]);
            content.ops.push_str("re f\n");
        }
        for node in scene.nodes.iter().filter(|n| n.opacity > 0.0 && n.bounds.intersects(page.area)) {
            if node.opacity >= 1.0 {
                node.prims.iter().for_each(|prim| content.prim(&mut file, prim, base, base));
                continue;
            }
            // Un objeto translúcido es un grupo: sus trazos no se suman.
            let mut group = Content::default();
            node.prims.iter().for_each(|prim| group.prim(&mut file, prim, base, base));
            let mut size = String::new();
            numbers(&mut size, &[0.0, 0.0, page.width, page.height]);
            let id = file.stream(
                &format!(
                    "/Type /XObject /Subtype /Form /BBox [{size}] /Group << /S /Transparency >> /Resources {}",
                    group.resources()
                ),
                group.ops.as_bytes(),
            );
            content.ops.push_str("q\n");
            content.state(&mut file, node.opacity);
            _ = writeln!(content.ops, "/x{id} Do\nQ");
            content.objects.push((format!("x{id}"), id));
        }
        let stream = file.stream("", content.ops.as_bytes());
        let mut size = String::new();
        numbers(&mut size, &[0.0, 0.0, page.width, page.height]);
        let id = file.add(format!(
            "<< /Type /Page /Parent {tree} 0 R /MediaBox [{size}] /Resources {} /Contents {stream} 0 R >>",
            content.resources()
        ));
        _ = write!(kids, "{id} 0 R ");
    }
    file.set(catalog, format!("<< /Type /Catalog /Pages {tree} 0 R >>").into_bytes());
    file.set(tree, format!("<< /Type /Pages /Kids [{kids}] /Count {} >>", pages.len()).into_bytes());
    let info = file.add(format!("<< /Title {} /Producer (ChemUSON) >>", text(title)));
    file.finish(catalog, info)
}
