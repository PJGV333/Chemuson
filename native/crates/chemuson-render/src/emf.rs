//! Metaarchivo mejorado de Windows (EMF), para el portapapeles de Office.

use chemuson_document::Rect;
use kurbo::{Affine, BezPath, PathEl, Shape};

use crate::scene::{Cap, Color, Join, Paint, Prim, Scene};

/// Unidades lógicas por unidad de escena: conserva los detalles finos.
const UNITS: f64 = 32.0;

struct Writer {
    records: Vec<u8>,
    count: u32,
}

fn int(value: f64) -> i32 {
    value.round().clamp(-2e9, 2e9) as i32
}

impl Writer {
    fn record(&mut self, kind: u32, words: &[i32]) {
        self.records.extend(kind.to_le_bytes());
        self.records.extend((8 + 4 * words.len() as u32).to_le_bytes());
        words.iter().for_each(|w| self.records.extend(w.to_le_bytes()));
        self.count += 1;
    }

    fn path(&mut self, path: &BezPath) {
        self.record(59, &[]); // BEGINPATH
        let mut last = kurbo::Point::ZERO;
        for el in path.elements() {
            let curve = |writer: &mut Writer, a: kurbo::Point, b: kurbo::Point, p: kurbo::Point| {
                let points = [a, b, p].map(|p| [int(p.x), int(p.y)]);
                let words: Vec<i32> =
                    [0, 0, -1, -1, 3].into_iter().chain(points.into_iter().flatten()).collect();
                writer.record(5, &words); // POLYBEZIERTO
            };
            match *el {
                PathEl::MoveTo(p) => {
                    self.record(27, &[int(p.x), int(p.y)]);
                    last = p;
                }
                PathEl::LineTo(p) => {
                    self.record(54, &[int(p.x), int(p.y)]);
                    last = p;
                }
                PathEl::QuadTo(a, p) => {
                    let cubic = kurbo::QuadBez::new(last, a, p).raise();
                    curve(self, cubic.p1, cubic.p2, p);
                    last = p;
                }
                PathEl::CurveTo(a, b, p) => {
                    curve(self, a, b, p);
                    last = p;
                }
                PathEl::ClosePath => self.record(61, &[]),
            }
        }
        self.record(60, &[]); // ENDPATH
    }

    /// Rellena un contorno con un color; EMF clásico no admite transparencia.
    fn fill(&mut self, path: &BezPath, color: Color, opacity: f64) {
        if path.elements().is_empty() {
            return;
        }
        let c = Color::WHITE.mix(Color { a: 255, ..color }, f64::from(color.a) / 255.0 * opacity);
        let value = i32::from(c.r) | i32::from(c.g) << 8 | i32::from(c.b) << 16;
        self.record(39, &[1, 0, value, 0]); // CREATEBRUSHINDIRECT
        self.record(37, &[1]); // SELECTOBJECT
        self.path(path);
        self.record(62, &[0, 0, -1, -1]); // FILLPATH
        self.record(37, &[i32::MIN]); // pincel blanco de reserva
        self.record(40, &[1]); // DELETEOBJECT
    }

    /// Imagen compuesta sobre blanco y recortada por su contorno.
    fn image(&mut self, prim: &Prim, base: Affine, opacity: f64) {
        self.record(33, &[]); // SAVEDC
        let shape = match prim {
            Prim::Fill { path, .. } => base * path,
            Prim::Image { place, .. } => base * *place * kurbo::Rect::new(0.0, 0.0, 1.0, 1.0).to_path(0.1),
            Prim::Stroke { .. } => return,
        };
        self.path(&shape);
        self.record(67, &[5]); // SELECTCLIPPATH
        self.bitmap(prim, base, opacity);
        self.record(34, &[-1]); // RESTOREDC
    }

    fn bitmap(&mut self, prim: &Prim, base: Affine, opacity: f64) {
        let bounds = prim.bounds();
        let area = Rect::new(bounds.x0, bounds.y0, bounds.width(), bounds.height());
        let scale = (2400.0 / area.w.max(area.h).max(1.0)).min(4.0);
        let node = crate::scene::Node::new(
            crate::scene::ObjectRef::Annotation(0),
            0.0,
            opacity,
            vec![unclipped(prim, bounds)],
        );
        let Some(image) = crate::png::image(&Scene { nodes: vec![node] }, area, scale, Some(Color::WHITE))
        else {
            return;
        };
        let (w, h) = (image.width(), image.height());
        let stride = (w as usize * 3).div_ceil(4) * 4;
        let mut bits = vec![0u8; stride * h as usize];
        for y in 0..h as usize {
            let row = &image.pixels()[y * w as usize..][..w as usize];
            let out = &mut bits[(h as usize - 1 - y) * stride..];
            for (x, p) in row.iter().enumerate() {
                out[x * 3..x * 3 + 3].copy_from_slice(&[p.blue(), p.green(), p.red()]);
            }
        }
        let corner = base * kurbo::Point::new(area.x, area.y);
        let far = base * kurbo::Point::new(area.right(), area.bottom());
        let header = [40, w as i32, h as i32, 1 | 24 << 16, 0, bits.len() as i32, 3780, 3780, 0, 0];
        let mut body: Vec<u8> = Vec::new();
        for word in [
            0,
            0,
            -1,
            -1,
            int(corner.x),
            int(corner.y),
            0,
            0,
            w as i32,
            h as i32,
            80,
            40,
            120,
            bits.len() as i32,
        ]
        .into_iter()
        .chain([0, 0x00cc_0020, int(far.x - corner.x), int(far.y - corner.y)])
        .chain(header)
        {
            body.extend(word.to_le_bytes());
        }
        body.extend(bits);
        self.records.extend(81u32.to_le_bytes()); // STRETCHDIBITS
        self.records.extend((8 + body.len() as u32).to_le_bytes());
        self.records.extend(body);
        self.count += 1;
    }
}

/// El degradado ocupa todo el rectángulo; el contorno lo pone el recorte.
fn unclipped(prim: &Prim, bounds: kurbo::Rect) -> Prim {
    match prim {
        Prim::Fill { paint, .. } => {
            Prim::Fill { path: bounds.inflate(1.0, 1.0).to_path(0.1), paint: paint.clone() }
        }
        other => other.clone(),
    }
}

/// Trazo convertido en contorno, con sus guiones y extremos.
fn outline(path: &BezPath, width: f64, cap: Cap, join: Join, dash: &[f64]) -> BezPath {
    let cap = match cap {
        Cap::Round => kurbo::Cap::Round,
        Cap::Butt => kurbo::Cap::Butt,
        Cap::Square => kurbo::Cap::Square,
    };
    let join = match join {
        Join::Round => kurbo::Join::Round,
        Join::Bevel => kurbo::Join::Bevel,
        Join::Miter => kurbo::Join::Miter,
    };
    let mut style = kurbo::Stroke::new(width).with_caps(cap).with_join(join);
    if !dash.is_empty() {
        style = style.with_dashes(0.0, dash.iter().map(|d| d.max(0.01)));
    }
    kurbo::stroke(path.iter(), &style, &kurbo::StrokeOpts::default(), 0.02)
}

pub fn write(scene: &Scene, area: Rect) -> Vec<u8> {
    let base = Affine::scale(UNITS) * Affine::translate((-area.x, -area.y));
    let mut writer = Writer { records: Vec::new(), count: 1 };
    let (w, h) = (int(area.w * UNITS), int(area.h * UNITS));
    writer.record(17, &[8]); // SETMAPMODE anisotrópico
    writer.record(10, &[0, 0]);
    writer.record(9, &[w, h]);
    writer.record(12, &[0, 0]);
    writer.record(11, &[int(area.w), int(area.h)]);
    writer.record(19, &[2]); // relleno por número de vueltas
    writer.record(18, &[1]); // fondo transparente
    for node in scene.nodes.iter().filter(|n| n.opacity > 0.0 && n.bounds.intersects(area)) {
        for prim in &node.prims {
            match prim {
                Prim::Fill { path, paint: Paint::Solid(color) } => {
                    writer.fill(&(base * path), *color, node.opacity)
                }
                Prim::Stroke { path, width, color, cap, join, dash } => {
                    writer.fill(&(base * &outline(path, *width, *cap, *join, dash)), *color, node.opacity);
                }
                // Los degradados y las imágenes van como mapa de bits.
                Prim::Fill { path, .. } if path.bounding_box().area() <= 0.0 => {}
                other => writer.image(other, base, node.opacity),
            }
        }
    }
    writer.record(14, &[0, 16, 20]); // EOF
    let millimeters = |length: f64| int(length * 25.4 / 96.0 * 100.0);
    let mut out: Vec<u8> = Vec::with_capacity(writer.records.len() + 108);
    let mut words = |values: &[i32]| values.iter().for_each(|v| out.extend(v.to_le_bytes()));
    words(&[1, 108, 0, 0, int(area.w) - 1, int(area.h) - 1, 0, 0, millimeters(area.w), millimeters(area.h)]);
    words(&[0x464d_4520, 0x0001_0000, writer.records.len() as i32 + 108, writer.count as i32, 2]);
    // Descripción, paleta y dispositivo de referencia de 96 ppp.
    words(&[0, 0, 0, 3840, 2160, 1016, 572, 0, 0, 0, 1_016_000, 571_500]);
    out.extend(writer.records);
    out
}
