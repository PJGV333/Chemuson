//! Orbitales: contornos vectoriales fijos, con sombreado por lóbulos.
//!
//! `orbitals.json` contiene la geometría que calculaba la aplicación
//! histórica con sus parámetros por defecto.

use std::collections::HashMap;
use std::sync::LazyLock;

use chemuson_document::{Orbital, Point};
use kurbo::{Affine, BezPath, Shape};
use serde::Deserialize;

use crate::scene::{Color, Paint, Prim};

#[derive(Clone, Copy, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
enum Fill {
    Outline,
    Shaded,
    Solid,
}

#[derive(Deserialize)]
struct Layer {
    part: String,
    paint: Fill,
    #[serde(default)]
    gradient: String,
    #[serde(default)]
    negative: bool,
    #[serde(default)]
    light: String,
}

#[derive(Deserialize)]
struct Glyph {
    label: String,
    scale: f64,
    center: [f64; 2],
    extent: f64,
    outline: Vec<Layer>,
    shaded: Vec<Layer>,
    solid: Vec<Layer>,
    #[serde(deserialize_with = "paths")]
    paths: HashMap<String, BezPath>,
}

fn paths<'de, D: serde::Deserializer<'de>>(input: D) -> Result<HashMap<String, BezPath>, D::Error> {
    let raw = HashMap::<String, String>::deserialize(input)?;
    raw.into_iter()
        .map(|(name, path)| Ok((name, BezPath::from_svg(&path).map_err(serde::de::Error::custom)?)))
        .collect()
}

static GLYPHS: LazyLock<HashMap<String, Glyph>> = LazyLock::new(|| {
    serde_json::from_str(include_str!("orbitals.json")).expect("orbitales incluidos válidos")
});

pub const DEFAULT_KIND: &str = "p_shaded";

/// Tipos en el orden en el que se ofrecen, por filas.
pub const PALETTE: [&[&str]; 4] = [
    &["s_outline", "s_shaded", "p_shaded", "p_solid", "d_shaded", "d_solid"],
    &["torus_outline", "torus_shaded", "torus_solid", "sp3_shaded", "sp3_solid", "dz2_shaded", "dz2_solid"],
    &[
        "sp_lobe_outline",
        "sp_lobe_shaded",
        "sp_lobe_solid",
        "sigma_bonding_shaded",
        "sigma_bonding_solid",
        "pi_bonding_shaded",
        "pi_bonding_solid",
    ],
    &["sp2_outline", "sp2_shaded", "sp2_solid", "fz3_shaded", "fxz2_shaded", "fzx2y2_shaded", "fxyz_shaded"],
];

fn find(kind: &str) -> (&'static Glyph, &'static [Layer], &'static str) {
    let split = |kind: &str| -> Option<_> {
        let (family, style) = kind.rsplit_once('_')?;
        let glyph = GLYPHS.get(family)?;
        match style {
            "outline" => Some((glyph, glyph.outline.as_slice(), "contorno")),
            "shaded" => Some((glyph, glyph.shaded.as_slice(), "sombreado")),
            "solid" => Some((glyph, glyph.solid.as_slice(), "sólido")),
            _ => None,
        }
    };
    split(kind).unwrap_or_else(|| split(DEFAULT_KIND).expect("existe el orbital por defecto"))
}

pub fn display_name(kind: &str) -> String {
    let (glyph, _, style) = find(kind);
    format!("{} ({style})", glyph.label)
}

/// Longitud con la que se inserta un orbital.
pub fn default_extent(kind: &str, bond_length: f64) -> f64 {
    (bond_length * find(kind).0.scale).max(14.0)
}

/// Partes que admiten estilo propio.
pub fn parts(kind: &str) -> Vec<&'static str> {
    let mut names = Vec::new();
    let glyph = find(kind).0;
    for layer in glyph.outline.iter().chain(&glyph.shaded).chain(&glyph.solid) {
        if !names.contains(&layer.part.as_str()) {
            names.push(layer.part.as_str());
        }
    }
    names
}

fn stops(layer: &Layer) -> [(f64, u8); 4] {
    if layer.negative {
        return [(0.0, 0xbc), (0.30, 0x8d), (0.72, 0x4b), (1.0, 0x17)];
    }
    match layer.gradient.as_str() {
        "radial" => [(0.0, 0xf4), (0.30, 0xdd), (0.72, 0xa1), (1.0, 0x6e)],
        "elliptical" => [(0.0, 0xde), (0.30, 0xc1), (0.72, 0x8f), (1.0, 0x66)],
        _ => [(0.0, 0xed), (0.34, 0xd6), (0.72, 0x9b), (1.0, 0x6a)],
    }
}

fn light(direction: &str) -> (f64, f64) {
    let d = std::f64::consts::FRAC_1_SQRT_2;
    match direction {
        "north" => (0.0, -1.0),
        "south" => (0.0, 1.0),
        "east" => (1.0, 0.0),
        "west" => (-1.0, 0.0),
        "northeast" => (d, -d),
        "southeast" => (d, d),
        "southwest" => (-d, d),
        "center" => (0.0, 0.0),
        _ => (-d, -d),
    }
}

fn shade(layer: &Layer, path: &BezPath, own: Option<Color>, opacity: f64) -> Paint {
    let stops = stops(layer)
        .map(|(t, gray)| {
            let color = match own {
                None => Color::rgb(gray, gray, gray),
                Some(color) => {
                    let factor = if layer.negative { 0.82 + t * 0.42 } else { 1.38 - t * 0.62 };
                    if factor >= 1.0 {
                        color.mix(Color::WHITE, (factor - 1.0) * 1.4)
                    } else {
                        color.mix(Color::BLACK, 1.0 - factor)
                    }
                }
            };
            (t, color.with_alpha(opacity))
        })
        .to_vec();
    let bounds = path.bounding_box();
    let center = bounds.center();
    let (vx, vy) = light(&layer.light);
    let (w, h) = (bounds.width(), bounds.height());
    match layer.gradient.as_str() {
        "radial" | "elliptical" => {
            let radius = w.max(h).max(1.0) * 0.92;
            let (mut sx, mut sy) = (1.0, 1.0);
            if layer.gradient == "elliptical" {
                if w >= h {
                    sy = w / h.max(1.0);
                } else {
                    sx = h / w.max(1.0);
                }
            }
            let place = Affine::translate((center.x - vx * radius * 0.18, center.y - vy * radius * 0.18))
                * Affine::scale_non_uniform(radius * sx, radius * sy);
            Paint::Radial { place, stops }
        }
        _ => {
            let (dx, dy) = (vx * w * 0.58, vy * h * 0.58);
            if dx.hypot(dy) < 1e-6 {
                return Paint::Solid(stops[1].1);
            }
            Paint::Linear {
                from: Point::new(center.x - dx, center.y - dy),
                to: Point::new(center.x + dx, center.y + dy),
                stops,
            }
        }
    }
}

pub fn draw(item: &Orbital) -> Vec<Prim> {
    let (glyph, layers, _) = find(&item.kind);
    let (dx, dy) = (item.anchor1.x - item.anchor0.x, item.anchor1.y - item.anchor0.y);
    let extent = dx.hypot(dy);
    let (axis, extent) =
        if extent <= 1e-6 { ((0.0, -1.0), 1.0) } else { ((dx / extent, dy / extent), extent) };
    let scale = extent / glyph.extent;
    let stroke = (scale * 1.9).clamp(1.1, 2.2);
    let place = Affine::new([
        -axis.1 * scale,
        axis.0 * scale,
        -axis.0 * scale,
        -axis.1 * scale,
        item.anchor0.x,
        item.anchor0.y,
    ]) * Affine::translate((-glyph.center[0], -glyph.center[1]));
    layers
        .iter()
        .map(|layer| {
            let own = item.part_styles.get(&layer.part);
            let number = |key: &str| own.and_then(|s| s.get(key)).and_then(|v| v.as_f64());
            let color = own.and_then(|s| s.get("color")).and_then(|v| v.as_str()).and_then(Color::parse);
            let opacity = number("opacity").unwrap_or(1.0).clamp(0.0, 1.0);
            let offset = (number("offset_x").unwrap_or(0.0), number("offset_y").unwrap_or(0.0));
            let path = place * Affine::translate(offset) * &glyph.paths[&layer.part];
            let ink = color.unwrap_or(Color::rgb(0x11, 0x11, 0x11)).with_alpha(opacity);
            match layer.paint {
                Fill::Outline => Prim::stroke(path, stroke, ink),
                Fill::Solid => Prim::fill(path, ink),
                Fill::Shaded => {
                    let paint = shade(layer, &path, color, opacity);
                    Prim::Fill { path, paint }
                }
            }
        })
        .collect()
}
