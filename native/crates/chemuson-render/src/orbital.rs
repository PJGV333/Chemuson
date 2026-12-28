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
    /// Si el lóbulo sombreado lleva además su contorno. Se usa cuando hay
    /// varios lóbulos en el mismo átomo: sin línea, los rellenos se funden
    /// en un solo borrón y no se ve cuántos hay.
    #[serde(default)]
    edge: bool,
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

/// El catálogo: primero lo que se calcula de los armónicos esféricos; lo
/// heredado se queda debajo, para que un documento antiguo siga abriéndose
/// con lo que dibujó quien lo hizo.
static GLYPHS: LazyLock<HashMap<String, Glyph>> = LazyLock::new(|| {
    let mut all: HashMap<String, Glyph> =
        serde_json::from_str(include_str!("orbitals.json")).expect("orbitales incluidos válidos");
    all.extend(computed::catalogue());
    all
});

pub const DEFAULT_KIND: &str = "p_shaded";

/// Tipos en el orden en el que se ofrecen, por filas.
pub const PALETTE: [&[&str]; 4] = [
    &["s_outline", "s_shaded", "p_shaded", "p_solid", "d_shaded", "d_solid", "dz2_shaded", "dz2_solid"],
    &["fz3_shaded", "fxz2_shaded", "f_shaded", "fxyzcut_shaded", "fzx2y2cut_shaded"],
    &[
        "sp_lobe_outline",
        "sp_lobe_shaded",
        "sp_lobe_solid",
        "sp2_lobe_shaded",
        "sp3_lobe_shaded",
        "sp2_shaded",
        "sp3_shaded",
    ],
    &[
        "sigma_bonding_shaded",
        "sigma_bonding_solid",
        "sigma_star_shaded",
        "pi_bonding_shaded",
        "pi_bonding_solid",
        "pi_star_shaded",
    ],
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

/// Si este dibujo lleva de serie el contorno de los lóbulos sombreados.
/// Lo llevan los montajes de varios lóbulos en el mismo átomo, donde sin
/// línea no se ve cuántos hay; un documento puede pedir lo contrario.
pub fn edges_by_default(kind: &str) -> bool {
    find(kind).1.iter().any(|layer| layer.edge)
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

/// El tono del contorno de un lóbulo sombreado: el extremo oscuro de su
/// propio degradado, para que la línea sea del lóbulo y no tinta ajena.
fn edge_color(layer: &Layer, own: Option<Color>) -> Color {
    let (_, gray) = stops(layer)[3];
    match own {
        None => Color::rgb(gray, gray, gray).mix(Color::BLACK, 0.35),
        Some(color) => color.mix(Color::BLACK, 0.45),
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
        .flat_map(|layer| {
            let own = item.part_styles.get(&layer.part);
            let number = |key: &str| own.and_then(|s| s.get(key)).and_then(|v| v.as_f64());
            let color = own.and_then(|s| s.get("color")).and_then(|v| v.as_str()).and_then(Color::parse);
            let opacity = number("opacity").unwrap_or(1.0).clamp(0.0, 1.0);
            let offset = (number("offset_x").unwrap_or(0.0), number("offset_y").unwrap_or(0.0));
            let path = place * Affine::translate(offset) * &glyph.paths[&layer.part];
            let ink = color.unwrap_or(Color::rgb(0x11, 0x11, 0x11)).with_alpha(opacity);
            let one = match layer.paint {
                Fill::Outline => Prim::stroke(path, stroke, ink),
                Fill::Solid => Prim::fill(path, ink),
                Fill::Shaded => {
                    let paint = shade(layer, &path, color, opacity);
                    // El contorno del lóbulo, cuando el dibujo lo pide o el
                    // documento lo manda: con varios lóbulos en el mismo
                    // átomo, los rellenos se funden y sin línea no se ve
                    // cuántos hay.
                    if item.stroke_shaded_lobes.unwrap_or(layer.edge) {
                        let edge = edge_color(layer, color).with_alpha(opacity);
                        return vec![
                            Prim::Fill { path: path.clone(), paint },
                            Prim::stroke(path, stroke * 0.55, edge),
                        ];
                    }
                    Prim::Fill { path, paint }
                }
            };
            vec![one]
        })
        .collect()
}

/// Las formas que se calculan, en lugar de heredarlas.
///
/// Cada familia sale de su función de onda —el módulo [`crate::harmonics`]—
/// y sus lóbulos se reparten en partes con los nombres de siempre, para que
/// un documento antiguo que les hubiera puesto color siga encontrándolas. El
/// signo de la función decide el sombreado: el lóbulo negativo se dibuja
/// oscuro, y eso es la fase.
///
/// Lo que no se calcula y sigue siendo el dibujo heredado: los dos orbitales
/// f de ocho lóbulos —`fxyz` y `fz(x²−y²)`—, que no caben en un corte, y el
/// toroide, que no es un orbital sino una parte de uno. Queda dicho en
/// `docs/native-development/ORBITALS.md`.
mod computed {
    use std::collections::HashMap;

    use kurbo::{Affine, BezPath};

    use super::{Fill, Glyph, Layer};
    use crate::harmonics::{self, Lobe};

    fn layer(part: &str, paint: Fill, gradient: &str, negative: bool, edge: bool) -> Layer {
        Layer {
            part: part.to_owned(),
            paint,
            gradient: gradient.to_owned(),
            negative,
            light: "northwest".to_owned(),
            edge,
        }
    }

    /// Un dibujo terminado: las partes con su forma y su signo.
    fn glyph(
        label: &str,
        scale: f64,
        parts: Vec<(String, BezPath, bool)>,
        gradient: &str,
        edge: bool,
    ) -> Glyph {
        let mut outline = Vec::new();
        let mut shaded = Vec::new();
        let mut solid = Vec::new();
        let mut paths: HashMap<String, BezPath> = HashMap::new();
        for (name, path, positive) in parts {
            if let Some(before) = paths.get_mut(&name) {
                // Dos trozos de la misma parte —el anillo del dz² visto de
                // canto son dos— van juntos en un solo contorno.
                before.extend(path);
                continue;
            }
            outline.push(layer(&name, Fill::Outline, "", !positive, false));
            shaded.push(layer(&name, Fill::Shaded, gradient, !positive, edge));
            solid.push(layer(&name, Fill::Solid, "", !positive, false));
            paths.insert(name, path);
        }
        Glyph {
            label: label.to_owned(),
            scale,
            center: [0.0, 0.0],
            extent: 1.0,
            outline,
            shaded,
            solid,
            paths,
        }
    }

    /// Reparte los lóbulos entre los nombres dados, en el orden en que
    /// salen: de abajo arriba y de izquierda a derecha.
    fn named(lobes: Vec<Lobe>, names: &[&str]) -> Vec<(String, BezPath, bool)> {
        assert_eq!(lobes.len(), names.len(), "{} lóbulos para {names:?}", lobes.len());
        lobes
            .into_iter()
            .zip(names)
            .map(|(lobe, name)| ((*name).to_owned(), lobe.path, lobe.positive))
            .collect()
    }

    /// El lóbulo grande de un híbrido, el que apunta al enlace. Es el único
    /// que se dibuja cuando hay tres o cuatro en el mismo átomo: el pequeño
    /// de atrás queda tapado por los otros.
    fn directed(family: &str) -> BezPath {
        harmonics::lobes(family)
            .into_iter()
            .max_by(|a, b| a.reach.total_cmp(&b.reach))
            .expect("el híbrido tiene lóbulo")
            .path
    }

    /// Gira el lóbulo, lo estrecha de lado y le pone nombre.
    ///
    /// El estrechamiento es una convención de dibujo, no una forma nueva: el
    /// contorno del 10 % de un híbrido es casi tan ancho como largo —la
    /// parte radial tiene cola larga y la angular `1 + λ·cos θ` dirige
    /// poco—, así que tres o cuatro alrededor del mismo átomo se ven como un
    /// borrón. Lo que se estrecha es el dibujo, no la función.
    fn turned(path: &BezPath, degrees: f64, narrow: f64, name: &str) -> (String, BezPath, bool) {
        let about = Affine::rotate(degrees.to_radians())
            * Affine::translate((0.0, -APART))
            * Affine::scale_non_uniform(narrow, 1.0);
        (name.to_owned(), about * path.clone(), true)
    }

    /// Cuánto se estrechan de lado los híbridos de un montaje. Ver
    /// [`turned`].
    const NARROW: f64 = 0.50;

    /// Cuánto se separa del núcleo cada lóbulo de un montaje, en fracción
    /// de su longitud. Los contornos se cruzan menos y se ve dónde empieza
    /// cada uno; lo de en medio sigue siendo el mismo átomo.
    const APART: f64 = 0.06;

    pub fn catalogue() -> HashMap<String, Glyph> {
        let mut all = HashMap::new();
        // `edged` marca los montajes de varios lóbulos: ésos llevan además
        // su contorno.
        let mut add = |key: &str, label: &str, scale: f64, parts, gradient: &str, edged: bool| {
            all.insert(key.to_owned(), glyph(label, scale, parts, gradient, edged));
        };

        // --- Atómicos ---------------------------------------------------
        add("s", "Orbital s", 0.84, named(harmonics::lobes("s"), &["sphere"]), "radial", false);
        add("p", "Orbital p", 0.92, named(harmonics::lobes("p"), &["bottom", "top"]), "linear", false);
        add(
            "d",
            "Orbital d (x²−y²)",
            0.92,
            named(harmonics::lobes("d"), &["bottom", "right", "left", "top"]),
            "linear",
            false,
        );
        add(
            "dz2",
            "Orbital dz²",
            0.98,
            named(harmonics::lobes("dz2"), &["bottom", "ring", "ring", "top"]),
            "linear",
            false,
        );

        // --- Los f que caben en un corte --------------------------------
        add(
            "fz3",
            "Orbital fz³",
            0.98,
            named(
                harmonics::lobes("fz3"),
                &["lobe_1", "ring_lower", "ring_lower", "ring_upper", "ring_upper", "lobe_0"],
            ),
            "linear",
            false,
        );
        let six = ["lobe_0", "lobe_1", "lobe_2", "lobe_3", "lobe_4", "lobe_5"];
        add("fxz2", "Orbital fxz²", 0.98, named(harmonics::lobes("fxz2"), &six), "linear", false);
        // Los dos que no caben en un plano. Se ofrece el corte que los
        // enseña, dicho en el nombre; el dibujo heredado de ocho lóbulos se
        // queda con su clave de siempre para los documentos que lo usaron.
        let four = ["lobe_0", "lobe_1", "lobe_2", "lobe_3"];
        add("fxyzcut", "Orbital fxyz (corte)", 0.98, named(harmonics::lobes("fxyz"), &four), "linear", false);
        add(
            "fzx2y2cut",
            "Orbital fz(x²−y²) (corte)",
            0.98,
            named(harmonics::lobes("fzx2y2"), &four),
            "linear",
            false,
        );
        add("f", "Orbital fx(x²−3y²)", 0.98, named(harmonics::lobes("f"), &six), "linear", false);

        // --- Híbridos ---------------------------------------------------
        add("sp_lobe", "Híbrido sp", 0.88, named(harmonics::lobes("sp_lobe"), &["major"]), "linear", false);
        add(
            "sp2_lobe",
            "Híbrido sp²",
            0.88,
            named(harmonics::lobes("sp2_lobe"), &["minor", "major"]),
            "linear",
            false,
        );
        add(
            "sp3_lobe",
            "Híbrido sp³",
            0.88,
            named(harmonics::lobes("sp3_lobe"), &["minor", "major"]),
            "linear",
            false,
        );
        // Los tres sp² de un carbono trigonal, a 120°.
        let one = directed("sp2_lobe");
        let trigonal = vec![
            turned(&one, 0.0, NARROW, "top"),
            turned(&one, 120.0, NARROW, "left"),
            turned(&one, 240.0, NARROW, "right"),
        ];
        add("sp2", "Tres híbridos sp²", 1.10, trigonal, "linear", true);
        // Y los cuatro sp³ de un carbono tetraédrico, proyectados: tres
        // abiertos a 120° y el cuarto hacia quien mira. El de delante se
        // dibuja más corto porque apunta fuera del papel: eso es el
        // escorzo, no otro orbital más pequeño.
        let one = directed("sp3_lobe");
        let ahead = Affine::scale(0.62) * Affine::rotate(std::f64::consts::PI) * one.clone();
        let tetrahedral = vec![
            turned(&one, 0.0, NARROW, "top"),
            turned(&one, 120.0, NARROW, "left"),
            turned(&one, 240.0, NARROW, "right"),
            turned(&ahead, 0.0, NARROW, "bottom"),
        ];
        add("sp3", "Cuatro híbridos sp³", 1.10, tetrahedral, "linear", true);

        // --- De enlace: dos átomos, en fase y en oposición --------------
        add(
            "sigma_bonding",
            "Sigma enlazante (σ)",
            0.96,
            named(harmonics::bonding("sigma"), &["bond"]),
            "elliptical",
            false,
        );
        add(
            "sigma_star",
            "Sigma antienlazante (σ*)",
            0.96,
            named(harmonics::bonding("sigma_star"), &["minor_left", "minor_right"]),
            "linear",
            false,
        );
        add(
            "pi_bonding",
            "Pi enlazante (π)",
            0.98,
            named(harmonics::bonding("pi"), &["lower", "upper"]),
            "linear",
            false,
        );
        add(
            "pi_star",
            "Pi antienlazante (π*)",
            0.98,
            named(harmonics::bonding("pi_star"), &["lower_left", "lower_right", "upper_left", "upper_right"]),
            "linear",
            false,
        );
        all
    }
}
