//! Dibuja un modelo molecular con esferas y cilindros sombreados.
//!
//! Todo se calcula en la CPU: no hace falta OpenGL ni otro proceso. Con la
//! proyección paralela cada esfera y cada cilindro tiene una fórmula directa
//! para la profundidad y la luz de cada píxel.

use chemuson_chemistry::model3d::Model;

type Vector = [f64; 3];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Style {
    #[default]
    Balls,
    Sticks,
    Space,
    Wire,
}

/// Desde dónde se mira.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    /// Filas de la matriz de giro: derecha, arriba y hacia el observador.
    pub axes: [Vector; 3],
    pub center: Vector,
    /// Puntos por ångström.
    pub scale: f64,
}

impl Default for Camera {
    fn default() -> Self {
        Self { axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], center: [0.0; 3], scale: 30.0 }
    }
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: Vector) -> Vector {
    let n = dot(a, a).sqrt();
    if n > 1e-9 {
        a.map(|v| v / n)
    } else {
        [0.0, 0.0, 1.0]
    }
}

impl Camera {
    /// Coordenadas de pantalla en Å: derecha, arriba, hacia fuera.
    pub fn view(&self, p: Vector) -> Vector {
        let v = [p[0] - self.center[0], p[1] - self.center[1], p[2] - self.center[2]];
        self.axes.map(|axis| dot(axis, v))
    }

    /// Gira como una bola bajo el puntero; los ángulos van en radianes.
    pub fn orbit(&mut self, right: f64, down: f64) {
        let [x, y, z] = self.axes;
        let mix = |a: Vector, b: Vector, t: f64| -> Vector {
            let (sin, cos) = t.sin_cos();
            std::array::from_fn(|i| a[i] * cos + b[i] * sin)
        };
        let z = mix(z, x, -right);
        let (y, z) = (mix(y, z, -down), mix(z, y, down));
        // Se repone la perpendicularidad que se pierde al redondear.
        let z = unit(z);
        let x = unit(cross(y, z));
        self.axes = [x, cross(z, x), z];
    }

    /// Coloca el modelo como en el papel: cada átomo hacia donde está dibujado.
    pub fn like_paper(model: &Model, paper: &[(usize, f64, f64)]) -> Self {
        let n = model.atoms.len().max(1) as f64;
        let center: Vector = std::array::from_fn(|i| model.atoms.iter().map(|a| a.at[i]).sum::<f64>() / n);
        let mut camera = Camera { center, ..Camera::default() };
        let m = paper.len() as f64;
        if paper.len() < 3 {
            return camera;
        }
        let flat = (paper.iter().map(|p| p.1).sum::<f64>() / m, paper.iter().map(|p| p.2).sum::<f64>() / m);
        let middle: Vector =
            std::array::from_fn(|i| paper.iter().map(|p| model.atoms[p.0].at[i]).sum::<f64>() / m);
        // Correlación entre el papel (x a la derecha, y hacia arriba) y el modelo.
        let mut rows = [[0.0; 3]; 2];
        for (index, x, y) in paper {
            for i in 0..3 {
                let v = model.atoms[*index].at[i] - middle[i];
                rows[0][i] += (x - flat.0) * v;
                rows[1][i] -= (y - flat.1) * v;
            }
        }
        // La base ortonormal más próxima a esas dos direcciones.
        for _ in 0..60 {
            let (a, b) = (unit(rows[0]), unit(rows[1]));
            let overlap = dot(a, b) / 2.0;
            rows = [
                std::array::from_fn(|i| a[i] - overlap * b[i]),
                std::array::from_fn(|i| b[i] - overlap * a[i]),
            ];
        }
        let (x, y) = (unit(rows[0]), unit(rows[1]));
        if dot(x, y).abs() < 0.01 {
            camera.axes = [x, y, cross(x, y)];
        }
        camera
    }

    /// Escala con la que el modelo cabe en `width` × `height` puntos.
    pub fn fit(&mut self, model: &Model, style: Style, (width, height): (f64, f64)) {
        let (mut x, mut y) = (0.0f64, 0.0f64);
        for atom in &model.atoms {
            let [u, v, w] = self.view(atom.at);
            let r = radius(&atom.element, style);
            // Se deja sitio para poder girar sin que se salga.
            x = x.max(u.hypot(w * 0.5) + r);
            y = y.max(v.hypot(w * 0.5) + r);
        }
        self.scale = (width / (2.0 * x + 0.4)).min(height / (2.0 * y + 0.4)).clamp(2.0, 90.0);
    }
}

fn van_der_waals(element: &str) -> f64 {
    match element {
        "H" => 1.2,
        "C" => 1.7,
        "N" => 1.55,
        "O" => 1.52,
        "F" => 1.47,
        "P" | "S" => 1.8,
        "Cl" => 1.75,
        "Br" => 1.85,
        "I" => 1.98,
        "Si" => 2.1,
        "B" => 1.92,
        _ => 2.0,
    }
}

const STICK: f64 = 0.13;

pub fn radius(element: &str, style: Style) -> f64 {
    match style {
        Style::Balls => van_der_waals(element) * if element == "H" { 0.22 } else { 0.25 },
        Style::Sticks => STICK,
        Style::Space => van_der_waals(element),
        Style::Wire => 0.035,
    }
}

pub fn color(element: &str) -> [f64; 3] {
    let hex = match element {
        "H" => 0xF2F2F2,
        "C" => 0x6B7078,
        "N" => 0x3A5CF5,
        "O" => 0xE8211D,
        "F" => 0x7CCB4A,
        "P" => 0xF08A24,
        "S" => 0xE8C420,
        "Cl" => 0x2EBF3A,
        "Br" => 0x9A2B2B,
        "I" => 0x8A1C9A,
        "B" => 0xE8A898,
        "Si" => 0xC9A878,
        "Na" | "K" | "Li" => 0x9B5CD6,
        _ => 0x4E9AA6,
    };
    [16, 8, 0].map(|shift| f64::from((hex >> shift) & 0xFF_u32))
}

struct Canvas {
    width: usize,
    height: usize,
    pixels: Vec<[f32; 3]>,
    depth: Vec<f32>,
    /// Profundidades del modelo, para apagar lo que queda lejos.
    near: f64,
    far: f64,
    fog: [f64; 3],
}

impl Canvas {
    fn put(&mut self, x: usize, y: usize, z: f64, normal: Vector, color: [f64; 3], shiny: bool) {
        let index = y * self.width + x;
        if self.depth[index] >= z as f32 {
            return;
        }
        self.depth[index] = z as f32;
        const LIGHT: Vector = [-0.408, 0.528, 0.745];
        // A medio camino entre la luz y el observador.
        const HALF: Vector = [-0.218, 0.283, 0.934];
        let diffuse = dot(normal, LIGHT).max(0.0);
        let glow = if shiny { 105.0 * dot(normal, HALF).max(0.0).powi(48) } else { 0.0 };
        let light = 0.42 + 0.66 * diffuse;
        // El borde se oscurece para separar unos átomos de otros.
        let rim = 0.62 + 0.38 * normal[2].max(0.0).sqrt();
        let haze = 0.42 * ((self.near - z) / (self.near - self.far).max(1e-6)).clamp(0.0, 1.0);
        self.pixels[index] = std::array::from_fn(|i| {
            let lit = (color[i] * light * rim + glow).min(255.0);
            (lit + (self.fog[i] - lit) * haze) as f32
        });
    }

    /// Píxeles que toca un rectángulo, dentro del lienzo.
    fn span(&self, x: (f64, f64), y: (f64, f64)) -> (std::ops::Range<usize>, std::ops::Range<usize>) {
        let clip = |v: f64, limit: usize| v.clamp(0.0, limit as f64) as usize;
        (
            clip(x.0.floor(), self.width)..clip(x.1.ceil(), self.width),
            clip(y.0.floor(), self.height)..clip(y.1.ceil(), self.height),
        )
    }

    fn sphere(&mut self, [cx, cy, cz]: Vector, r: f64, color: [f64; 3]) {
        let (columns, rows) = self.span((cx - r, cx + r + 1.0), (cy - r, cy + r + 1.0));
        for y in rows {
            for x in columns.clone() {
                let (dx, dy) = (x as f64 + 0.5 - cx, y as f64 + 0.5 - cy);
                let left = r * r - dx * dx - dy * dy;
                if left > 0.0 {
                    let h = left.sqrt();
                    self.put(x, y, cz + h, [dx / r, -dy / r, h / r], color, true);
                }
            }
        }
    }

    /// Cilindro entre dos puntos, cada mitad de un color.
    fn cylinder(&mut self, a: Vector, b: Vector, r: f64, colors: [[f64; 3]; 2]) {
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let length = dot(d, d).sqrt();
        let flat = d[0].hypot(d[1]);
        if flat < 1e-6 * length.max(1.0) {
            return;
        }
        let (ux, uy) = (d[0] / flat, d[1] / flat);
        let (slope, rise) = (flat / length, d[2] / length);
        let (columns, rows) = self.span(
            (a[0].min(b[0]) - r, a[0].max(b[0]) + r + 1.0),
            (a[1].min(b[1]) - r, a[1].max(b[1]) + r + 1.0),
        );
        for y in rows {
            for x in columns.clone() {
                let (px, py) = (x as f64 + 0.5 - a[0], y as f64 + 0.5 - a[1]);
                let side = py * ux - px * uy;
                if side.abs() >= r {
                    continue;
                }
                let h = (r * r - side * side).sqrt();
                // `h` se levanta en la dirección perpendicular al eje.
                let along = (px * ux + py * uy + h * rise) / slope;
                if !(0.0..=length).contains(&along) {
                    continue;
                }
                let z = a[2] + along * rise + h * slope;
                let normal =
                    [(-side * uy - h * rise * ux) / r, -(side * ux - h * rise * uy) / r, h * slope / r];
                self.put(x, y, z, normal, colors[usize::from(along > length / 2.0)], true);
            }
        }
    }
}

/// Cómo se quiere la imagen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shot {
    pub camera: Camera,
    pub style: Style,
    pub hydrogens: bool,
    /// Tamaño en píxeles y cuántos hay por punto.
    pub size: (usize, usize),
    pub scale: f64,
    pub background: [u8; 3],
    /// Bordes suavizados.
    pub fine: bool,
}

/// Imagen RGB del modelo.
pub fn draw(model: &Model, shot: &Shot) -> Vec<u8> {
    let Shot { camera, style, hydrogens, size: (width, height), scale, background, fine } = *shot;
    let samples = if fine { 2 } else { 1 };
    let (w, h) = (width * samples, height * samples);
    let unit_px = camera.scale * scale * samples as f64;
    let place = |p: Vector| -> Vector {
        let [x, y, z] = camera.view(p);
        [w as f64 / 2.0 + x * unit_px, h as f64 / 2.0 - y * unit_px, z * unit_px]
    };
    let shown: Vec<bool> = model.atoms.iter().map(|atom| hydrogens || atom.element != "H").collect();
    let points: Vec<Vector> = model.atoms.iter().map(|atom| place(atom.at)).collect();
    let depths = || points.iter().zip(&shown).filter(|(_, shown)| **shown).map(|(p, _)| p[2]);
    let base = background.map(f64::from);
    let mut canvas = Canvas {
        width: w,
        height: h,
        pixels: vec![base.map(|v| v as f32); w * h],
        depth: vec![f32::MIN; w * h],
        near: depths().fold(f64::MIN, f64::max) + unit_px,
        far: depths().fold(f64::MAX, f64::min) - unit_px,
        fog: base,
    };
    if style != Style::Space {
        for bond in model.bonds.iter().filter(|bond| shown[bond.a] && shown[bond.b]) {
            let colors = [color(&model.atoms[bond.a].element), color(&model.atoms[bond.b].element)];
            let (a, b) = (points[bond.a], points[bond.b]);
            let (r, gap) = match (style, bond.order) {
                (Style::Wire, 1) => (0.03, 0.0),
                (Style::Wire, 2) => (0.03, 0.08),
                (Style::Wire, _) => (0.03, 0.12),
                (_, 2) => (0.075, 0.115),
                (_, 3) => (0.06, 0.16),
                _ => (STICK, 0.0),
            };
            let across = across(model, bond.a, bond.b);
            let across: Vector = camera.axes.map(|axis| dot(axis, across));
            let offsets: &[f64] = match bond.order {
                2 => &[-1.0, 1.0],
                3 => &[-1.0, 0.0, 1.0],
                _ => &[0.0],
            };
            for offset in offsets {
                let k = offset * gap * unit_px;
                let shift = |p: Vector| [p[0] + across[0] * k, p[1] - across[1] * k, p[2] + across[2] * k];
                let r = (r * unit_px).max(0.7 * samples as f64);
                canvas.cylinder(shift(a), shift(b), r, colors);
            }
        }
    }
    for (index, atom) in model.atoms.iter().enumerate().filter(|(index, _)| shown[*index]) {
        let multiple = model.bonds.iter().any(|b| (b.a == index || b.b == index) && b.order > 1);
        // Con varillas, un doble enlace necesita una bola que lo una.
        let r = match style {
            Style::Sticks if multiple => 0.19,
            Style::Wire => 0.045,
            _ => radius(&atom.element, style),
        };
        canvas.sphere(points[index], (r * unit_px).max(0.8), color(&atom.element));
    }
    let average = 1.0 / (samples * samples) as f32;
    let mut image = Vec::with_capacity(width * height * 3);
    for y in 0..height {
        for x in 0..width {
            for channel in 0..3 {
                let mut sum = 0.0;
                for dy in 0..samples {
                    for dx in 0..samples {
                        sum += canvas.pixels[(y * samples + dy) * w + x * samples + dx][channel];
                    }
                }
                image.push((sum * average).round() as u8);
            }
        }
    }
    image
}

/// Hacia dónde se separan las líneas de un enlace múltiple: en el plano de los
/// vecinos, como los orbitales que representan.
fn across(model: &Model, a: usize, b: usize) -> Vector {
    let between = |p: usize, q: usize| -> Vector {
        std::array::from_fn(|i| model.atoms[q].at[i] - model.atoms[p].at[i])
    };
    let axis = unit(between(a, b));
    let around = model.bonds.iter().filter_map(|bond| {
        let (at, next) = if bond.a == a || bond.a == b { (bond.a, bond.b) } else { (bond.b, bond.a) };
        (((at == a) || (at == b)) && next != a && next != b).then_some((at, next))
    });
    for (at, next) in around {
        let v = between(at, next);
        let k = dot(v, axis);
        let flat: Vector = std::array::from_fn(|i| v[i] - axis[i] * k);
        if dot(flat, flat) > 0.05 {
            return unit(flat);
        }
    }
    let helper = if axis[0].abs() < 0.8 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    unit(cross(axis, helper))
}

/// Átomo bajo un punto, medido desde el centro de la vista.
pub fn pick(model: &Model, camera: &Camera, style: Style, hydrogens: bool, x: f64, y: f64) -> Option<usize> {
    let mut best: Option<(f64, usize)> = None;
    for (index, atom) in model.atoms.iter().enumerate() {
        if !hydrogens && atom.element == "H" {
            continue;
        }
        let [u, v, w] = camera.view(atom.at);
        // Al menos seis puntos, para acertar también con el alambre.
        let r = radius(&atom.element, style).max(6.0 / camera.scale);
        let far = (x / camera.scale - u).hypot(-y / camera.scale - v);
        if far < r && best.is_none_or(|(depth, _)| w > depth) {
            best = Some((w, index));
        }
    }
    best.map(|(_, index)| index)
}
