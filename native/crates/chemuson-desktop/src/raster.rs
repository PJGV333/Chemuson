//! Pinta por CPU las formas de egui en un búfer de píxeles `0x00RRGGBB`.
//!
//! Es el único camino de dibujo de la aplicación: la ventana, las capturas y
//! las pruebas sin pantalla usan exactamente el mismo código.

use std::collections::HashMap;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Arc;

use egui::epaint::{ImageData, Mesh, Primitive};
use egui::{ClippedPrimitive, Color32, TextureFilter, TextureId, TexturesDelta};

/// Imagen ya calculada que se copia tal cual, como el lienzo.
pub struct Picture {
    pub width: usize,
    pub height: usize,
    /// `0x00RRGGBB`.
    pub pixels: Vec<u32>,
    pub revision: u64,
}

struct Texture {
    width: usize,
    height: usize,
    pixels: Vec<Color32>,
    linear: bool,
    revision: u64,
}

/// Rectángulo de píxeles, con el final excluido.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Area {
    pub x0: i32,
    pub y0: i32,
    pub x1: i32,
    pub y1: i32,
}

impl Area {
    pub fn new(x0: i32, y0: i32, x1: i32, y1: i32) -> Area {
        Area { x0, y0, x1, y1 }
    }
    pub fn intersect(self, o: Area) -> Area {
        Area::new(self.x0.max(o.x0), self.y0.max(o.y0), self.x1.min(o.x1), self.y1.min(o.y1))
    }
    fn union(self, o: Area) -> Area {
        Area::new(self.x0.min(o.x0), self.y0.min(o.y0), self.x1.max(o.x1), self.y1.max(o.y1))
    }
    pub fn is_empty(self) -> bool {
        self.x1 <= self.x0 || self.y1 <= self.y0
    }
    fn size(self) -> i64 {
        if self.is_empty() {
            0
        } else {
            i64::from(self.x1 - self.x0) * i64::from(self.y1 - self.y0)
        }
    }
}

#[derive(Default)]
pub struct Painter {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<u32>,
    textures: HashMap<TextureId, Texture>,
    counter: u64,
    previous: Vec<(u64, Area)>,
}

impl Painter {
    /// Dibuja el fotograma y devuelve las zonas que han cambiado.
    pub fn paint(
        &mut self,
        size: (usize, usize),
        primitives: &[ClippedPrimitive],
        mut textures: TexturesDelta,
        scale: f32,
        background: Color32,
    ) -> Vec<Area> {
        for (id, delta) in std::mem::take(&mut textures.set) {
            for delta in &delta {
                self.update_texture(id, delta);
            }
        }
        let screen = Area::new(0, 0, size.0 as i32, size.1 as i32);
        let resized = (self.width, self.height) != size;
        if resized {
            (self.width, self.height) = size;
            self.pixels = vec![0; size.0 * size.1];
        }
        let marks: Vec<(u64, Area)> = primitives.iter().map(|p| self.fingerprint(p, scale, screen)).collect();
        let damage = if resized { vec![screen] } else { damage(&self.previous, &marks) };
        self.previous = marks;
        for area in &damage {
            self.repaint(*area, primitives, scale, background);
        }
        for id in std::mem::take(&mut textures.free) {
            self.textures.remove(&id);
        }
        damage
    }

    fn update_texture(&mut self, id: TextureId, delta: &egui::epaint::ImageDelta) {
        self.counter += 1;
        let ImageData::Color(image) = &delta.image;
        let linear = delta.options.magnification == TextureFilter::Linear;
        let [w, h] = image.resolution();
        match (delta.pos, self.textures.get_mut(&id)) {
            (Some([x, y]), Some(texture)) => {
                for row in 0..h {
                    let to = (y + row) * texture.width + x;
                    texture.pixels[to..to + w].copy_from_slice(&image.pixels()[row * w..(row + 1) * w]);
                }
                // Los glifos nuevos no cambian lo que ya estaba dibujado.
            }
            _ => {
                let pixels = image.pixels().to_vec();
                let revision = self.counter;
                self.textures.insert(id, Texture { width: w, height: h, pixels, linear, revision });
            }
        }
    }

    fn fingerprint(&self, item: &ClippedPrimitive, scale: f32, screen: Area) -> (u64, Area) {
        let clip = to_pixels(item.clip_rect, scale);
        let mut hash = DefaultHasher::new();
        clip.hash(&mut hash);
        let area = match &item.primitive {
            Primitive::Mesh(mesh) => {
                mesh.texture_id.hash(&mut hash);
                self.textures.get(&mesh.texture_id).map(|t| t.revision).hash(&mut hash);
                mesh.indices.hash(&mut hash);
                for v in &mesh.vertices {
                    for value in [v.pos.x, v.pos.y, v.uv.x, v.uv.y] {
                        value.to_bits().hash(&mut hash);
                    }
                    v.color.hash(&mut hash);
                }
                to_pixels(mesh.calc_bounds(), scale)
            }
            Primitive::Callback(callback) => {
                if let Some(picture) = callback.callback.downcast_ref::<Picture>() {
                    picture.revision.hash(&mut hash);
                }
                to_pixels(callback.rect, scale)
            }
            Primitive::Clear(rect) => {
                "borrar".hash(&mut hash);
                to_pixels(*rect, scale)
            }
        };
        (hash.finish(), area.intersect(clip).intersect(screen))
    }

    fn repaint(&mut self, area: Area, primitives: &[ClippedPrimitive], scale: f32, background: Color32) {
        if area.is_empty() {
            return;
        }
        let Painter { width, pixels, textures, previous, .. } = self;
        let width = *width;
        let rows = &mut pixels[area.y0 as usize * width..area.y1 as usize * width];
        let paint = |first: i32, rows: &mut [u32]| {
            let last = first + (rows.len() / width) as i32;
            let area = Area::new(area.x0, first, area.x1, last);
            let mut band = Band { width, first, rows };
            for y in area.y0..area.y1 {
                band.row(y, area.x0, area.x1).fill(rgb(background));
            }
            for (item, (_, bounds)) in primitives.iter().zip(previous.iter()) {
                if bounds.intersect(area).is_empty() {
                    continue;
                }
                let clip = to_pixels(item.clip_rect, scale).intersect(area);
                match &item.primitive {
                    Primitive::Mesh(mesh) => {
                        if let Some(texture) = textures.get(&mesh.texture_id) {
                            band.mesh(mesh, texture, scale, clip);
                        }
                    }
                    Primitive::Callback(callback) => {
                        if let Some(picture) = callback.callback.downcast_ref::<Picture>() {
                            band.picture(picture, to_pixels(callback.rect, scale), clip);
                        }
                    }
                    Primitive::Clear(rect) => {
                        let area = to_pixels(*rect, scale).intersect(clip);
                        for y in area.y0..area.y1 {
                            band.row(y, area.x0, area.x1).fill(rgb(background));
                        }
                    }
                }
            }
        };
        let threads = threads_for(area.size());
        if threads == 1 {
            paint(area.y0, rows);
            return;
        }
        let height = (area.y1 - area.y0) as usize;
        let step = height.div_ceil(threads);
        std::thread::scope(|scope| {
            for (i, rows) in rows.chunks_mut(step * width).enumerate() {
                let paint = &paint;
                scope.spawn(move || paint(area.y0 + (i * step) as i32, rows));
            }
        });
    }

    /// Captura del último fotograma.
    pub fn png(&self) -> Option<Vec<u8>> {
        let rgba =
            self.pixels.iter().flat_map(|p| [(p >> 16) as u8, (p >> 8) as u8, *p as u8, 255]).collect();
        chemuson_render::png::encode_bitmap(&chemuson_render::scene::Bitmap {
            width: self.width as u32,
            height: self.height as u32,
            rgba,
        })
    }
}

/// Hilos que compensan para una superficie dada.
pub fn threads_for(pixels: i64) -> usize {
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    ((pixels / 150_000) as usize).clamp(1, cores.min(8))
}

fn to_pixels(rect: egui::Rect, scale: f32) -> Area {
    if !rect.is_positive() || !rect.is_finite() {
        return Area::new(0, 0, 0, 0);
    }
    let round = |v: f32| (v * scale).round() as i32;
    Area::new(round(rect.min.x), round(rect.min.y), round(rect.max.x), round(rect.max.y))
}

/// Zonas distintas entre dos listas de formas ya identificadas.
fn damage(before: &[(u64, Area)], now: &[(u64, Area)]) -> Vec<Area> {
    let mut count: HashMap<(u64, Area), i32> = HashMap::new();
    for item in before {
        *count.entry(*item).or_default() += 1;
    }
    for item in now {
        *count.entry(*item).or_default() -= 1;
    }
    let changed = |item: &&(u64, Area)| count[*item] != 0;
    let mut areas: Vec<Area> = before.iter().chain(now).filter(changed).map(|item| item.1).collect();
    // Si lo común ha cambiado de orden, también cambia lo que tapa a qué.
    let common = |list: &[(u64, Area)]| -> Vec<(u64, Area)> {
        list.iter().filter(|item| count[*item] == 0).copied().collect()
    };
    for (a, b) in common(before).iter().zip(common(now)) {
        if *a != b {
            areas.extend([a.1, b.1]);
        }
    }
    areas.retain(|a| !a.is_empty());
    merge(areas)
}

/// Une las zonas que se tocan o que cuesta lo mismo pintar juntas.
fn merge(mut areas: Vec<Area>) -> Vec<Area> {
    let mut merged: Vec<Area> = Vec::new();
    while let Some(mut area) = areas.pop() {
        while let Some(i) = merged.iter().position(|other| {
            !area.intersect(*other).is_empty()
                || area.union(*other).size() <= (area.size() + other.size()) * 5 / 4
        }) {
            area = area.union(merged.swap_remove(i));
        }
        merged.push(area);
    }
    merged
}

fn rgb(c: Color32) -> u32 {
    u32::from(c.r()) << 16 | u32::from(c.g()) << 8 | u32::from(c.b())
}

/// Mezcla un color premultiplicado sobre un píxel opaco.
#[inline(always)]
fn blend(to: &mut u32, r: u32, g: u32, b: u32, a: u32) {
    let keep = 255 - a;
    let old = *to;
    let part = |shift: u32| {
        let v = (old >> shift & 255) * keep + 128;
        (v + (v >> 8)) >> 8
    };
    let r = (r + part(16)).min(255);
    let g = (g + part(8)).min(255);
    let b = (b + part(0)).min(255);
    *to = r << 16 | g << 8 | b;
}

struct Band<'a> {
    width: usize,
    first: i32,
    rows: &'a mut [u32],
}

impl Band<'_> {
    fn row(&mut self, y: i32, x0: i32, x1: i32) -> &mut [u32] {
        let start = (y - self.first) as usize * self.width;
        &mut self.rows[start + x0 as usize..start + x1.max(x0) as usize]
    }

    fn picture(&mut self, picture: &Picture, place: Area, clip: Area) {
        let area = clip.intersect(Area::new(
            place.x0,
            place.y0,
            place.x0 + picture.width as i32,
            place.y0 + picture.height as i32,
        ));
        for y in area.y0..area.y1 {
            let from = (y - place.y0) as usize * picture.width;
            let from = from + (area.x0 - place.x0) as usize;
            let to = self.row(y, area.x0, area.x1);
            to.copy_from_slice(&picture.pixels[from..from + to.len()]);
        }
    }

    fn mesh(&mut self, mesh: &Mesh, texture: &Texture, scale: f32, clip: Area) {
        if clip.is_empty() {
            return;
        }
        for t in mesh.indices.chunks_exact(3) {
            let v = [0, 1, 2].map(|i| mesh.vertices[t[i] as usize]);
            let p = v.map(|v| (f64::from(v.pos.x * scale), f64::from(v.pos.y * scale)));
            self.triangle(&v, p, texture, clip);
        }
    }

    fn triangle(&mut self, v: &[egui::epaint::Vertex; 3], p: [(f64, f64); 3], texture: &Texture, clip: Area) {
        let low = p[0].1.min(p[1].1).min(p[2].1);
        let high = p[0].1.max(p[1].1).max(p[2].1);
        // El centro de cada píxel decide; así dos triángulos vecinos no se pisan.
        let y0 = ((low - 0.5).ceil() as i32).max(clip.y0);
        let y1 = ((high - 0.5).ceil() as i32).min(clip.y1);
        if y0 >= y1 {
            return;
        }
        let double = (p[1].0 - p[0].0) * (p[2].1 - p[0].1) - (p[2].0 - p[0].0) * (p[1].1 - p[0].1);
        if double.abs() < 1e-9 {
            return;
        }
        let color = v.map(|v| v.color.to_array().map(f64::from));
        let even = v[0].color == v[1].color && v[1].color == v[2].color;
        if even && v[0].color == Color32::TRANSPARENT {
            return;
        }
        let one_texel = v[0].uv == v[1].uv && v[1].uv == v[2].uv;
        let (tw, th) = (texture.width as f64, texture.height as f64);
        let uv = v.map(|v| [f64::from(v.uv.x) * tw, f64::from(v.uv.y) * th]);
        let texel = if one_texel { texture.sample(uv[0][0], uv[0][1]) } else { Color32::WHITE };
        // Valor de una magnitud en (x, y) y su avance por píxel.
        let gradient = |a: f64, b: f64, c: f64| {
            let dx = ((b - a) * (p[2].1 - p[0].1) - (c - a) * (p[1].1 - p[0].1)) / double;
            let dy = ((c - a) * (p[1].0 - p[0].0) - (b - a) * (p[2].0 - p[0].0)) / double;
            (a - dx * p[0].0 - dy * p[0].1, dx, dy)
        };
        let channels: [(f64, f64, f64); 4] =
            std::array::from_fn(|i| gradient(color[0][i], color[1][i], color[2][i]));
        let coords: [(f64, f64, f64); 2] = std::array::from_fn(|i| gradient(uv[0][i], uv[1][i], uv[2][i]));
        let edges =
            [(0, 1), (1, 2), (2, 0)].map(|(a, b)| if p[a].1 <= p[b].1 { (p[a], p[b]) } else { (p[b], p[a]) });
        for y in y0..y1 {
            let cy = f64::from(y) + 0.5;
            let (mut left, mut right) = (f64::MAX, f64::MIN);
            for (a, b) in edges {
                // Medio abierto, como en horizontal: [arriba, abajo).
                if a.1 <= cy && cy < b.1 {
                    let x = a.0 + (cy - a.1) * (b.0 - a.0) / (b.1 - a.1);
                    left = left.min(x);
                    right = right.max(x);
                }
            }
            if left > right {
                continue;
            }
            let x0 = ((left - 0.5).ceil() as i32).max(clip.x0);
            let x1 = ((right - 0.5).ceil() as i32).min(clip.x1);
            if x0 >= x1 {
                continue;
            }
            let row = self.row(y, x0, x1);
            if even && one_texel {
                let [r, g, b, a] = multiply(v[0].color, texel).to_array().map(u32::from);
                if a == 255 {
                    row.fill(r << 16 | g << 8 | b);
                } else {
                    row.iter_mut().for_each(|to| blend(to, r, g, b, a));
                }
                continue;
            }
            let cx = f64::from(x0) + 0.5;
            let mut c = channels.map(|(base, dx, dy)| base + dx * cx + dy * cy);
            let mut t = coords.map(|(base, dx, dy)| base + dx * cx + dy * cy);
            for to in row {
                let shade = if even {
                    v[0].color
                } else {
                    let [r, g, b, a] = c.map(|c| (c + 0.5).clamp(0.0, 255.0) as u8);
                    Color32::from_rgba_premultiplied(r, g, b, a)
                };
                let texel = if one_texel { texel } else { texture.sample(t[0], t[1]) };
                let [r, g, b, a] = multiply(shade, texel).to_array().map(u32::from);
                if r | g | b | a != 0 {
                    blend(to, r, g, b, a);
                }
                for i in 0..4 {
                    c[i] += channels[i].1;
                }
                t[0] += coords[0].1;
                t[1] += coords[1].1;
            }
        }
    }
}

#[inline(always)]
fn multiply(a: Color32, b: Color32) -> Color32 {
    if b == Color32::WHITE {
        return a;
    }
    let (a, b) = (a.to_array(), b.to_array());
    let m = |i: usize| ((u32::from(a[i]) * u32::from(b[i]) + 127) / 255) as u8;
    Color32::from_rgba_premultiplied(m(0), m(1), m(2), m(3))
}

impl Texture {
    #[inline(always)]
    fn texel(&self, x: i64, y: i64) -> Color32 {
        let x = x.clamp(0, self.width as i64 - 1) as usize;
        let y = y.clamp(0, self.height as i64 - 1) as usize;
        self.pixels[y * self.width + x]
    }

    /// Color en coordenadas de téxel.
    #[inline(always)]
    fn sample(&self, u: f64, v: f64) -> Color32 {
        if !self.linear {
            return self.texel(u.floor() as i64, v.floor() as i64);
        }
        let (u, v) = (u - 0.5, v - 0.5);
        let (x, y) = ((u + 0.02).floor(), (v + 0.02).floor());
        let (fx, fy) = ((u - x).max(0.0), (v - y).max(0.0));
        let (x, y) = (x as i64, y as i64);
        if fx < 0.04 && fy < 0.04 {
            return self.texel(x, y);
        }
        let corners =
            [self.texel(x, y), self.texel(x + 1, y), self.texel(x, y + 1), self.texel(x + 1, y + 1)]
                .map(|c| c.to_array().map(f64::from));
        let mix = |i: usize| {
            let top = corners[0][i] * (1.0 - fx) + corners[1][i] * fx;
            let low = corners[2][i] * (1.0 - fx) + corners[3][i] * fx;
            (top * (1.0 - fy) + low * fy + 0.5) as u8
        };
        Color32::from_rgba_premultiplied(mix(0), mix(1), mix(2), mix(3))
    }
}

/// Forma que copia una imagen en `rect` sin escalarla.
pub fn picture_shape(rect: egui::Rect, picture: Arc<Picture>) -> egui::Shape {
    egui::Shape::Callback(egui::PaintCallback { rect, callback: picture })
}
