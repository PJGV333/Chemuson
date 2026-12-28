//! Iconos vectoriales, dibujados al tamaño exacto de la pantalla.

use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use egui::{Color32, ColorImage, Context, Rect, TextureHandle, TextureOptions, Ui};
use resvg::{tiny_skia, usvg};

macro_rules! icons {
    ($($name:literal)*) => {
        const ICONS: &[(&str, &str)] =
            &[$(($name, include_str!(concat!("../assets/icons/i-", $name, ".svg")))),*];
    };
}

icons! {
    "align-center"
    "align-justify"
    "align-left"
    "align-objects-bottom"
    "align-objects-center"
    "align-objects-left"
    "align-objects-middle"
    "align-objects-right"
    "align-objects-top"
    "arrow-both"
    "arrow-both-dashed"
    "arrow-both-open"
    "arrow-curved"
    "arrow-curved-fishhook"
    "arrow-equilibrium"
    "arrow-equilibrium-dashed"
    "arrow-equilibrium-open"
    "arrow-forward"
    "arrow-forward-dashed"
    "arrow-forward-open"
    "arrow-line"
    "arrow-line-dashed"
    "arrow-retro"
    "arrow-retro-dashed"
    "arrow-retro-open"
    "arrow-retrosynthetic"
    "atom"
    "benzene"
    "bond-aromatic"
    "bond-bold"
    "bond-coordination"
    "bond-double"
    "bond-flat"
    "bond-flex"
    "bond-hashed"
    "bond-interaction"
    "bond-single"
    "bond-triple"
    "bond-wavy"
    "bond-wedge"
    "bracket"
    "branch"
    "chain"
    "charge"
    "charge-minus"
    "charge-plus"
    "check"
    "chevron-down"
    "chevron-left"
    "chevron-right"
    "clean"
    "copy"
    "corner"
    "cp"
    "cube"
    "cut"
    "distribute-h"
    "distribute-v"
    "doc"
    "doc-new"
    "doc-open"
    "doc-save"
    "duplicate"
    "electrophoresis"
    "energy-levels"
    "eraser"
    "export"
    "fit"
    "flag"
    "flask"
    "flip-horizontal"
    "flip-vertical"
    "frame"
    "grid"
    "history"
    "import"
    "info"
    "lasso"
    "link"
    "menu"
    "molecular-orbital"
    "monitor"
    "moon"
    "more"
    "name"
    "orbital"
    "pan"
    "panel"
    "paste"
    "plate"
    "plus"
    "printer"
    "pointer"
    "print"
    "redo"
    "reset"
    "ring"
    "ring3"
    "ring4"
    "ring5"
    "ring7"
    "ring8"
    "rotate-left"
    "rotate-right"
    "rounded-frame"
    "search"
    "settings"
    "sliders"
    "spark"
    "spectrum"
    "sphere"
    "subscript"
    "sun"
    "superscript"
    "template"
    "text"
    "tilt"
    "tlc"
    "trash"
    "undo"
    "warning"
    "wavy-anchor"
    "x"
    "zoom-in"
    "zoom-out"
}

type Cache = Arc<Mutex<HashMap<(String, u32), TextureHandle>>>;

/// Dibuja un icono en blanco sobre nada y devuelve su opacidad píxel a
/// píxel. Público para que las pruebas puedan mirar lo que sale.
pub fn draw_icon(name: &str, size: u32) -> Option<Vec<u8>> {
    let svg = ICONS.iter().find(|(n, _)| *n == name)?.1.replace("currentColor", "#ffffff");
    let tree = usvg::Tree::from_str(&svg, &usvg::Options::default()).ok()?;
    let mut pixmap = tiny_skia::Pixmap::new(size, size)?;
    let side = tree.size().width().max(tree.size().height());
    let scale = size as f32 / side;
    resvg::render(&tree, tiny_skia::Transform::from_scale(scale, scale), &mut pixmap.as_mut());
    Some(pixmap.pixels().iter().map(|p| p.alpha()).collect())
}

fn draw(svg: &str, size: u32) -> Option<ColorImage> {
    // Se dibuja en blanco y el color se aplica al pintar.
    let svg = svg.replace("currentColor", "#ffffff");
    let tree = usvg::Tree::from_str(&svg, &usvg::Options::default()).ok()?;
    let mut pixmap = tiny_skia::Pixmap::new(size, size)?;
    let side = tree.size().width().max(tree.size().height());
    let scale = size as f32 / side;
    resvg::render(&tree, tiny_skia::Transform::from_scale(scale, scale), &mut pixmap.as_mut());
    Some(ColorImage::from_rgba_premultiplied([size as usize; 2], pixmap.data()))
}

fn texture(ctx: &Context, name: &str, points: f32) -> Option<TextureHandle> {
    let size = (points * ctx.pixels_per_point()).round().max(1.0) as u32;
    let cache = ctx.data_mut(|d| d.get_temp_mut_or_default::<Cache>(egui::Id::unique("iconos")).clone());
    let mut cache = cache.lock().ok()?;
    if let Some(found) = cache.get(&(name.to_owned(), size)) {
        return Some(found.clone());
    }
    let svg = ICONS.iter().find(|(n, _)| *n == name)?.1;
    let handle = ctx.load_texture(format!("icono-{name}"), draw(svg, size)?, TextureOptions::LINEAR);
    cache.insert((name.to_owned(), size), handle.clone());
    Some(handle)
}

/// Pinta un icono centrado en `rect`.
pub fn paint(ui: &Ui, name: &str, rect: Rect, color: Color32) {
    let Some(texture) = texture(ui.ctx(), name, rect.width()) else { return };
    let scale = ui.ctx().pixels_per_point();
    let snap = |v: f32| (v * scale).round() / scale;
    let size = texture.resolution()[0] as f32 / scale;
    let min = egui::pos2(snap(rect.center().x - size / 2.0), snap(rect.center().y - size / 2.0));
    let rect = Rect::from_min_size(min, egui::Vec2::splat(size));
    let uv = Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1.0, 1.0));
    ui.painter().image(texture.id(), rect, uv, color);
}

/// Todos los iconos que hay, por nombre.
pub fn names() -> impl Iterator<Item = &'static str> {
    ICONS.iter().map(|(name, _)| *name)
}

pub fn exists(name: &str) -> bool {
    ICONS.iter().any(|(n, _)| *n == name)
}

fn bitmap(png: &[u8]) -> Option<tiny_skia::Pixmap> {
    tiny_skia::Pixmap::decode_png(png).ok()
}

pub fn application_icon() -> Option<winit::window::Icon> {
    let pixmap = bitmap(include_bytes!("../assets/chemuson-icon-64.png"))?;
    let (w, h) = (pixmap.width(), pixmap.height());
    let rgba = pixmap
        .pixels()
        .iter()
        .flat_map(|p| {
            let c = p.demultiply();
            [c.red(), c.green(), c.blue(), c.alpha()]
        })
        .collect();
    winit::window::Icon::from_rgba(rgba, w, h).ok()
}

/// Logotipo, reducido con promedio de áreas.
pub fn logo(ctx: &Context, points: f32) -> Option<TextureHandle> {
    let size = (points * ctx.pixels_per_point()).round().max(1.0) as u32;
    let cache = ctx.data_mut(|d| d.get_temp_mut_or_default::<Cache>(egui::Id::unique("iconos")).clone());
    let mut cache = cache.lock().ok()?;
    if let Some(found) = cache.get(&("logo".to_owned(), size)) {
        return Some(found.clone());
    }
    let source = bitmap(include_bytes!("../assets/chemuson-icon-256.png"))?;
    let mut target = tiny_skia::Pixmap::new(size, size)?;
    let step = source.width() as f32 / size as f32;
    let pixels = source.pixels();
    for (i, to) in target.pixels_mut().iter_mut().enumerate() {
        let (x, y) = ((i as u32 % size) as f32 * step, (i as u32 / size) as f32 * step);
        let mut sum = [0u32; 4];
        let mut count = 0;
        for sy in y as u32..((y + step).ceil() as u32).min(source.height()) {
            for sx in x as u32..((x + step).ceil() as u32).min(source.width()) {
                let p = pixels[(sy * source.width() + sx) as usize];
                for (s, v) in sum.iter_mut().zip([p.red(), p.green(), p.blue(), p.alpha()]) {
                    *s += u32::from(v);
                }
                count += 1;
            }
        }
        // El original es un círculo sobre blanco: fuera de él, transparente.
        let half = size as f32 / 2.0;
        let far = ((i as u32 % size) as f32 + 0.5 - half).hypot((i as u32 / size) as f32 + 0.5 - half);
        let inside = (half - far).clamp(0.0, 1.0);
        let [r, g, b, a] = sum.map(|s| ((s / count.max(1)) as f32 * inside).round() as u8);
        *to = tiny_skia::PremultipliedColorU8::from_rgba(r, g, b, a)?;
    }
    let image = ColorImage::from_rgba_premultiplied([size as usize; 2], target.data());
    let handle = ctx.load_texture("logo", image, TextureOptions::LINEAR);
    cache.insert(("logo".to_owned(), size), handle.clone());
    Some(handle)
}
