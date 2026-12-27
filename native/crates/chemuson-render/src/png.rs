//! Exportación a PNG con la resolución indicada en el archivo.

use chemuson_document::{Point, Rect};
use tiny_skia::Pixmap;

use crate::raster::{render, View};
use crate::scene::{Bitmap, Color, Scene};

/// Píxeles por pulgada que equivalen a una unidad de escena por píxel.
pub const BASE_DPI: f64 = 96.0;
/// Límite de píxeles de una imagen exportada (unos 400 MB en memoria).
pub const MAX_PIXELS: f64 = 100_000_000.0;

/// Escala más próxima a la pedida que respeta el límite de tamaño.
pub fn fitting_scale(area: Rect, scale: f64) -> f64 {
    let pixels = (area.w * scale).max(1.0) * (area.h * scale).max(1.0);
    if pixels > MAX_PIXELS {
        scale * (MAX_PIXELS / pixels).sqrt()
    } else {
        scale
    }
}

/// Dibuja la zona pedida; sin fondo queda transparente.
pub fn image(scene: &Scene, area: Rect, scale: f64, background: Option<Color>) -> Option<Pixmap> {
    let size = |length: f64| (length * scale).round().clamp(1.0, 65_000.0) as u32;
    let view = View { origin: Point::new(area.x, area.y), scale };
    render(scene, view, size(area.w), size(area.h), background)
}

/// Codifica una imagen; `scale` fija los puntos por pulgada declarados.
pub fn encode(pixmap: &Pixmap, scale: f64) -> Result<Vec<u8>, String> {
    let pixels = pixmap.pixels().iter().flat_map(|p| {
        let c = p.demultiply();
        [c.red(), c.green(), c.blue(), c.alpha()]
    });
    let rgba: Vec<u8> = pixels.collect();
    encode_rgba(&rgba, pixmap.width(), pixmap.height(), scale).map_err(|error| error.to_string())
}

pub fn encode_bitmap(bitmap: &Bitmap) -> Option<Vec<u8>> {
    encode_rgba(&bitmap.rgba, bitmap.width, bitmap.height, 1.0).ok()
}

fn encode_rgba(rgba: &[u8], width: u32, height: u32, scale: f64) -> Result<Vec<u8>, chemuson_io::ImageError> {
    let density = (BASE_DPI * scale / 0.0254).round() as u32;
    let stride = width as usize * 4;
    chemuson_io::encode_png(&chemuson_io::Image {
        rgba,
        width,
        height,
        stride,
        dots_per_meter: (density, density),
    })
}
