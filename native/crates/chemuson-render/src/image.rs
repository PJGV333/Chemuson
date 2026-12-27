//! Imágenes incrustadas: se decodifican una sola vez y se comparten.

use std::collections::HashMap;
use std::sync::{Arc, LazyLock, Mutex, Weak};

use chemuson_document::ImageItem;
use kurbo::Affine;

use crate::scene::{polygon, Bitmap, Color, Prim};

type Cache = Mutex<HashMap<usize, (Weak<[u8]>, Option<Arc<Bitmap>>)>>;
static DECODED: LazyLock<Cache> = LazyLock::new(Default::default);

const MAX_SIDE: u32 = 16384;

/// Decodifica los datos o devuelve la copia ya decodificada.
pub fn decode(data: &Arc<[u8]>) -> Option<Arc<Bitmap>> {
    let key = data.as_ptr() as usize;
    let mut cache = DECODED.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some((owner, bitmap)) = cache.get(&key) {
        if owner.upgrade().is_some_and(|owner| Arc::ptr_eq(&owner, data)) {
            return bitmap.clone();
        }
    }
    cache.retain(|_, (owner, _)| owner.strong_count() > 0);
    let bitmap = raster(data).or_else(|| vector(data)).map(Arc::new);
    cache.insert(key, (Arc::downgrade(data), bitmap.clone()));
    bitmap
}

fn raster(data: &[u8]) -> Option<Bitmap> {
    let mut reader = image::ImageReader::new(std::io::Cursor::new(data)).with_guessed_format().ok()?;
    let mut limits = image::Limits::default();
    limits.max_image_width = Some(MAX_SIDE);
    limits.max_image_height = Some(MAX_SIDE);
    reader.limits(limits);
    let decoded = reader.decode().ok()?.into_rgba8();
    Some(Bitmap { width: decoded.width(), height: decoded.height(), rgba: decoded.into_raw() })
}

fn vector(data: &[u8]) -> Option<Bitmap> {
    use resvg::usvg;
    let mut options = usvg::Options::default();
    let fonts = options.fontdb_mut();
    for file in crate::font::sans_files() {
        fonts.load_font_data(file.to_vec());
    }
    fonts.set_sans_serif_family("Liberation Sans");
    options.font_family = "Liberation Sans".into();
    let tree = usvg::Tree::from_data(data, &options).ok()?;
    let size = tree.size();
    // Con margen para ampliar el lienzo sin perder definición.
    let scale = (4.0_f32).min(3000.0 / size.width().max(size.height()));
    let (w, h) = ((size.width() * scale).ceil() as u32, (size.height() * scale).ceil() as u32);
    let mut pixmap = resvg::tiny_skia::Pixmap::new(w.max(1), h.max(1))?;
    resvg::render(&tree, resvg::tiny_skia::Transform::from_scale(scale, scale), &mut pixmap.as_mut());
    let rgba = pixmap.pixels().iter().flat_map(|p| {
        let c = p.demultiply();
        [c.red(), c.green(), c.blue(), c.alpha()]
    });
    Some(Bitmap { width: pixmap.width(), height: pixmap.height(), rgba: rgba.collect() })
}

/// Tamaño natural en píxeles, para colocar una imagen nueva.
pub fn natural_size(data: &Arc<[u8]>) -> Option<(f64, f64)> {
    if raster_size(data).is_none() {
        let tree = resvg::usvg::Tree::from_data(data, &resvg::usvg::Options::default()).ok()?;
        return Some((f64::from(tree.size().width()), f64::from(tree.size().height())));
    }
    raster_size(data)
}

fn raster_size(data: &[u8]) -> Option<(f64, f64)> {
    let reader = image::ImageReader::new(std::io::Cursor::new(data)).with_guessed_format().ok()?;
    let (w, h) = reader.into_dimensions().ok()?;
    Some((f64::from(w), f64::from(h)))
}

/// Dibujo con el origen en la esquina del rectángulo.
pub fn draw(item: &ImageItem) -> Vec<Prim> {
    let (w, h) = (item.rect.w, item.rect.h);
    match decode(&item.data) {
        Some(bitmap) => vec![Prim::Image {
            place: Affine::scale_non_uniform(w, h),
            bitmap,
            source: Arc::clone(&item.data),
            mime_type: item.mime_type.clone(),
        }],
        // Una imagen ilegible se conserva en el documento y se señala.
        None => {
            let gray = Color::rgb(0x9a, 0xa4, 0xb0);
            let corners = chemuson_document::Rect::new(0.0, 0.0, w, h).corners();
            vec![
                Prim::dashed(polygon(&corners), 1.2, gray, &[5.0, 4.0]),
                Prim::line(corners[0], corners[2], 1.0, gray),
                Prim::line(corners[1], corners[3], 1.0, gray),
            ]
        }
    }
}
