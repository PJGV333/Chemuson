//! Escritura de imágenes PNG sin pérdida.

use std::borrow::Cow;
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Image<'a> {
    /// Filas RGBA de 8 bits, sin premultiplicar.
    pub rgba: &'a [u8],
    pub width: u32,
    pub height: u32,
    /// Bytes entre el comienzo de una fila y el de la siguiente.
    pub stride: usize,
    /// Resolución horizontal y vertical, en puntos por metro.
    pub dots_per_meter: (u32, u32),
}

#[derive(Debug)]
pub enum ImageError {
    Size,
    Encoding(png::EncodingError),
}

impl fmt::Display for ImageError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Size => write!(formatter, "el tamaño de la imagen no corresponde a sus datos"),
            Self::Encoding(error) => write!(formatter, "no se pudo codificar el PNG: {error}"),
        }
    }
}

impl std::error::Error for ImageError {}

/// Codifica la imagen. Si es opaca, no guarda el canal alfa.
pub fn encode_png(image: &Image<'_>) -> Result<Vec<u8>, ImageError> {
    let row = image.width as usize * 4;
    let height = image.height as usize;
    let needed = height.checked_sub(1).and_then(|rows| rows.checked_mul(image.stride)?.checked_add(row));
    if row == 0 || image.stride < row || needed.is_none_or(|needed| image.rgba.len() < needed) {
        return Err(ImageError::Size);
    }
    let rows = || image.rgba.chunks(image.stride).take(height).map(|line| &line[..row]);
    let opaque = rows().all(|line| line.chunks_exact(4).all(|pixel| pixel[3] == 255));
    let (color, pixels) = if opaque {
        let mut rgb = Vec::with_capacity(row / 4 * 3 * height);
        for line in rows() {
            rgb.extend(line.chunks_exact(4).flat_map(|pixel| [pixel[0], pixel[1], pixel[2]]));
        }
        (png::ColorType::Rgb, Cow::Owned(rgb))
    } else if image.stride == row {
        (png::ColorType::Rgba, Cow::Borrowed(&image.rgba[..row * height]))
    } else {
        (png::ColorType::Rgba, Cow::Owned(rows().flatten().copied().collect()))
    };

    let mut output = Vec::new();
    let mut encoder = png::Encoder::new(&mut output, image.width, image.height);
    encoder.set_color(color);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.set_compression(png::Compression::Fast);
    let (xppu, yppu) = image.dots_per_meter;
    encoder.set_pixel_dims(Some(png::PixelDimensions { xppu, yppu, unit: png::Unit::Meter }));
    let mut writer = encoder.write_header().map_err(ImageError::Encoding)?;
    writer.write_image_data(&pixels).map_err(ImageError::Encoding)?;
    writer.finish().map_err(ImageError::Encoding)?;
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn decode(data: &[u8]) -> (png::OutputInfo, Vec<u8>, Option<png::PixelDimensions>) {
        let mut reader = png::Decoder::new(std::io::Cursor::new(data)).read_info().unwrap();
        let mut pixels = vec![0; reader.output_buffer_size().unwrap()];
        let info = reader.next_frame(&mut pixels).unwrap();
        let dimensions = reader.info().pixel_dims;
        (info, pixels, dimensions)
    }

    #[test]
    fn transparent_pixels_and_row_padding() {
        // Dos filas de dos píxeles, con cuatro bytes sobrantes por fila.
        let data = [1, 2, 3, 0, 4, 5, 6, 128, 99, 99, 99, 99, 7, 8, 9, 255, 0, 0, 0, 0];
        let image = Image { rgba: &data, width: 2, height: 2, stride: 12, dots_per_meter: (11811, 11811) };
        let (info, pixels, dimensions) = decode(&encode_png(&image).unwrap());
        assert_eq!(info.color_type, png::ColorType::Rgba);
        assert_eq!(pixels, [1, 2, 3, 0, 4, 5, 6, 128, 7, 8, 9, 255, 0, 0, 0, 0]);
        assert_eq!(dimensions.unwrap().xppu, 11811);
    }

    #[test]
    fn opaque_images_drop_the_alpha_channel() {
        let data = [1, 2, 3, 255, 4, 5, 6, 255];
        let image = Image { rgba: &data, width: 1, height: 2, stride: 4, dots_per_meter: (3780, 3780) };
        let (info, pixels, _) = decode(&encode_png(&image).unwrap());
        assert_eq!((info.color_type, pixels), (png::ColorType::Rgb, vec![1, 2, 3, 4, 5, 6]));
    }

    #[test]
    fn wrong_sizes_are_errors() {
        let base = Image { rgba: &[0; 16], width: 2, height: 2, stride: 8, dots_per_meter: (1, 1) };
        for image in [
            Image { width: 0, ..base },
            Image { height: 0, ..base },
            Image { height: 3, ..base },
            Image { stride: 7, ..base },
            Image { width: 3, ..base },
        ] {
            assert!(matches!(encode_png(&image), Err(ImageError::Size)));
        }
    }
}
