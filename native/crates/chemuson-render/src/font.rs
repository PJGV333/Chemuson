//! Fuentes incluidas y conversión de texto en contornos.
//!
//! Todo el texto se dibuja como contornos con las mismas fuentes en pantalla y
//! en los archivos exportados, así las medidas no dependen del equipo.

use std::collections::HashMap;
use std::sync::{Arc, LazyLock, Mutex};

use kurbo::{Affine, BezPath, Shape};
use ttf_parser::{Face, GlyphId, OutlineBuilder};

/// Píxeles de escena por punto tipográfico (96 ppp).
pub const PX_PER_PT: f64 = 96.0 / 72.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Family {
    Sans,
    Serif,
    Mono,
}

/// Fuente resuelta: familia incluida, énfasis y tamaño en píxeles de escena.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Font {
    pub family: Family,
    pub bold: bool,
    pub italic: bool,
    pub size: f64,
}

impl Font {
    /// Familia incluida con las métricas de la que pide el documento.
    pub fn resolve(family: &str, size_pt: f64, bold: bool, italic: bool) -> Font {
        let name = family.to_lowercase();
        let has = |keys: &[&str]| keys.iter().any(|key| name.contains(key));
        let family = if has(&["mono", "courier", "consol", "typewriter"]) {
            Family::Mono
        } else if has(&["times", "serif", "georgia", "garamond", "cambria", "palatino", "roman", "minion"])
            && !has(&["sans"])
        {
            Family::Serif
        } else {
            Family::Sans
        };
        Font { family, bold, italic, size: size_pt * PX_PER_PT }
    }

    pub fn scaled(self, factor: f64) -> Font {
        Font { size: self.size * factor, ..self }
    }

    fn face_index(self) -> usize {
        match self.family {
            Family::Sans => usize::from(self.bold) + 2 * usize::from(self.italic),
            Family::Serif => 4 + usize::from(self.bold) + 2 * usize::from(self.italic),
            Family::Mono => 8 + usize::from(self.bold),
        }
    }

    /// Distancia de la línea base al borde superior de la línea.
    pub fn ascent(self) -> f64 {
        FACES[self.face_index()].ascent * self.size
    }
    pub fn descent(self) -> f64 {
        FACES[self.face_index()].descent * self.size
    }
    pub fn line_height(self) -> f64 {
        self.ascent() + self.descent()
    }
    pub fn cap_height(self) -> f64 {
        FACES[self.face_index()].cap_height * self.size
    }

    pub fn advance(self, text: &str) -> f64 {
        text.chars().map(|c| glyph(self.face_index(), c).advance).sum::<f64>() * self.size
    }

    /// Contorno del texto con el origen en la línea base.
    pub fn outline(self, text: &str) -> BezPath {
        let mut path = BezPath::new();
        let mut x = 0.0;
        for c in text.chars() {
            let glyph = glyph(self.face_index(), c);
            let place = Affine::translate((x, 0.0)) * Affine::scale(self.size);
            path.extend(glyph.path.iter().map(|el| place * el));
            x += glyph.advance * self.size;
        }
        path
    }

    /// Rectángulo de tinta con el origen en la línea base.
    pub fn ink(self, text: &str) -> kurbo::Rect {
        self.outline(text).bounding_box()
    }
}

struct FaceData {
    face: Face<'static>,
    ascent: f64,
    descent: f64,
    cap_height: f64,
}

/// Contorno normalizado a un cuadratín de tamaño 1 con +Y hacia abajo.
struct Glyph {
    path: BezPath,
    advance: f64,
}

const FALLBACK: usize = 10;

/// Fuentes incluidas que también usa la interfaz.
pub const SANS: &[u8] = include_bytes!("../fonts/DejaVuSans.ttf");
pub const MONO: &[u8] = include_bytes!("../fonts/LiberationMono-Regular.ttf");

static FACES: LazyLock<Vec<FaceData>> = LazyLock::new(|| {
    let files: [&'static [u8]; 11] = [
        include_bytes!("../fonts/LiberationSans-Regular.ttf"),
        include_bytes!("../fonts/LiberationSans-Bold.ttf"),
        include_bytes!("../fonts/LiberationSans-Italic.ttf"),
        include_bytes!("../fonts/LiberationSans-BoldItalic.ttf"),
        include_bytes!("../fonts/LiberationSerif-Regular.ttf"),
        include_bytes!("../fonts/LiberationSerif-Bold.ttf"),
        include_bytes!("../fonts/LiberationSerif-Italic.ttf"),
        include_bytes!("../fonts/LiberationSerif-BoldItalic.ttf"),
        MONO,
        include_bytes!("../fonts/LiberationMono-Bold.ttf"),
        SANS,
    ];
    files
        .into_iter()
        .map(|data| {
            let face = Face::parse(data, 0).expect("fuente incluida válida");
            let em = f64::from(face.units_per_em());
            FaceData {
                ascent: f64::from(face.ascender()) / em,
                descent: -f64::from(face.descender()) / em,
                cap_height: face.capital_height().map_or(0.716, |h| f64::from(h) / em),
                face,
            }
        })
        .collect()
});

type GlyphCache = Mutex<HashMap<(usize, char), Arc<Glyph>>>;
static GLYPHS: LazyLock<GlyphCache> = LazyLock::new(Default::default);

struct Pen(BezPath, f64);

impl OutlineBuilder for Pen {
    fn move_to(&mut self, x: f32, y: f32) {
        self.0.move_to((f64::from(x) / self.1, -f64::from(y) / self.1));
    }
    fn line_to(&mut self, x: f32, y: f32) {
        self.0.line_to((f64::from(x) / self.1, -f64::from(y) / self.1));
    }
    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        let s = self.1;
        self.0.quad_to((f64::from(x1) / s, -f64::from(y1) / s), (f64::from(x) / s, -f64::from(y) / s));
    }
    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        let s = self.1;
        self.0.curve_to(
            (f64::from(x1) / s, -f64::from(y1) / s),
            (f64::from(x2) / s, -f64::from(y2) / s),
            (f64::from(x) / s, -f64::from(y) / s),
        );
    }
    fn close(&mut self) {
        self.0.close_path();
    }
}

fn glyph(face: usize, c: char) -> Arc<Glyph> {
    let mut cache = GLYPHS.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    Arc::clone(cache.entry((face, c)).or_insert_with(|| {
        // Un signo que no esté en ninguna fuente se dibuja como recuadro.
        let (data, id) = [face, FALLBACK]
            .into_iter()
            .find_map(|index| Some((&FACES[index], FACES[index].face.glyph_index(c)?)))
            .unwrap_or((&FACES[face], GlyphId(0)));
        let em = f64::from(data.face.units_per_em());
        let mut pen = Pen(BezPath::new(), em);
        data.face.outline_glyph(id, &mut pen);
        Arc::new(Glyph {
            path: pen.0,
            advance: data.face.glyph_hor_advance(id).map_or(0.0, |a| f64::from(a) / em),
        })
    }))
}

/// Indica si alguna fuente incluida tiene el signo.
pub fn has_glyph(c: char) -> bool {
    [0, FALLBACK].iter().any(|face| FACES[*face].face.glyph_index(c).is_some())
}

/// Archivos de la familia sin serifas, para los SVG incrustados con texto.
pub(crate) fn sans_files() -> impl Iterator<Item = &'static [u8]> {
    FACES[..4].iter().map(|data| data.face.raw_face().data)
}
