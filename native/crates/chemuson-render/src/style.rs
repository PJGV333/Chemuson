//! Parámetros editoriales del dibujo molecular.

use crate::scene::{Cap, Join};

/// Medidas en píxeles de escena para un enlace de 40 px.
#[derive(Clone, Debug, PartialEq)]
pub struct DrawingStyle {
    pub stroke: f64,
    pub double_offset: f64,
    pub inner_trim: f64,
    pub wedge_width: f64,
    pub hash_count: usize,
    pub hash_min: f64,
    pub hash_max: f64,
    pub hash_stroke: f64,
    /// Separación visible entre la tinta de una etiqueta y el enlace.
    pub label_gap: f64,
    /// Cómo **termina** el trazo fino: plano, cuadrado o redondo.
    ///
    /// ChemUSON ha dibujado siempre con el remate redondo, y es lo que el
    /// propietario prefiere: en un ángulo agudo dos topes redondos se funden
    /// en una curva, mientras que el inglete saca una punta larga. Sigue
    /// siendo lo que viene puesto. El trazo grueso termina siempre plano y lo
    /// cierra el relleno del vértice: media pluma de tope redondo en una
    /// línea de cinco unidades se notaría como un enlace más largo.
    pub cap: Cap,
    /// Cómo se **unen** dos tramos seguidos de un mismo trazo: redondeada,
    /// biselada o angular. No es lo mismo que el remate, aunque se
    /// confundan: el remate es el final de la línea y la unión es el
    /// vértice. Donde se ve es en lo que se dibuja de un trazo seguido
    /// —flechas, corchetes, marcos—, porque cada enlace es un trazo suyo.
    pub join: Join,
}

impl DrawingStyle {
    /// Lo de siempre: remate redondo en el trazo fino.
    pub fn round_ends(&self) -> bool {
        self.cap == Cap::Round
    }
}

pub const EDITORIAL: DrawingStyle = DrawingStyle {
    stroke: 2.6,
    double_offset: 4.2,
    inner_trim: 7.0,
    wedge_width: 9.0,
    hash_count: 6,
    hash_min: 2.0,
    hash_max: 10.0,
    hash_stroke: 2.2,
    label_gap: 2.5,
    cap: Cap::Round,
    join: Join::Round,
};

/// Para dibujar en la pantalla y en la hoja de todos los días: es el aspecto
/// con el que ChemUSON ha dibujado siempre.
pub const CLASSIC: DrawingStyle = EDITORIAL;

/// Para una figura de artículo: el trazo algo más fino, las cuñas más
/// estrechas y las rayas más juntas, que es lo que aguanta una reducción al
/// ancho de una columna.
pub const PUBLICATION: DrawingStyle = DrawingStyle {
    stroke: 2.2,
    double_offset: 4.0,
    inner_trim: 7.0,
    wedge_width: 8.0,
    hash_count: 7,
    hash_min: 1.8,
    hash_max: 9.0,
    hash_stroke: 1.9,
    label_gap: 2.3,
    cap: Cap::Round,
    join: Join::Round,
};

/// Para una pizarra o una diapositiva: todo más grueso y más separado, para
/// que se vea desde el fondo del aula.
pub const TEACHING: DrawingStyle = DrawingStyle {
    stroke: 3.6,
    double_offset: 5.4,
    inner_trim: 8.0,
    wedge_width: 12.0,
    hash_count: 5,
    hash_min: 2.6,
    hash_max: 13.0,
    hash_stroke: 3.0,
    label_gap: 3.2,
    cap: Cap::Round,
    join: Join::Round,
};

/// El aspecto con el que se dibuja ahora mismo. Es una preferencia de quien
/// usa el programa, no una propiedad del documento: un `.cmsn` abierto en
/// otro ordenador se dibuja con el gusto de quien lo abre, y lo que el
/// documento sí manda —el grosor de un enlace suelto, por ejemplo— sigue
/// mandando.
static CURRENT: std::sync::RwLock<DrawingStyle> = std::sync::RwLock::new(EDITORIAL);

/// El aspecto en uso.
pub fn current() -> DrawingStyle {
    CURRENT.read().map(|style| style.clone()).unwrap_or(EDITORIAL)
}

/// Cambia el aspecto con el que se dibuja de aquí en adelante.
pub fn use_style(style: DrawingStyle) {
    if let Ok(mut current) = CURRENT.write() {
        *current = style;
    }
}

impl DrawingStyle {
    /// Anchura con la que se dibuja un enlace según su estilo.
    pub fn bond_width(&self, bond: &chemuson_document::Bond) -> f64 {
        use chemuson_document::BondStyle;
        let base = bond.stroke_px.filter(|w| *w > 0.0).unwrap_or(self.stroke);
        let scale = base / self.stroke;
        match bond.style {
            BondStyle::Bold => (base * 2.2).max(base + 1.0),
            BondStyle::Wedge => (self.wedge_width * (0.72 + 0.28 * scale.max(1e-6).sqrt())).max(base * 2.3),
            BondStyle::Hashed => (self.hash_stroke * scale).max(base * 0.85),
            _ => base,
        }
    }
}

/// Colores de elemento. El azufre y los halógenos ligeros son más oscuros que
/// en la paleta CPK para que se lean sobre papel blanco.
pub fn element_color(symbol: &str) -> &'static str {
    match symbol {
        "N" => "#3050f8",
        "O" => "#e00d0d",
        "S" => "#a88600",
        "P" => "#d96c00",
        "F" => "#3f9a14",
        "Cl" => "#0f9d0f",
        "Br" => "#a62929",
        "I" => "#940094",
        "H" => "#000000",
        _ => "#333333",
    }
}
