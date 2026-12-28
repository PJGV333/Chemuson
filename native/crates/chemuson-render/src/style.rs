//! Parámetros editoriales del dibujo molecular.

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
    /// Cómo termina el trazo fino: redondo, o a escuadra con el vértice
    /// cerrado por un inglete.
    ///
    /// ChemUSON ha dibujado siempre con el remate redondo, y es lo que el
    /// propietario prefiere: en un ángulo agudo dos topes redondos se funden
    /// en una curva, mientras que el inglete saca una punta larga. La
    /// alternativa se conserva aquí —la usan los trazos gruesos siempre— para
    /// cuando haya dónde elegirla.
    pub round_ends: bool,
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
    round_ends: true,
};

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
