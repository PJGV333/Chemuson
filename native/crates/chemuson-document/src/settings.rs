//! Preferencias visuales guardadas con cada documento.

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::numbering::Numbering;

/// Escribe un número entero cuando no tiene parte decimal.
fn whole<S: serde::Serializer>(value: &f64, out: S) -> Result<S::Ok, S::Error> {
    if value.fract() == 0.0 && value.is_finite() && value.abs() < 1e15 {
        out.serialize_i64(*value as i64)
    } else {
        out.serialize_f64(*value)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// El tamaño de la hoja se guarda entero: la versión anterior lo usa para
    /// contar las líneas de la cuadrícula y no admite decimales.
    #[serde(serialize_with = "whole")]
    pub paper_width: f64,
    #[serde(serialize_with = "whole")]
    pub paper_height: f64,
    pub show_grid: bool,
    pub show_rulers: bool,
    pub bond_length: f64,
    pub use_aromatic_circles: bool,
    pub show_carbons: bool,
    pub show_hydrogens: bool,
    pub use_element_colors: bool,
    pub font_family: String,
    pub font_size: f64,
    pub font_bold: bool,
    pub font_italic: bool,
    pub font_underline: bool,
    pub canvas_opacity: f64,
    /// Sólo se guarda si se usa: la versión anterior no conoce el campo.
    #[serde(skip_serializing_if = "Numbering::is_off")]
    pub numbering: Numbering,
    pub name_advanced_enabled: bool,
    pub name_rdkit_isolated: bool,
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            paper_width: 800.0,
            paper_height: 1000.0,
            show_grid: false,
            show_rulers: false,
            bond_length: 40.0,
            use_aromatic_circles: false,
            show_carbons: false,
            show_hydrogens: false,
            use_element_colors: true,
            font_family: "Arial".into(),
            font_size: 11.0,
            font_bold: false,
            font_italic: false,
            font_underline: false,
            canvas_opacity: 1.0,
            numbering: Numbering::Off,
            name_advanced_enabled: true,
            name_rdkit_isolated: true,
            extra: Map::new(),
        }
    }
}
