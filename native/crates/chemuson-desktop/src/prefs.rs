//! Preferencias de la aplicación, separadas de las del documento.

use std::collections::BTreeMap;
use std::path::PathBuf;

use serde::{Deserialize, Serialize};

use crate::theme::Appearance;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Wheel {
    /// La rueda desplaza la hoja; con Ctrl, la amplía.
    #[default]
    Pan,
    Zoom,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Panel {
    #[default]
    Properties,
    Analysis,
    Issues,
    Templates,
    Model,
    Spectra,
    Sheet,
}

/// Cómo se dibuja: un gusto de quien usa el programa, no del documento.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Pen {
    /// Con el que ChemUSON ha dibujado siempre.
    #[default]
    Classic,
    /// Para una figura de artículo.
    Publication,
    /// Para la pizarra y las diapositivas.
    Teaching,
    /// El que haya montado quien dibuja.
    Custom,
}

impl Pen {
    pub fn style(self, custom: &Drawing) -> chemuson_render::DrawingStyle {
        match self {
            Pen::Classic => chemuson_render::CLASSIC,
            Pen::Publication => chemuson_render::PUBLICATION,
            Pen::Teaching => chemuson_render::TEACHING,
            Pen::Custom => custom.style(),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Pen::Classic => "ChemUSON clásico",
            Pen::Publication => "Publicación",
            Pen::Teaching => "Docencia",
            Pen::Custom => "Personalizado",
        }
    }
}

/// Las medidas del dibujo que se pueden tocar a mano. Se guardan aparte del
/// perfil para no perderlas al probar otro.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Drawing {
    pub stroke: f64,
    pub double_offset: f64,
    pub wedge_width: f64,
    pub hash_count: usize,
    pub label_gap: f64,
    /// Cómo termina el trazo fino: «plano», «cuadrado» o «redondo».
    pub cap: Ending,
    /// Cómo se unen dos tramos de un mismo trazo: «redondeada», «biselada»
    /// o «angular». No es lo mismo que el remate.
    pub join: Corner,
    /// Lo que guardaban las preferencias antiguas. Se lee para no perder lo
    /// que alguien eligiera entonces y ya no se escribe.
    #[serde(skip_serializing)]
    pub round_ends: Option<bool>,
}

/// Los tres remates de línea que existen.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Ending {
    Butt,
    Square,
    #[default]
    Round,
}

/// Las tres uniones de línea que existen.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Corner {
    #[default]
    Round,
    Bevel,
    Miter,
}

impl Ending {
    pub const ALL: [(Ending, &'static str); 3] =
        [(Ending::Round, "redondo"), (Ending::Butt, "plano"), (Ending::Square, "cuadrado")];

    fn of(cap: chemuson_render::scene::Cap) -> Ending {
        match cap {
            chemuson_render::scene::Cap::Butt => Ending::Butt,
            chemuson_render::scene::Cap::Square => Ending::Square,
            chemuson_render::scene::Cap::Round => Ending::Round,
        }
    }

    fn cap(self) -> chemuson_render::scene::Cap {
        match self {
            Ending::Butt => chemuson_render::scene::Cap::Butt,
            Ending::Square => chemuson_render::scene::Cap::Square,
            Ending::Round => chemuson_render::scene::Cap::Round,
        }
    }
}

impl Corner {
    pub const ALL: [(Corner, &'static str); 3] =
        [(Corner::Round, "redondeada"), (Corner::Bevel, "biselada"), (Corner::Miter, "angular")];

    fn of(join: chemuson_render::scene::Join) -> Corner {
        match join {
            chemuson_render::scene::Join::Bevel => Corner::Bevel,
            chemuson_render::scene::Join::Miter => Corner::Miter,
            chemuson_render::scene::Join::Round => Corner::Round,
        }
    }

    fn join(self) -> chemuson_render::scene::Join {
        match self {
            Corner::Bevel => chemuson_render::scene::Join::Bevel,
            Corner::Miter => chemuson_render::scene::Join::Miter,
            Corner::Round => chemuson_render::scene::Join::Round,
        }
    }
}

impl Default for Drawing {
    fn default() -> Self {
        let s = chemuson_render::CLASSIC;
        Drawing {
            stroke: s.stroke,
            double_offset: s.double_offset,
            wedge_width: s.wedge_width,
            hash_count: s.hash_count,
            label_gap: s.label_gap,
            cap: Ending::of(s.cap),
            join: Corner::of(s.join),
            round_ends: None,
        }
    }
}

impl Drawing {
    pub fn style(&self) -> chemuson_render::DrawingStyle {
        // Lo que no se puede tocar se queda como en el aspecto clásico, para
        // que un ajuste suelto no descuadre el resto del dibujo.
        chemuson_render::DrawingStyle {
            stroke: self.stroke,
            double_offset: self.double_offset,
            wedge_width: self.wedge_width,
            hash_count: self.hash_count.max(2),
            label_gap: self.label_gap,
            // Unas preferencias de antes sólo decían si el remate era
            // redondo: eso se respeta mientras no se elija otra cosa.
            cap: match self.round_ends {
                Some(false) if self.cap == Ending::Round => Ending::Butt,
                _ => self.cap,
            }
            .cap(),
            join: self.join.join(),
            hash_stroke: chemuson_render::CLASSIC.hash_stroke * self.stroke / chemuson_render::CLASSIC.stroke,
            ..chemuson_render::CLASSIC
        }
    }

    /// Las medidas de un perfil, para empezar a tocar desde ahí.
    pub fn of(style: &chemuson_render::DrawingStyle) -> Drawing {
        Drawing {
            stroke: style.stroke,
            double_offset: style.double_offset,
            wedge_width: style.wedge_width,
            hash_count: style.hash_count,
            label_gap: style.label_gap,
            cap: Ending::of(style.cap),
            join: Corner::of(style.join),
            round_ends: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Prefs {
    pub appearance: Appearance,
    pub interface_scale: f32,
    pub wheel: Wheel,
    pub window: (f64, f64),
    pub maximized: bool,
    pub inspector: bool,
    pub inspector_width: f32,
    pub panel: Panel,
    pub spectra: crate::spectra::Which,
    pub recent: Vec<PathBuf>,
    pub folder: Option<PathBuf>,
    pub autosave_seconds: u64,
    pub fixed_angles: bool,
    pub fixed_lengths: bool,
    pub angle_step: f64,
    pub show_issues: bool,
    /// Resolución de las imágenes copiadas y exportadas, en ppp.
    pub image_dpi: f64,
    pub transparent_images: bool,
    pub check_updates: bool,
    pub welcome_seen: bool,
    /// Ajustes con los que nacen los documentos.
    pub sheet: SheetDefaults,
    pub print: crate::print::Setup,
    /// Permitir que «Nombre a estructura» consulte PubChem.
    pub online_names: bool,
    pub assistant: chemuson_assistant::model::Setup,
    /// Atajos cambiados por el usuario, por orden.
    pub shortcuts: BTreeMap<String, String>,
    /// El perfil de dibujo y las medidas de «Personalizado».
    pub pen: Pen,
    pub drawing: Drawing,
    /// El aspecto de la numeración a la vista.
    pub numbers: crate::guide::Look,
    /// Lo último que se eligió para una entrada de cálculo cuántico.
    pub calculation: chemuson_chemistry::model3d::Calculation,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SheetDefaults {
    pub width: f64,
    pub height: f64,
    pub bond_length: f64,
    pub font_family: String,
    pub font_size: f64,
    pub element_colors: bool,
    pub show_carbons: bool,
    pub show_hydrogens: bool,
}

impl Default for SheetDefaults {
    fn default() -> Self {
        let s = chemuson_document::Settings::default();
        SheetDefaults {
            width: s.paper_width,
            height: s.paper_height,
            bond_length: s.bond_length,
            font_family: s.font_family,
            font_size: s.font_size,
            element_colors: s.use_element_colors,
            show_carbons: s.show_carbons,
            show_hydrogens: s.show_hydrogens,
        }
    }
}

impl Default for Prefs {
    fn default() -> Self {
        Prefs {
            appearance: Appearance::System,
            interface_scale: 1.0,
            wheel: Wheel::Pan,
            window: (1280.0, 820.0),
            maximized: false,
            inspector: true,
            inspector_width: 288.0,
            panel: Panel::Properties,
            spectra: Default::default(),
            recent: Vec::new(),
            folder: None,
            autosave_seconds: 30,
            fixed_angles: true,
            fixed_lengths: true,
            angle_step: 30.0,
            show_issues: true,
            image_dpi: 300.0,
            transparent_images: false,
            check_updates: false,
            welcome_seen: false,
            sheet: SheetDefaults::default(),
            print: crate::print::Setup::default(),
            online_names: false,
            assistant: Default::default(),
            shortcuts: BTreeMap::new(),
            pen: Pen::default(),
            drawing: Drawing::default(),
            numbers: Default::default(),
            calculation: Default::default(),
        }
    }
}

impl Prefs {
    pub fn remember(&mut self, path: PathBuf) {
        self.folder = path.parent().map(PathBuf::from);
        self.recent.retain(|p| *p != path);
        self.recent.insert(0, path);
        self.recent.truncate(12);
    }
}
