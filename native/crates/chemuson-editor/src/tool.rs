//! Herramientas y sus opciones.

use std::sync::Arc;

use chemuson_document::{BondStereo, BondStyle, Fragment};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Symbol {
    Plus,
    Minus,
    /// Electrón desapareado: cambia la especie química.
    Radical,
    LonePair,
    RadicalCation,
    RadicalAnion,
    PartialPlus,
    PartialMinus,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChargeMode {
    Plus,
    Minus,
    Cycle,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Tool {
    Select,
    Lasso,
    /// Inclina la molécula como si girase en el espacio.
    Tilt,
    Erase,
    Bond,
    Chain,
    Ring,
    Atom,
    /// Átomo con esfera de coordinación.
    Sphere,
    Text,
    Charge(ChargeMode),
    Symbol(Symbol),
    /// Marca ondulada de punto de unión.
    Wavy,
    Arrow(String),
    Bracket(String),
    Orbital(String),
    Energy(String),
    /// Coloca un fragmento ya preparado: plantilla, molécula importada…
    Place(Arc<Placement>),
}

#[derive(Debug)]
pub struct Placement {
    pub name: String,
    pub fragment: Fragment,
    /// Vuelve a la selección después de colocarlo una vez.
    pub once: bool,
}

impl PartialEq for Placement {
    /// Cada preparación es una herramienta distinta.
    fn eq(&self, other: &Placement) -> bool {
        std::ptr::eq(self, other)
    }
}

impl Tool {
    pub fn is_selection(&self) -> bool {
        matches!(self, Tool::Select | Tool::Lasso | Tool::Tilt)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BondSpec {
    pub order: i32,
    pub style: BondStyle,
    pub stereo: BondStereo,
    pub aromatic: bool,
    /// Un clic sobre un enlace recorre simple, doble y triple.
    pub cycles: bool,
}

impl BondSpec {
    pub const fn plain(order: i32) -> Self {
        BondSpec {
            order,
            style: BondStyle::Plain,
            stereo: BondStereo::None,
            aromatic: false,
            cycles: order == 1,
        }
    }
    pub const fn styled(style: BondStyle, stereo: BondStereo) -> Self {
        BondSpec { order: 1, style, stereo, aromatic: false, cycles: false }
    }
    pub const fn aromatic() -> Self {
        BondSpec {
            order: 1,
            style: BondStyle::Plain,
            stereo: BondStereo::None,
            aromatic: true,
            cycles: false,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RingSpec {
    pub size: usize,
    pub aromatic: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DrawOptions {
    pub fixed_angles: bool,
    pub fixed_lengths: bool,
    pub angle_step: f64,
    pub element: String,
    pub bond: BondSpec,
    pub ring: RingSpec,
}

impl Default for DrawOptions {
    fn default() -> Self {
        DrawOptions {
            fixed_angles: true,
            fixed_lengths: true,
            angle_step: 30.0,
            element: "C".into(),
            bond: BondSpec::plain(1),
            ring: RingSpec { size: 6, aromatic: true },
        }
    }
}

pub const ARROWS: [(&str, &str); 16] = [
    ("forward", "Flecha de reacción"),
    ("forward_open", "Flecha abierta"),
    ("forward_dashed", "Flecha discontinua"),
    ("equilibrium", "Equilibrio"),
    ("equilibrium_dashed", "Equilibrio discontinuo"),
    ("both", "Flecha de resonancia"),
    ("both_open", "Resonancia abierta"),
    ("both_dashed", "Resonancia discontinua"),
    ("retrosynthetic", "Retrosíntesis"),
    ("retro", "Flecha inversa"),
    ("retro_open", "Flecha inversa abierta"),
    ("retro_dashed", "Flecha inversa discontinua"),
    ("curved", "Movimiento de dos electrones"),
    ("curved_fishhook", "Movimiento de un electrón"),
    ("line", "Línea"),
    ("line_dashed", "Línea discontinua"),
];

pub const BRACKETS: [(&str, &str); 10] = [
    ("[]", "Corchetes"),
    ("()", "Paréntesis"),
    ("{}", "Llaves"),
    ("[", "Corchete izquierdo"),
    ("]", "Corchete derecho"),
    ("{", "Llave izquierda"),
    ("}", "Llave derecha"),
    ("corner", "Esquinas"),
    ("frame", "Marco"),
    ("rounded_frame", "Marco redondeado"),
];

pub const SYMBOLS: [(Symbol, &str); 8] = [
    (Symbol::Radical, "Electrón desapareado"),
    (Symbol::LonePair, "Par solitario"),
    (Symbol::RadicalCation, "Radical catión"),
    (Symbol::RadicalAnion, "Radical anión"),
    (Symbol::PartialPlus, "Carga parcial positiva"),
    (Symbol::PartialMinus, "Carga parcial negativa"),
    (Symbol::Plus, "Signo más"),
    (Symbol::Minus, "Signo menos"),
];

pub const BONDS: [(BondSpec, &str); 11] = [
    (BondSpec::plain(1), "Enlace sencillo"),
    (BondSpec::plain(2), "Enlace doble"),
    (BondSpec::plain(3), "Enlace triple"),
    (BondSpec::aromatic(), "Enlace aromático"),
    (BondSpec::styled(BondStyle::Wedge, BondStereo::Up), "Cuña"),
    (BondSpec::styled(BondStyle::Hashed, BondStereo::Down), "Cuña rayada"),
    (BondSpec::styled(BondStyle::Wavy, BondStereo::Either), "Configuración desconocida"),
    (BondSpec::styled(BondStyle::Bold, BondStereo::None), "Enlace en negrita"),
    (BondSpec::styled(BondStyle::Interaction, BondStereo::None), "Interacción"),
    (BondSpec::styled(BondStyle::Coordination, BondStereo::None), "Enlace coordinativo"),
    (BondSpec::styled(BondStyle::Flex, BondStereo::None), "Enlace flexible"),
];
