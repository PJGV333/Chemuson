//! Servicios químicos de la aplicación, sin Python.
//!
//! RDKit se usa desde C++ (`csrc/service.cpp`) en un proceso auxiliar: el
//! propio ejecutable con [`worker::ARGUMENT`]. Así un fallo nativo o un cálculo
//! interminable no afectan a la ventana.

pub mod abbreviations;
mod chains;
pub mod client;
pub mod cml;
pub mod elemental;
#[cfg(feature = "rdkit")]
mod ffi;
pub mod formats;
mod line;
pub mod model3d;
pub mod molfile;
pub mod naming;
pub mod prepare;
pub mod redraw;
pub mod spectra;
pub mod stereo;
mod wedges;
pub mod worker;

pub use chemuson_cpe::coordination;
pub use client::{Cancel, Fault, Service};
pub use formats::{Exported, Format};
