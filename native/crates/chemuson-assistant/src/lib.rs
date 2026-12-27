//! Lo que ChemUSON consulta fuera: nombres de compuestos y, si el usuario lo
//! configura, un modelo de lenguaje. Nada de esto se usa sin pedirlo.

pub mod model;
pub mod names;
pub mod net;

pub use names::{Cache, Found, Source};
pub use net::Trouble;
