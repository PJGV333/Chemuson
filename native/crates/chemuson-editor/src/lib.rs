//! Editor de ChemUSON sin interfaz: recibe gestos y teclas en coordenadas de
//! pantalla, cambia el documento y describe lo que hay que dibujar encima.

pub mod angles;
pub mod configuration;
pub mod diagrams;
pub mod drawing;
pub mod editor;
pub mod insert;
pub mod labels;
pub mod overlay;
pub mod placement;
pub mod projections;
pub mod text_edit;
pub mod tool;
pub mod transform;

// El reparto de dobles enlaces vive ahora en el documento, que es quien
// tiene que mantener coherentes sus propias marcas aromáticas. Se reexporta
// para no cambiar a quien ya lo llamaba por aquí.
pub use chemuson_document::kekule;
pub use editor::{Button, Editor, Key, Modifiers, Request};
pub use overlay::{Mark, Tint};
pub use tool::{BondSpec, ChargeMode, DrawOptions, Placement, RingSpec, Symbol, Tool};
