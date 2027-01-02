//! Dibujo de documentos de ChemUSON, independiente de la interfaz.
//!
//! [`build`] convierte un documento en una lista de primitivas vectoriales. El
//! lienzo, el PNG, el SVG y el PDF usan esa misma lista.

pub mod annotations;
pub mod bond;
pub mod diagram;
pub mod emf;
pub mod font;
pub mod harmonics;
pub mod image;
pub mod junction;
pub mod label;
pub mod molecule;
pub mod numbering;
pub mod orbital;
pub mod pdf;
pub mod plate;
pub mod png;
pub mod raster;
mod refine;
pub mod scene;
pub mod style;
pub mod svg;
pub mod text;

use chemuson_document::Document;

pub use molecule::Layout;
pub use scene::{Color, Node, ObjectRef, Prim, Scene};
pub use style::{current, use_style, DrawingStyle, CLASSIC, EDITORIAL, PUBLICATION, TEACHING};

/// Dibuja el documento completo.
pub fn build(document: &Document) -> Scene {
    let pen = style::current();
    let layout = Layout::new(document, &pen);
    let graph = document.graph();
    let mut scene = Scene::default();
    scene.nodes.extend(graph.bonds().filter_map(|bond| layout.bond_node(bond)));
    scene.nodes.extend(graph.atoms().filter_map(|atom| layout.junction_node(atom)));
    scene.nodes.extend(layout.ring_nodes());
    scene.nodes.extend(graph.atoms().filter_map(|atom| layout.atom_node(atom)));
    scene.nodes.extend(layout.number_nodes());
    scene.nodes.extend(document.annotations().filter_map(|a| annotations::node(document, a)));
    scene.sort();
    scene
}
