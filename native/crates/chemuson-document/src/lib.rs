//! Modelo documental de ChemUSON, independiente de cualquier interfaz.

pub mod annotation;
pub mod document;
pub mod elements;
pub mod fischer;
pub mod fragment;
pub mod graph;
pub mod haworth;
pub mod kekule;
pub mod numbering;
pub mod perception;
pub mod persistence;
pub mod relation;
pub mod richtext;
pub mod settings;
pub mod stereo;

pub use annotation::{
    payload_rect, Annotation, AnnotationId, AnnotationKind, Arrow, Bracket, EnergyDiagram, ImageItem,
    Orbital, Point, Rect, TextItem, WavyAnchor,
};
pub use document::{Document, Revisions, Selection, StereoState};
pub use fragment::Fragment;
pub use graph::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};
pub use perception::{photo, structural, Policy};
pub use persistence::{load_file, save_file, LoadError};
pub use relation::{Kind as RelationKind, Relation};
pub use richtext::{Align, Paragraph, RichText, Run, Script, TextStyle};
pub use settings::Settings;
