//! Modelo documental de ChemUSON, independiente de cualquier interfaz.

pub mod annotation;
pub mod document;
pub mod elements;
pub mod fragment;
pub mod graph;
pub mod persistence;
pub mod richtext;
pub mod settings;
pub mod stereo;

pub use annotation::{Annotation, AnnotationId, AnnotationKind, Point, Rect};
pub use document::{Document, Revisions, Selection, StereoState};
pub use fragment::Fragment;
pub use graph::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};
pub use persistence::{load_file, save_file, LoadError};
pub use settings::Settings;
