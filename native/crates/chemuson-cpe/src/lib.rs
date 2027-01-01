//! ChemUSON Chemical Perception Engine: lo que se puede saber de una
//! molécula mirando su grafo.
//!
//! Este crate no depende de nada: ni del documento, ni de la ventana, ni de
//! RDKit, ni de Python. Recibe una **foto** de la molécula —átomos, enlaces
//! y sus atributos— y responde preguntas sobre ella. La foto no se edita:
//! cuando el documento cambia, se tira y se toma otra. Por eso no puede
//! desincronizarse del grafo de verdad, que vive en el documento y es el
//! único mutable.
//!
//! Dentro se trabaja con **índices densos** `0..n`, que es lo que permite
//! usar vectores en vez de tablas hash. Esos índices son de esta foto y de
//! ninguna otra: la identidad persistente es el `AtomId` del documento, y el
//! mapeo entre las dos cosas está en [`graph::Molecule`].
//!
//! Lo que el motor contesta lleva siempre dicho **de dónde sale**: lo que
//! estaba declarado, lo que se deduce de la conectividad sin más, y lo que
//! depende de un modelo químico. El motor no rellena lo que no sabe.

pub mod characteristic;
pub mod chemistry;
pub mod cip;
pub mod coordination;
pub mod coverage;
pub mod cycles;
pub mod descriptors;
pub mod examples;
pub mod graph;
pub mod groups;
pub mod hydrides;
pub mod ions;
pub mod kekule;
pub mod matrices;
pub mod numbering;
pub mod priorities;
pub mod stereo;
pub mod symmetry;
pub mod testing;
pub mod topology;

pub use graph::{Atom, Bond, Link, Molecule, Policy};

/// Identidad de un átomo en el documento. No es el índice denso.
pub type AtomId = i64;

/// Identidad de un enlace en el documento. No es el índice denso.
pub type BondId = i64;

/// De dónde sale un dato: la escala que el propietario pidió distinguir.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Origin {
    /// Lo dijo quien dibujó la molécula.
    Declared,
    /// Se deduce de la conectividad y de lo declarado, sin elegir modelo.
    Topological,
    /// Depende del modelo químico que se haya elegido.
    Model,
    /// Depende del dibujo en el papel.
    Geometry2D,
    /// Depende de coordenadas en el espacio.
    Geometry3D,
    /// Haría falta un cálculo electrónico.
    Electronic,
    /// No se sabe, y decirlo es parte de la respuesta.
    Unknown,
}

impl Origin {
    pub fn name(self) -> &'static str {
        match self {
            Origin::Declared => "declarado",
            Origin::Topological => "topológico",
            Origin::Model => "modelo químico",
            Origin::Geometry2D => "geometría 2D",
            Origin::Geometry3D => "geometría 3D",
            Origin::Electronic => "cálculo electrónico",
            Origin::Unknown => "desconocido",
        }
    }
}
