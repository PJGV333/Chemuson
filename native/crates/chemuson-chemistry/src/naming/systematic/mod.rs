//! El motor de nombres sistemáticos sobre la molécula entera.
//!
//! El orden es el de la norma y no se salta: percibir los grupos de **todo** el grafo, elegir el
//! principal (P-41), elegir el esqueleto que lo lleva (P-44), numerarlo (P-31.1.4) y nombrar, con la
//! misma pieza y las veces que haga falta, lo que cuelga. Luego se suma lo que el nombre dice y se
//! compara con la molécula: si no cuadra átomo por átomo y enlace por enlace, no hay nombre.

mod build;
pub mod cover;
mod parent;
mod skeleton;
mod substituents;
mod words;

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use chemuson_cpe::characteristic::find;
use chemuson_cpe::Molecule;

use build::{Builder, Fail, Piece};
pub use cover::{Cover, Gap, Site};
pub use parent::Decision;

/// Un trozo del nombre tal como queda fuera de aquí: qué se lee, qué numera y qué lleva dentro.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Part {
    pub text: String,
    /// El localizador que ocupa en el trozo que lo lleva, si lo tiene.
    pub at: String,
    /// Sus átomos numerados, con la numeración **de este trozo**.
    pub atoms: Vec<(usize, String)>,
    pub parts: Vec<Part>,
}

/// Un nombre construido y comparado con la molécula.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Built {
    pub text: String,
    pub cover: Cover,
    pub decision: Decision,
    pub root: Part,
    /// Si es correcto pero la norma prefiere otro para alguno de sus anillos.
    pub alternative: bool,
    /// Cuánto costó.
    pub steps: usize,
}

/// Por qué no hay nombre.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    Unsupported(&'static str),
    Limit,
}

fn part(piece: &Piece, at: String) -> Part {
    Part {
        text: piece.text.clone(),
        at,
        atoms: piece.atoms.iter().map(|(atom, label)| (*atom, label.to_string())).collect(),
        parts: piece.parts.iter().map(|(at, one)| part(one, at.to_string())).collect(),
    }
}

/// Nombra una molécula de un solo componente. `letters` son los descriptores que tiene declarados.
pub fn build(m: &Molecule, letters: BTreeMap<Site, String>) -> Result<Built, Refusal> {
    let declared: BTreeSet<Site> = letters.keys().copied().collect();
    let found = find(m);
    let builder = Builder::new(m, &found, letters);
    let (piece, decision) = builder.whole(&found).map_err(|why| match why {
        Fail::Unsupported(what) => Refusal::Unsupported(what),
        Fail::Limit => Refusal::Limit,
    })?;
    let piece = Rc::new(piece);
    let mut claims = Vec::new();
    piece.told(&mut claims);
    let cover = cover::compare(m, &claims, &declared);
    Ok(Built {
        text: piece.text.clone(),
        cover,
        decision,
        root: part(&piece, String::new()),
        alternative: piece.is_alternative(),
        steps: builder.steps(),
    })
}
