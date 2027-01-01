//! El motor de nombres sistemáticos sobre la molécula entera.
//!
//! El orden es el de la norma y no se salta: percibir los grupos de **todo** el grafo, elegir el
//! principal (P-41), elegir el esqueleto que lo lleva (P-44), numerarlo (P-14.4) y nombrar, con la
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

use chemuson_cpe::characteristic::{find, Characteristic};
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
    /// Si lo es porque lleva un ácido que aquí no se dice como ácido.
    pub unsaid_acid: bool,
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

/// Si hay un ácido que aquí no se sabe decir como ácido: un tioácido o un imídico sale como «tiol» u
/// «ol» con su «oxo», que es la misma molécula, pero la norma lo nombra por su clase (P-41).
fn unsaid_acid(m: &Molecule, found: &[Characteristic]) -> bool {
    let chalcogen = |atom: usize| matches!(m.atom(atom).z, 8 | 16 | 34);
    (0..m.atom_count()).filter(|c| m.atom(*c).z == 6 && !m.rings().atom_in_ring[*c]).any(|c| {
        let near = m.neighbors(c);
        let double =
            near.iter().find(|n| m.order(n.bond) == 2 && (chalcogen(n.atom) || m.atom(n.atom).z == 7));
        let acid = near.iter().filter(|n| m.order(n.bond) == 1 && chalcogen(n.atom));
        let mut acid = acid.filter(|n| m.implicit_hydrogens(n.atom) == 1);
        double.is_some_and(|x| {
            acid.any(|y| !found.iter().any(|one| [c, x.atom, y.atom].iter().all(|a| one.atoms.contains(a))))
        })
    })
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
    let mut cover = cover::compare(m, &claims, &declared);
    piece.unwritten(&mut cover.gaps);
    Ok(Built {
        text: piece.text.clone(),
        cover,
        decision,
        root: part(&piece, String::new()),
        alternative: piece.is_alternative(),
        unsaid_acid: unsaid_acid(m, &found),
        steps: builder.steps(),
    })
}
