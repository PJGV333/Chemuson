//! Qué son, unas con otras, las piezas sueltas de un dibujo, cuando quien dibuja lo declara.
//!
//! Dos moléculas en la misma hoja no dicen si son un hidrato, una mezcla o dos dibujos. Aquí se guarda lo
//! que declara su autor, y nada más: no se deduce ninguna relación. Cada pieza se recuerda por los átomos
//! que tenía. Si al editar deja de ser **una** pieza —se ha borrado, se ha partido o se ha unido a otra—
//! la declaración ya no describe el dibujo: se conserva, se dice que hay que revisarla y no se usa.

use std::collections::BTreeSet;

use crate::{AtomId, MolGraph};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Salt,
    Hydrate,
    Solvate,
    Adduct,
    Mixture,
    Independent,
}

impl Kind {
    pub const ALL: [Kind; 6] =
        [Kind::Salt, Kind::Hydrate, Kind::Solvate, Kind::Adduct, Kind::Mixture, Kind::Independent];

    /// El que va en el archivo.
    pub fn name(self) -> &'static str {
        match self {
            Kind::Salt => "salt",
            Kind::Hydrate => "hydrate",
            Kind::Solvate => "solvate",
            Kind::Adduct => "adduct",
            Kind::Mixture => "mixture",
            Kind::Independent => "independent",
        }
    }

    pub fn from_name(name: &str) -> Option<Kind> {
        Kind::ALL.into_iter().find(|one| one.name() == name)
    }

    /// Si las piezas forman una sola sustancia, con su proporción. En una mezcla la proporción no se sabe,
    /// y cada pieza sigue siendo la suya.
    pub fn is_one(self) -> bool {
        !matches!(self, Kind::Mixture | Kind::Independent)
    }
}

/// Una declaración: qué son, y los átomos de cada pieza cuando se declaró.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    pub kind: Kind,
    pub members: Vec<BTreeSet<AtomId>>,
}

/// Por qué no se puede declarar.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refused {
    /// Hacen falta al menos dos piezas.
    OnePiece,
    /// Un hidrato sin agua, o que es todo agua.
    NoWater,
    /// Una sal cuyas cargas no se compensan.
    Unbalanced(i32),
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Refused::OnePiece => f.write_str("Selecciona al menos dos piezas sueltas."),
            Refused::NoWater => f.write_str("Un hidrato necesita agua y algo más que agua."),
            Refused::Unbalanced(charge) => {
                write!(f, "Las cargas de una sal se compensan, y éstas suman {charge:+}.")
            }
        }
    }
}

pub type Pieces = Vec<BTreeSet<AtomId>>;

/// Una parte del dibujo que se nombra y se pesa junta.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Group {
    /// Lo declarado, si se ha declarado algo.
    pub kind: Option<Kind>,
    pub pieces: Pieces,
}

impl Group {
    pub fn atoms(&self) -> BTreeSet<AtomId> {
        self.pieces.iter().flatten().copied().collect()
    }
}

/// Si una pieza es una molécula de agua, con isótopos o sin ellos.
pub fn is_water(graph: &MolGraph, piece: &BTreeSet<AtomId>) -> bool {
    let atoms = || piece.iter().filter_map(|id| graph.atom(*id));
    let mut heavy = atoms().filter(|atom| atom.element != "H");
    let (Some(oxygen), None) = (heavy.next(), heavy.next()) else { return false };
    let drawn = piece.len() as i32 - 1;
    let neutral = atoms().all(|atom| atom.charge == 0 && atom.radical_electrons == 0);
    oxygen.element == "O" && neutral && drawn + graph.total_hydrogens(oxygen.id) == 2
}

fn charge(graph: &MolGraph, piece: &BTreeSet<AtomId>) -> i32 {
    piece.iter().filter_map(|id| graph.atom(*id)).map(|atom| atom.charge).sum()
}

impl Relation {
    /// La declaración de que estas piezas son `kind`, o por qué no puede serlo.
    pub fn new(graph: &MolGraph, pieces: Pieces, kind: Kind) -> Result<Relation, Refused> {
        if pieces.len() < 2 {
            return Err(Refused::OnePiece);
        }
        let water = pieces.iter().filter(|piece| is_water(graph, piece)).count();
        if kind == Kind::Hydrate && (water == 0 || water == pieces.len()) {
            return Err(Refused::NoWater);
        }
        let total: i32 = pieces.iter().map(|piece| charge(graph, piece)).sum();
        if kind == Kind::Salt && total != 0 {
            return Err(Refused::Unbalanced(total));
        }
        Ok(Relation { kind, members: pieces })
    }

    /// Lo mismo que [`Relation::live`], si lo declarado sigue pudiendo serlo: un hidrato cuya agua es ahora
    /// metanol ya no lo es.
    fn standing(&self, graph: &MolGraph, components: &[BTreeSet<AtomId>]) -> Option<Vec<usize>> {
        let live = self.live(components)?;
        let pieces = live.iter().map(|at| components[*at].clone()).collect();
        Relation::new(graph, pieces, self.kind).ok().map(|_| live)
    }

    /// Las piezas de ahora, una por cada una de las declaradas. Nada si ya no se corresponden.
    pub fn live(&self, components: &[BTreeSet<AtomId>]) -> Option<Vec<usize>> {
        let mut out = Vec::new();
        for member in &self.members {
            let mut touched = (0..components.len()).filter(|at| !components[*at].is_disjoint(member));
            let (Some(one), None) = (touched.next(), touched.next()) else { return None };
            if out.contains(&one) {
                return None;
            }
            out.push(one);
        }
        Some(out)
    }
}

/// Cómo se reparte el dibujo según lo declarado, y cuántas declaraciones ya no lo describen. Sin ninguna,
/// un solo grupo con todo, del que no se ha dicho nada.
pub fn groups(graph: &MolGraph, relations: &[Relation]) -> (Vec<Group>, usize) {
    let components = graph.components();
    let live: Vec<(Kind, Vec<usize>)> =
        relations.iter().filter_map(|one| Some((one.kind, one.standing(graph, &components)?))).collect();
    let stale = relations.len() - live.len();
    let mut free = vec![true; components.len()];
    let mut out = Vec::new();
    let pieces = |all: &[usize]| all.iter().map(|at| components[*at].clone()).collect();
    for (kind, all) in live.iter().filter(|(kind, _)| kind.is_one()) {
        all.iter().for_each(|at| free[*at] = false);
        out.push(Group { kind: Some(*kind), pieces: pieces(all) });
    }
    for (kind, all) in live.iter().filter(|(kind, _)| !kind.is_one()) {
        for at in all {
            if std::mem::replace(&mut free[*at], false) {
                out.push(Group { kind: Some(*kind), pieces: pieces(&[*at]) });
            }
        }
    }
    let rest: Vec<usize> = (0..components.len()).filter(|at| free[*at]).collect();
    if !rest.is_empty() {
        out.push(Group { kind: None, pieces: pieces(&rest) });
    }
    (out, stale)
}
