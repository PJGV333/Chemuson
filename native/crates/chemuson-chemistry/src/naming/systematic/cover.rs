//! Lo que un nombre dice, sumado y puesto al lado de la molécula.
//!
//! Cada trozo del nombre declara qué átomos y enlaces cuenta **con las constantes de su palabra**:
//! «hydroxy» es un oxígeno neutro con un enlace sencillo, y de ahí sale que lleva un hidrógeno. Eso no
//! se copia de la molécula: se compara con ella. Una rama olvidada es un átomo que nadie cuenta, y un
//! nombre equivocado es un hidrógeno, una carga o un orden que no cuadra. La fórmula sale igual en dos
//! isómeros; esto no.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_cpe::Molecule;

/// Un átomo tal como lo cuenta el nombre.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Told {
    pub z: u8,
    pub charge: i32,
    pub isotope: Option<i32>,
    /// Cuántos enlaces le tocan: los que no se cuentan son hidrógenos.
    pub valence: i32,
    /// Cuántos enlaces de más le tocan en el sistema conjugado de su anillo: uno, o dos si es «didehidro».
    pub shared: i32,
    /// Si su palabra admite electrones desapareados: los dice «-ilo», y «-ilio» no los niega en un N⁺.
    pub open: bool,
    /// Las masas de sus hidrógenos isotópicos, en orden: «(2,2-2H2)» son dos.
    pub tagged: Vec<i32>,
}

impl Told {
    pub fn new(z: u8) -> Told {
        Told::charged(z, 0)
    }

    pub fn charged(z: u8, charge: i32) -> Told {
        let valence = match z {
            6 | 14 | 32 | 50 | 82 => 4 - charge.abs(),
            5 | 13 | 31 | 49 | 81 => 3 - charge,
            7 | 15 | 33 | 51 | 83 => 3 + charge,
            8 | 16 | 34 | 52 => 2 + charge,
            _ => 1 + charge,
        };
        Told { z, charge, isotope: None, valence, shared: 0, open: false, tagged: Vec::new() }
    }

    pub fn valence(self, valence: i32) -> Told {
        Told { valence, ..self }
    }

    pub fn isotope(self, isotope: Option<i32>) -> Told {
        Told { isotope, ..self }
    }
}

/// El orden que el nombre da a un enlace.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    Of(i32),
    /// De un sistema con el máximo de dobles no acumulados: cuál es el doble no se dice.
    Conjugated,
}

/// Una configuración que el nombre escribe.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Site {
    Atom(usize),
    Bond(usize),
    /// Una cadena de `cumulenes`, por su sitio en la lista.
    Axis(usize),
}

/// Lo que cuenta un trozo.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Claims {
    pub atoms: Vec<(usize, Told)>,
    pub bonds: Vec<(usize, usize, Order)>,
    pub sites: Vec<Site>,
}

/// Algo que el nombre no dice, o dice y no es.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Gap {
    MissingAtom(usize),
    RepeatedAtom(usize),
    Element(usize),
    Charge(usize),
    Isotope(usize),
    Hydrogens(usize),
    Radical(usize),
    /// Un enlace, por su índice.
    MissingBond(usize),
    BondOrder(usize),
    /// Un enlace que el nombre dice y la molécula no tiene.
    InventedBond(usize, usize),
    Configuration(Site),
    InventedConfiguration(Site),
}

/// El resultado de comparar.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cover {
    /// Átomos y enlaces de la molécula, sin los hidrógenos dibujados sin más.
    pub atoms: usize,
    pub bonds: usize,
    pub covered_atoms: usize,
    pub covered_bonds: usize,
    pub gaps: Vec<Gap>,
}

impl Cover {
    pub fn complete(&self) -> bool {
        self.gaps.is_empty() && self.covered_atoms == self.atoms && self.covered_bonds == self.bonds
    }
}

pub fn compare(m: &Molecule, claims: &[&Claims], declared: &BTreeSet<Site>) -> Cover {
    let mut out = Cover::default();
    let real = |atom: usize| !m.is_drawn_hydrogen(atom) && !m.is_isotopic_hydrogen(atom);
    let mut told: BTreeMap<usize, &Told> = BTreeMap::new();
    for (atom, what) in claims.iter().flat_map(|one| &one.atoms) {
        if told.insert(*atom, what).is_some() {
            out.gaps.push(Gap::RepeatedAtom(*atom));
        }
    }
    let mut orders: BTreeMap<usize, Order> = BTreeMap::new();
    for (a, b, order) in claims.iter().flat_map(|one| &one.bonds) {
        match m.bond_between(*a, *b) {
            Some(bond) if !orders.contains_key(&bond) => _ = orders.insert(bond, *order),
            _ => out.gaps.push(Gap::InventedBond(*a, *b)),
        }
    }
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        if !real(a) || !real(b) {
            continue;
        }
        out.bonds += 1;
        match orders.get(&bond) {
            None => out.gaps.push(Gap::MissingBond(bond)),
            Some(Order::Of(order)) if *order != m.order(bond) => out.gaps.push(Gap::BondOrder(bond)),
            Some(Order::Conjugated) if !matches!(m.order(bond), 1..=3) => out.gaps.push(Gap::BondOrder(bond)),
            Some(_) => out.covered_bonds += 1,
        }
    }
    for atom in (0..m.atom_count()).filter(|atom| real(*atom)) {
        // Sus hidrógenos isotópicos se escriben con él, pero son átomos y enlaces de la molécula.
        let tagged = m.isotopic_hydrogens(atom);
        out.atoms += 1 + tagged.len();
        out.bonds += tagged.len();
        let seen = m.atom(atom);
        let Some(what) = told.get(&atom) else {
            out.gaps.push(Gap::MissingAtom(atom));
            continue;
        };
        out.covered_atoms += 1;
        if tagged == what.tagged {
            out.covered_atoms += tagged.len();
            out.covered_bonds += tagged.len();
        }
        let mut used = what.shared;
        let mut doubled = 0;
        for near in m.neighbors(atom) {
            match orders.get(&near.bond) {
                Some(Order::Of(order)) => used += order,
                Some(Order::Conjugated) => {
                    used += 1;
                    doubled += m.order(near.bond) - 1;
                }
                None => {}
            }
        }
        let hydrogens = m.implicit_hydrogens(atom) + tagged.len() as i32;
        let checks = [
            (seen.z == what.z, Gap::Element(atom)),
            (seen.charge == what.charge, Gap::Charge(atom)),
            (
                seen.isotope.filter(|mass| *mass != 0) == what.isotope && tagged == what.tagged,
                Gap::Isotope(atom),
            ),
            (!seen.radical || what.open, Gap::Radical(atom)),
            (doubled == what.shared && what.valence - used == hydrogens, Gap::Hydrogens(atom)),
        ];
        out.gaps.extend(checks.into_iter().filter(|(good, _)| !good).map(|(_, gap)| gap));
    }
    let written: BTreeSet<Site> = claims.iter().flat_map(|one| one.sites.iter().copied()).collect();
    out.gaps.extend(declared.difference(&written).map(|site| Gap::Configuration(*site)));
    out.gaps.extend(written.difference(declared).map(|site| Gap::InventedConfiguration(*site)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use chemuson_cpe::examples::drawn;

    /// Propan-1-ol, contado como si el nombre fuera «etanol»: sobra un carbono, y se ve.
    #[test]
    fn a_forgotten_branch_is_seen_even_if_the_rest_matches() {
        let m =
            drawn(&[("C", 3, 0), ("C", 2, 0), ("C", 2, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (3, 4, 1)]);
        let mut claims = Claims {
            atoms: vec![(1, Told::new(6)), (2, Told::new(6)), (3, Told::new(8))],
            bonds: vec![(1, 2, Order::Of(1)), (2, 3, Order::Of(1))],
            sites: Vec::new(),
        };
        let cover = compare(&m, &[&claims], &BTreeSet::new());
        assert!(!cover.complete());
        assert!(cover.gaps.contains(&Gap::MissingAtom(0)));
        assert!(cover.gaps.contains(&Gap::MissingBond(0)));
        // El carbono al que le falta la rama tendría un hidrógeno de más.
        assert!(cover.gaps.contains(&Gap::Hydrogens(1)));
        claims.atoms.push((0, Told::new(6)));
        claims.bonds.push((0, 1, Order::Of(1)));
        assert!(compare(&m, &[&claims], &BTreeSet::new()).complete());
    }

    #[test]
    fn what_the_name_invents_is_seen_too() {
        let m = drawn(&[("C", 3, 0), ("O", 0, -1)], &[(1, 2, 1)]);
        let claims = Claims {
            atoms: vec![(0, Told::new(6)), (1, Told::new(8))],
            bonds: vec![(0, 1, Order::Of(2))],
            sites: vec![Site::Atom(0)],
        };
        let gaps = compare(&m, &[&claims], &BTreeSet::new()).gaps;
        for gap in [Gap::Charge(1), Gap::BondOrder(0), Gap::InventedConfiguration(Site::Atom(0))] {
            assert!(gaps.contains(&gap), "{gap:?} no está en {gaps:?}");
        }
    }
}
