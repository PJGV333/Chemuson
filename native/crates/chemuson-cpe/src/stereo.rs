//! Dónde **puede** haber estereoquímica.
//!
//! Esto contesta a una pregunta concreta y sólo a ésa: en qué átomos y en
//! qué enlaces la constitución de la molécula permite que haya dos formas
//! distintas. No dice cuál de las dos está dibujada, ni asigna R o S, ni Z
//! o E: para eso hacen falta las reglas de Cahn–Ingold–Prelog completas y la
//! geometría del dibujo, y ninguna de las dos cosas está aquí.
//!
//! Que sirva para lo que sirve: avisar de un centro sin declarar, contar los
//! estereocentros de una molécula, y saber dónde hay que mirar.

use crate::graph::Molecule;
use crate::symmetry::Classes;

/// Qué clase de sitio es.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Un átomo tetraédrico con cuatro sustituyentes distintos.
    Tetrahedral,
    /// Un doble enlace con dos sustituyentes distintos en cada extremo.
    DoubleBond,
}

/// Un sitio donde puede haber estereoquímica.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Site {
    pub kind: Kind,
    /// El átomo, o el primer extremo del enlace.
    pub atom: usize,
    /// El enlace, en un doble enlace.
    pub bond: Option<usize>,
    pub why: &'static str,
}

/// Lo que se ve de un sustituyente desde el centro: su clase, o la de los
/// hidrógenos, que se tratan como un sustituyente más.
const HYDROGEN: usize = usize::MAX;

/// Los sitios donde la constitución permite estereoquímica.
///
/// **No es una lista de estereocentros declarados.** Un centro de esta lista
/// puede estar sin declarar en el dibujo, y una molécula con dos centros de
/// esta lista puede ser meso —aquiral— sin que el motor lo sepa: decidirlo
/// exige comparar las dos mitades con las reglas de CIP.
pub fn sites(m: &Molecule) -> Vec<Site> {
    let classes = crate::symmetry::classes(m);
    let mut found = Vec::new();
    for atom in 0..m.atom_count() {
        if let Some(site) = tetrahedral(m, &classes, atom) {
            found.push(site);
        }
    }
    for bond in 0..m.bond_count() {
        if let Some(site) = double_bond(m, &classes, bond) {
            found.push(site);
        }
    }
    found
}

/// Las clases de los sustituyentes de un átomo, con los hidrógenos dentro.
fn substituents(m: &Molecule, classes: &Classes, atom: usize) -> Vec<usize> {
    let mut around: Vec<usize> =
        m.neighbors(atom).iter().map(|neighbor| classes.of_atom[neighbor.atom]).collect();
    around.extend(std::iter::repeat_n(HYDROGEN, m.atoms()[atom].hydrogens.max(0) as usize));
    around
}

fn tetrahedral(m: &Molecule, classes: &Classes, atom: usize) -> Option<Site> {
    let seen = &m.atoms()[atom];
    if seen.is_pseudo() {
        return None;
    }
    let shell = crate::chemistry::shell(m, atom);
    // Cuatro enlaces σ y ningún π: tetraédrico. Con pares libres cuenta el
    // número estérico, que para un nitrógeno de amina es cuatro y por eso
    // no entra: su inversión es rápida y no hay dos formas separables.
    if shell.pi != 0 || shell.sigma != 4 || m.degree(atom) < 3 {
        return None;
    }
    let around = substituents(m, classes, atom);
    let mut distinct = around.clone();
    distinct.sort_unstable();
    distinct.dedup();
    (distinct.len() == 4).then_some(Site {
        kind: Kind::Tetrahedral,
        atom,
        bond: None,
        why: "cuatro sustituyentes constitucionalmente distintos",
    })
}

fn double_bond(m: &Molecule, classes: &Classes, bond: usize) -> Option<Site> {
    let seen = &m.bonds()[bond];
    if seen.order != 2 || seen.aromatic {
        return None;
    }
    let (a, b) = m.ends(bond);
    // En un anillo pequeño el doble enlace no puede ser trans: no hay dos
    // formas. Ocho es el tamaño a partir del cual sí las hay.
    let rings = crate::cycles::perceive(m);
    if rings
        .rings_of_atom(a)
        .iter()
        .any(|ring| rings.rings[*ring].bonds.contains(&bond) && rings.rings[*ring].size() < 8)
    {
        return None;
    }
    for end in [a, b] {
        let other = if end == a { b } else { a };
        let mut around: Vec<usize> = m
            .neighbors(end)
            .iter()
            .filter(|neighbor| neighbor.atom != other)
            .map(|neighbor| classes.of_atom[neighbor.atom])
            .collect();
        around.extend(std::iter::repeat_n(HYDROGEN, m.atoms()[end].hydrogens.max(0) as usize));
        if around.len() != 2 {
            return None; // Un extremo con un solo sustituyente no distingue.
        }
        if around[0] == around[1] {
            return None; // Dos sustituyentes iguales: no hay dos formas.
        }
    }
    Some(Site {
        kind: Kind::DoubleBond,
        atom: a,
        bond: Some(bond),
        why: "dos sustituyentes distintos en cada extremo",
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;

    fn how_many(m: &Molecule, kind: Kind) -> usize {
        sites(m).iter().filter(|site| site.kind == kind).count()
    }

    #[test]
    fn an_alanine_has_one_centre_and_a_glycine_none() {
        // Alanina: el carbono α, con NH₂, COOH, CH₃ y H.
        let alanine = drawn(
            &[("C", 3, 0), ("C", 1, 0), ("N", 2, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 1), (4, 5, 2), (4, 6, 1)],
        );
        assert_eq!(how_many(&alanine, Kind::Tetrahedral), 1);
        // Glicina: el mismo carbono con dos hidrógenos, y ninguno.
        let glycine = drawn(
            &[("C", 2, 0), ("N", 2, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)],
            &[(1, 2, 1), (1, 3, 1), (3, 4, 2), (3, 5, 1)],
        );
        assert_eq!(how_many(&glycine, Kind::Tetrahedral), 0, "dos hidrógenos iguales");
    }

    #[test]
    fn a_symmetric_carbon_is_not_a_centre() {
        // 2-propanol: dos metilos iguales.
        let propanol =
            drawn(&[("C", 3, 0), ("C", 1, 0), ("C", 3, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(how_many(&propanol, Kind::Tetrahedral), 0);
        // 2-butanol: un metilo y un etilo, y ya son distintos.
        let butanol = drawn(
            &[("C", 3, 0), ("C", 1, 0), ("C", 2, 0), ("C", 3, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)],
        );
        assert_eq!(how_many(&butanol, Kind::Tetrahedral), 1);
    }

    #[test]
    fn the_double_bonds_that_can_be_cis_or_trans() {
        // 2-buteno: un metilo y un hidrógeno en cada extremo.
        let butene =
            drawn(&[("C", 3, 0), ("C", 1, 0), ("C", 1, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 2), (3, 4, 1)]);
        assert_eq!(how_many(&butene, Kind::DoubleBond), 1);
        // Isobutileno: dos metilos en un extremo, y no hay dos formas.
        let isobutene =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("C", 3, 0), ("C", 2, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 2)]);
        assert_eq!(how_many(&isobutene, Kind::DoubleBond), 0);
        // Y en un ciclohexeno el doble enlace no puede ser trans.
        let cyclohexene = drawn(
            &[("C", 1, 0), ("C", 1, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 1, 1)],
        );
        assert_eq!(how_many(&cyclohexene, Kind::DoubleBond), 0, "no cabe un trans de seis");
    }

    #[test]
    fn the_sugar_has_its_five_centres() {
        // β-D-glucopiranosa, sin declarar la configuración: C1 a C5.
        let glucose = drawn(
            &[
                ("C", 1, 0), // C1, anomérico
                ("C", 1, 0), // C2
                ("C", 1, 0), // C3
                ("C", 1, 0), // C4
                ("C", 1, 0), // C5
                ("O", 0, 0), // O del anillo
                ("O", 1, 0), // OH del C1
                ("O", 1, 0), // OH del C2
                ("O", 1, 0), // OH del C3
                ("O", 1, 0), // OH del C4
                ("C", 2, 0), // C6
                ("O", 1, 0), // OH del C6
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 1, 1),
                (1, 7, 1),
                (2, 8, 1),
                (3, 9, 1),
                (4, 10, 1),
                (5, 11, 1),
                (11, 12, 1),
            ],
        );
        assert_eq!(how_many(&glucose, Kind::Tetrahedral), 5, "C1, C2, C3, C4 y C5");
    }

    #[test]
    fn a_nitrogen_with_three_substituents_is_not_counted() {
        // La inversión de una amina es rápida: no hay dos formas separables,
        // y el motor no la cuenta.
        let amine =
            drawn(&[("N", 1, 0), ("C", 3, 0), ("C", 2, 0), ("C", 3, 0)], &[(1, 2, 1), (1, 3, 1), (3, 4, 1)]);
        assert_eq!(how_many(&amine, Kind::Tetrahedral), 0);
    }

    #[test]
    fn the_engine_does_not_pretend_to_know_which_form_it_is() {
        // El ácido tartárico tiene dos centros, y una de sus formas es meso
        // —aquiral—. El motor dice que hay dos sitios, que es verdad, y no
        // dice si la molécula es quiral, que es lo que no sabe.
        let tartaric = drawn(
            &[
                ("C", 0, 0),
                ("O", 0, 0),
                ("O", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("C", 0, 0),
                ("O", 0, 0),
                ("O", 1, 0),
            ],
            &[
                (1, 2, 2),
                (1, 3, 1),
                (1, 4, 1),
                (4, 5, 1),
                (4, 6, 1),
                (6, 7, 1),
                (6, 8, 1),
                (8, 9, 2),
                (8, 10, 1),
            ],
        );
        let sites = sites(&tartaric);
        assert_eq!(sites.len(), 2, "dos carbonos con cuatro sustituyentes distintos");
        assert!(sites.iter().all(|site| site.kind == Kind::Tetrahedral));
    }
}
