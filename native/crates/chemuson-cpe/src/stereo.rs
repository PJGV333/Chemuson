//! Dónde **puede** haber estereoquímica.
//!
//! Esto contesta a una pregunta concreta y sólo a ésa: en qué átomos y en
//! qué enlaces la constitución de la molécula permite que haya dos formas
//! distintas. No dice cuál de las dos está dibujada, ni asigna R o S, ni Z
//! o E: para eso hacen falta las reglas de Cahn–Ingold–Prelog completas y la
//! geometría del dibujo, y ninguna de las dos cosas está aquí.
//!
//! Un centro puede serlo sólo por la **configuración** de sus ramas: dos dobles enlaces
//! iguales en la constitución, uno *Z* y otro *E*. Ésos se dicen aparte, como
//! [`Kind::Dependent`]: si hay dos formas depende de lo que se declare en las ramas. Quien
//! tenga la geometría de toda la molécula lo resuelve con [`assign`].
//!
//! Que sirva para lo que sirve: avisar de un centro sin declarar, contar los
//! estereocentros de una molécula, y saber dónde hay que mirar.

use std::collections::BTreeMap;

use crate::cip::Outcome;
use crate::graph::Molecule;

/// Qué clase de sitio es.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Un átomo tetraédrico con cuatro sustituyentes distintos.
    Tetrahedral,
    /// Un doble enlace con dos sustituyentes distintos en cada extremo.
    DoubleBond,
    /// Un número impar de dobles enlaces seguidos: los cuatro sustituyentes de los extremos
    /// están en un plano, y es *Z* o *E* como si fuera uno solo (P-93.4.2.3).
    Cumulene,
    /// Un número par de dobles enlaces seguidos: los sustituyentes de un extremo están
    /// girados un cuarto de vuelta respecto de los del otro, y hay un eje quiral (P-93.4.2.2).
    Axis,
    /// Un átomo tetraédrico, un doble enlace si lleva `bond` o un cumuleno si lleva `chain`, con sustituyentes iguales
    /// en la constitución que pueden diferir en la configuración: serlo o no depende de ella.
    Dependent,
}

/// Un sitio donde puede haber estereoquímica.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Site {
    pub kind: Kind,
    /// El átomo, o el primer extremo del enlace.
    pub atom: usize,
    /// El enlace, en un doble enlace.
    pub bond: Option<usize>,
    /// Cuál de [`cumulenes`], en una cadena de dobles enlaces.
    pub chain: Option<usize>,
    pub why: &'static str,
}

impl Site {
    /// Si es de un átomo solo.
    pub fn is_centre(&self) -> bool {
        self.bond.is_none() && self.chain.is_none()
    }

    /// Los dos extremos, cada uno con el átomo que tiene enfrente. Nada, si es un centro.
    pub fn ends(&self, m: &Molecule, layout: &Layout) -> Vec<(usize, usize)> {
        match (self.bond, self.chain.and_then(|chain| layout.chains.get(chain))) {
            (Some(bond), _) => {
                let (a, b) = m.ends(bond);
                vec![(a, b), (b, a)]
            }
            (None, Some(chain)) => tips(&chain.atoms).to_vec(),
            (None, None) => Vec::new(),
        }
    }
}

/// Lo que se ve de un sustituyente desde el centro: su clase, o la de los
/// hidrógenos, que se tratan como un sustituyente más.
const HYDROGEN: usize = usize::MAX;
const LONE_PAIR: usize = usize::MAX - 1;

/// Los sitios donde la constitución permite estereoquímica.
///
/// **No es una lista de estereocentros declarados.** Un centro de esta lista
/// puede estar sin declarar en el dibujo, y una molécula con dos centros de
/// esta lista puede ser meso —aquiral— sin que el motor lo sepa: decidirlo
/// exige comparar las dos mitades con las reglas de CIP.
pub fn sites(m: &Molecule) -> Vec<Site> {
    let classes = crate::symmetry::classes(m);
    let class = |ligand: &Ligand| match ligand {
        Ligand::Atom(atom) if m.is_drawn_hydrogen(*atom) => HYDROGEN,
        Ligand::Atom(atom) => classes.of_atom[*atom],
        Ligand::Hydrogen => HYDROGEN,
        Ligand::LonePair => LONE_PAIR,
    };
    // Los ligandos que comparten clase con otro del mismo grupo.
    let twins = |around: &[Ligand]| -> Vec<Ligand> {
        let same = |one: &&Ligand| around.iter().filter(|two| class(one) == class(two)).count() > 1;
        around.iter().filter(same).copied().collect()
    };
    let mut found = Vec::new();
    let mut unit = vec![false; m.atom_count()];
    let mut open: Vec<Candidate> = Vec::new();
    let around: Vec<_> = (0..m.atom_count()).map(|atom| ligands(m, atom)).collect();
    let equal: Vec<_> = around.iter().map(|around| around.as_ref().map(|around| twins(around))).collect();
    let held = held_by_rings(m, &equal);
    for ((atom, unit), equal) in unit.iter_mut().enumerate().zip(equal) {
        let Some(equal) = equal else { continue };
        let why = if equal.is_empty() {
            "cuatro sustituyentes constitucionalmente distintos"
        } else {
            match held.get(&atom) {
                Some(Outcome::Distinct { .. }) => {
                    "ligandos iguales que se distinguen por cómo se cierran los anillos"
                }
                // No se llegó a saber. Callarlo sería decir que no lo es.
                Some(Outcome::Undecided { why, .. }) if *why == crate::cip::TOO_MUCH => {
                    let why = "ligandos iguales en anillos: compararlos pedía demasiado trabajo";
                    *unit = true;
                    found.push(Site { kind: Kind::Dependent, atom, bond: None, chain: None, why });
                    continue;
                }
                _ => {
                    open.push(Candidate { ends: [atom, atom], bond: None, chain: None, equal });
                    continue;
                }
            }
        };
        *unit = true;
        found.push(Site { kind: Kind::Tetrahedral, atom, bond: None, chain: None, why });
    }
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        if m.order(bond) != 2 {
            continue;
        }
        let (Some(one), Some(two)) = (end_ligands(m, a, b), end_ligands(m, b, a)) else { continue };
        if cannot_turn(m, bond).is_some() {
            continue;
        }
        let equal = [twins(&one), twins(&two)].concat();
        if !equal.is_empty() {
            open.push(Candidate { ends: [a, b], bond: Some(bond), chain: None, equal });
            continue;
        }
        unit[a] = true;
        unit[b] = true;
        let why = "dos sustituyentes distintos en cada extremo";
        found.push(Site { kind: Kind::DoubleBond, atom: a, bond: Some(bond), chain: None, why });
    }
    for (index, chain) in cumulenes(m).iter().enumerate() {
        let [(a, near), (b, far)] = tips(chain);
        let (Some(one), Some(two)) = (end_ligands(m, a, near), end_ligands(m, b, far)) else { continue };
        let equal = [twins(&one), twins(&two)].concat();
        if !equal.is_empty() {
            open.push(Candidate { ends: [a, b], bond: None, chain: Some(index), equal });
            continue;
        }
        (unit[a], unit[b]) = (true, true);
        let kind = if twisted(chain) { Kind::Axis } else { Kind::Cumulene };
        let why = "dobles enlaces seguidos con dos sustituyentes distintos en cada extremo";
        found.push(Site { kind, atom: a, bond: None, chain: Some(index), why });
    }
    found.extend(dependent(m, open, unit));
    found
}

/// Algo que sería una unidad si los ligandos que la constitución iguala se distinguieran.
struct Candidate {
    ends: [usize; 2],
    bond: Option<usize>,
    chain: Option<usize>,
    equal: Vec<Ligand>,
}

/// Los candidatos que sólo pueden serlo por la configuración de sus ramas. `unit` dice qué
/// átomos llevan ya un sitio.
fn dependent(m: &Molecule, mut open: Vec<Candidate>, unit: Vec<bool>) -> Vec<Site> {
    // Dos hidrógenos o dos pares libres no se distinguen nunca.
    open.retain(|one| {
        one.equal.iter().all(|ligand| matches!(ligand, Ligand::Atom(atom) if !m.is_drawn_hydrogen(*atom)))
    });
    // Cada una de las ramas iguales tiene que llevar algo con configuración: un sitio, u
    // otro candidato que siga en pie —los dos carbonos de un 1,4-dimetilciclohexano
    // se sostienen el uno al otro—. Se quitan hasta que no cae ninguno.
    loop {
        let mut live = unit.clone();
        open.iter().flat_map(|one| one.ends).for_each(|atom| live[atom] = true);
        let before = open.len();
        open.retain(|one| {
            one.equal.iter().all(|ligand| {
                let Ligand::Atom(start) = ligand else { return false };
                let mut seen = vec![false; m.atom_count()];
                one.ends.iter().for_each(|end| seen[*end] = true);
                seen[*start] = true;
                let mut stack = vec![*start];
                while let Some(atom) = stack.pop() {
                    if live[atom] {
                        return true;
                    }
                    for next in m.neighbors(atom) {
                        if !std::mem::replace(&mut seen[next.atom], true) {
                            stack.push(next.atom);
                        }
                    }
                }
                false
            })
        });
        if open.len() == before {
            break;
        }
    }
    let why = "sustituyentes iguales en la constitución que pueden diferir en la configuración";
    open.into_iter()
        .map(|one| Site { kind: Kind::Dependent, atom: one.ends[0], bond: one.bond, chain: one.chain, why })
        .collect()
}

/// Los átomos con ligandos iguales en anillos distintos: el espiro `Xaabb` de P-93.5.3.2 y sus
/// parientes. Si la constitución sola los distingue, son unidades. `equal` son los ligandos
/// repetidos de cada átomo que podría serlo.
fn held_by_rings(m: &Molecule, equal: &[Option<Vec<Ligand>>]) -> BTreeMap<usize, Outcome> {
    let inside = |atom: usize, ligand: &Ligand| {
        let Ligand::Atom(other) = ligand else { return false };
        m.bond_between(atom, *other).is_some_and(|bond| m.rings().bond_in_ring[bond])
    };
    let asked: Vec<(usize, Option<usize>)> = equal
        .iter()
        .enumerate()
        .filter_map(|(atom, equal)| Some((atom, equal.as_ref()?)))
        .filter(|(atom, equal)| equal.len() >= 3 && equal.iter().all(|ligand| inside(*atom, ligand)))
        .map(|(atom, _)| (atom, None))
        .collect();
    if asked.is_empty() {
        return BTreeMap::new();
    }
    let answers = judge_all(m, &Layout::silent(m), &asked, 0);
    asked.iter().map(|(atom, _)| *atom).zip(answers.into_iter().map(|judged| judged.outcome)).collect()
}

/// Los cuatro ligandos de un átomo que puede ser un centro, los dibujados primero. `None` si
/// no puede.
///
/// Un tetraedro sin enlaces π, o un azufre, un fósforo o sus parientes, que lo son también
/// con ellos y con un par libre en vez de un cuarto ligando (P-93.2, P-93.3.3). Una amina se
/// invierte deprisa y no cuenta. Tampoco un átomo con un `=O` y un `O⁻`, que son el mismo
/// oxígeno, ni un metal, cuya geometría no se supone.
pub fn ligands(m: &Molecule, atom: usize) -> Option<[Ligand; 4]> {
    let seen = m.atom(atom);
    let near = m.neighbors(atom);
    let hydrogens = seen.hydrogens.max(0) as usize;
    if seen.is_pseudo() || !(2..=4).contains(&near.len()) || m.implicit_hydrogens(atom) > 1 {
        return None;
    }
    let pi: i32 = near.iter().map(|n| (m.order(n.bond) - 1).max(0)).sum();
    let bonds = near.len() + hydrogens;
    let heavy = matches!(seen.z, 15 | 16 | 33 | 34 | 51 | 52);
    let light = matches!(seen.z, 5 | 6 | 7 | 13 | 14 | 31 | 32 | 50 | 82);
    let lone = match bonds {
        4 if heavy || (light && pi == 0) => false,
        3 if matches!(seen.z, 16 | 34 | 52) && (seen.charge, pi) == (0, 1) => true,
        3 if matches!(seen.z, 16 | 34 | 52) && (seen.charge, pi) == (1, 0) => true,
        3 if matches!(seen.z, 15 | 33 | 51) && (seen.charge, pi, hydrogens) == (0, 0, 0) => true,
        _ => return None,
    };
    let ends = |order: i32, charge: i32| {
        near.iter()
            .filter(move |n| {
                m.degree(n.atom) == 1 && m.order(n.bond) == order && m.atom(n.atom).charge == charge
            })
            .map(|n| (m.atom(n.atom).z, m.atom(n.atom).isotope))
    };
    if pi > 0 && ends(2, 0).any(|double| ends(1, -1).any(|single| single == double)) {
        return None;
    }
    let mut out = [Ligand::LonePair; 4];
    near.iter().zip(&mut out).for_each(|(n, place)| *place = Ligand::Atom(n.atom));
    if hydrogens == 1 {
        out[near.len()] = Ligand::Hydrogen;
    }
    (out.contains(&Ligand::LonePair) == lone).then_some(out)
}

/// Los dos ligandos de un extremo de un doble enlace, sin contar el otro extremo. `None` si
/// no son dos. En un nitrógeno el par libre es uno de ellos (P-93.4.2.1.3); si el otro es un
/// hidrógeno no se cuenta, que cambia de sitio con facilidad y no se dibuja.
pub fn end_ligands(m: &Molecule, end: usize, other: usize) -> Option<[Ligand; 2]> {
    let mut around = Vec::new();
    for near in m.neighbors(end).iter().filter(|near| near.atom != other) {
        if m.order(near.bond) != 1 {
            return None;
        }
        around.push(Ligand::Atom(near.atom));
    }
    let seen = m.atom(end);
    around.extend(std::iter::repeat_n(Ligand::Hydrogen, seen.hydrogens.max(0) as usize));
    if around.len() == 1 && seen.z == 7 && seen.charge == 0 && m.implicit_hydrogens(end) == 0 {
        around.push(Ligand::LonePair);
    }
    <[Ligand; 2]>::try_from(around).ok()
}

/// Las cadenas de dos o más dobles enlaces seguidos cuyos extremos llevan dos sustituyentes de
/// verdad y que caben derechas: los átomos de cada una, de punta a punta.
///
/// Los de dentro son carbonos, o el N⁺ de un 2-azaalenio, sin nada más. No está una carbodiimida
/// ni ninguna otra con un nitrógeno en la punta: su par libre se invierte y no hay dos formas
/// que separar. Ni la de un anillo de menos de ocho átomos, que no puede ser recta.
pub fn cumulenes(m: &Molecule) -> Vec<Vec<usize>> {
    let inner = |atom: usize| {
        let seen = m.atom(atom);
        (seen.z == 6 || (seen.z, seen.charge) == (7, 1))
            && seen.hydrogens == 0
            && m.degree(atom) == 2
            && m.neighbors(atom).iter().all(|near| m.order(near.bond) == 2)
    };
    let mut out = Vec::new();
    for start in (0..m.atom_count()).filter(|atom| !inner(*atom)) {
        for first in m.neighbors(start).iter().filter(|near| m.order(near.bond) == 2 && inner(near.atom)) {
            let mut chain = vec![start, first.atom];
            let mut last = first.atom;
            while inner(last) {
                let before = chain[chain.len() - 2];
                let Some(next) = m.neighbors(last).iter().find(|near| near.atom != before) else { break };
                last = next.atom;
                chain.push(last);
            }
            let [(a, near), (b, far)] = tips(&chain);
            // Cada una se encuentra por sus dos puntas.
            if a >= b {
                continue;
            }
            let real =
                |end, other| end_ligands(m, end, other).is_some_and(|two| !two.contains(&Ligand::LonePair));
            let straight = chain
                .windows(2)
                .all(|pair| m.bond_between(pair[0], pair[1]).is_some_and(|b| cannot_turn(m, b).is_none()));
            if real(a, near) && real(b, far) && straight {
                out.push(chain);
            }
        }
    }
    out
}

/// Las dos puntas de una cadena, cada una con el átomo que le sigue hacia dentro.
fn tips(chain: &[usize]) -> [(usize, usize); 2] {
    let last = chain.len() - 1;
    [(chain[0], chain[1]), (chain[last], chain[last - 1])]
}

/// Si las puntas están giradas un cuarto de vuelta: con un número par de dobles enlaces.
fn twisted(chain: &[usize]) -> bool {
    chain.len() % 2 == 1
}

/// Por qué un doble enlace no admite dos formas, si no las admite.
pub(crate) fn cannot_turn(m: &Molecule, bond: usize) -> Option<&'static str> {
    if m.order(bond) != 2 {
        return Some("no es un doble enlace");
    }
    if m.bond(bond).aromatic {
        return Some("es un enlace aromático");
    }
    // En un anillo pequeño el doble enlace no puede ser trans: no hay dos formas. Ocho es
    // el tamaño a partir del cual sí las hay (P-93.5.3.3).
    let small = m.rings().bond_in_ring[bond]
        && m.rings().rings.iter().any(|ring| ring.size() < 8 && ring.bonds.contains(&bond));
    small.then_some("en un anillo de menos de ocho átomos no hay dos formas")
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

// ───────────────────────────────────────────────────────────────────────
// Descriptores: qué forma es la dibujada
// ───────────────────────────────────────────────────────────────────────

/// Un ligando de una unidad.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ligand {
    Atom(usize),
    /// El hidrógeno implícito.
    Hydrogen,
    /// Un par libre: número atómico cero, siempre el último.
    LonePair,
}

/// Los sentidos de un centro tetraédrico.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hand {
    R,
    S,
    /// *r*: pseudoasimétrico, no cambia al reflejar la molécula.
    LittleR,
    /// *s*.
    LittleS,
}

impl Hand {
    pub fn letter(self) -> &'static str {
        match self {
            Hand::R => "R",
            Hand::S => "S",
            Hand::LittleR => "r",
            Hand::LittleS => "s",
        }
    }
}

/// Los sentidos de un doble enlace.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Z,
    E,
    /// Como *Z*, pero entre ligandos enantiomorfos: cambia al reflejar (P-92.1.1(f)).
    SeqCis,
    SeqTrans,
}

impl Side {
    pub fn letter(self) -> &'static str {
        match self {
            Side::Z => "Z",
            Side::E => "E",
            Side::SeqCis => "seqCis",
            Side::SeqTrans => "seqTrans",
        }
    }
}

/// Los sentidos de un eje quiral.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Turn {
    M,
    P,
    /// *m*: no cambia al reflejar la molécula.
    LittleM,
    /// *p*.
    LittleP,
}

impl Turn {
    pub fn letter(self) -> &'static str {
        match self {
            Turn::M => "M",
            Turn::P => "P",
            Turn::LittleM => "m",
            Turn::LittleP => "p",
        }
    }
}

/// Lo que sale de mirar un sitio con el dibujo delante.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Decision<T> {
    /// El dibujo lo dice, y es esto.
    Is(T),
    /// No se puede decir, y por qué. No es lo mismo que no haberlo mirado.
    No(&'static str),
}

// ── Geometría sin letras ───────────────────────────────────────────────

/// Cómo están puestos los cuatro ligandos de un centro: mirando desde el primero, los otros
/// tres van al revés que las agujas del reloj, o como ellas. No dice nada de prioridades.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Centre {
    pub ligands: [Ligand; 4],
    pub counterclockwise: bool,
}

/// Dos ligandos de un doble enlace, uno por extremo en el orden de `Molecule::ends`, y si
/// están del mismo lado.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Planar {
    pub ligands: [Ligand; 2],
    pub together: bool,
}

/// Una cadena de [`cumulenes`] y cómo está puesta.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    pub atoms: Vec<usize>,
    /// Un ligando de cada punta, en el orden de `atoms`. Si las puntas están en un plano,
    /// `together` es que están del mismo lado; si están giradas, que mirando la cadena de
    /// punta a punta se va del más cercano al más lejano como las agujas del reloj.
    pub seen: Result<Planar, &'static str>,
}

impl Chain {
    pub fn twisted(&self) -> bool {
        twisted(&self.atoms)
    }

    /// Lo que dice el dibujo. `places` son las **direcciones** de los ligandos de cada punta,
    /// como en [`Centre::read`], también la del siguiente átomo de la cadena.
    pub fn read(m: &Molecule, atoms: &[usize], places: [&[Place]; 2]) -> Chain {
        let seen = if twisted(atoms) { twist(m, atoms, places) } else { flat(m, atoms, places) };
        Chain { atoms: atoms.to_vec(), seen }
    }
}

/// Un ligando de una punta: a la izquierda de la cadena, y hacia quien mira.
type Lean = (Ligand, f64, f64);

/// Los ligandos dibujados de las dos puntas, vistos siempre a lo largo de la cadena de la
/// primera a la segunda.
fn leans(m: &Molecule, atoms: &[usize], places: [&[Place]; 2]) -> Result<[Vec<Lean>; 2], &'static str> {
    let mut out = [Vec::new(), Vec::new()];
    for (index, (end, inner)) in tips(atoms).into_iter().enumerate() {
        let to = |atom: usize| {
            let at = places[index].iter().find(|place| place.atom == Some(atom))?.at;
            let flat = at[0].hypot(at[1]);
            (at[2].is_finite() && flat.is_finite() && flat > 1e-9)
                .then(|| ([at[0] / flat, at[1] / flat], at[2] / flat))
        };
        let (mut along, _) = to(inner).ok_or("el dibujo no dice hacia dónde va la cadena")?;
        if index == 1 {
            along = [-along[0], -along[1]];
        }
        for ligand in end_ligands(m, end, inner).ok_or("un extremo no tiene dos sustituyentes")? {
            let Ligand::Atom(atom) = ligand else { continue };
            let (at, up) = to(atom).ok_or("el dibujo no dice hacia dónde sale un sustituyente")?;
            out[index].push((ligand, along[0] * at[1] - along[1] * at[0], up));
        }
        if out[index].is_empty() {
            return Err("un extremo no tiene sustituyentes dibujados");
        }
    }
    Ok(out)
}

/// De qué lado sale un ligando de cada punta, con todo en el plano.
fn flat(m: &Molecule, atoms: &[usize], places: [&[Place]; 2]) -> Result<Planar, &'static str> {
    let mut chosen = Vec::new();
    for end in leans(m, atoms, places)? {
        let clear: Vec<&Lean> = end.iter().filter(|(_, left, _)| left.abs() >= 1e-3).collect();
        if let [one, two] = clear[..] {
            if one.1 * two.1 > 0.0 {
                return Err("los dos sustituyentes de un extremo están dibujados del mismo lado");
            }
        }
        chosen.push(**clear.first().ok_or("un sustituyente cae sobre el eje: el dibujo no decide")?);
    }
    Ok(Planar { ligands: [chosen[0].0, chosen[1].0], together: chosen[0].1 * chosen[1].1 > 0.0 })
}

/// Hacia dónde gira la cadena: una punta está en el papel y la otra, atravesada, lleva cuñas.
fn twist(m: &Molecule, atoms: &[usize], places: [&[Place]; 2]) -> Result<Planar, &'static str> {
    let ends = leans(m, atoms, places)?;
    // Del segundo ligando al primero. Si sólo hay uno, el hidrógeno que falta está enfrente.
    let across = |end: &[Lean]| match end {
        [one, two, ..] => (one.1 - two.1, one.2 - two.2),
        [one] => (one.1, one.2),
        [] => (0.0, 0.0),
    };
    let (one, two) = (across(&ends[0]), across(&ends[1]));
    // Mirando a lo largo de la cadena, con la izquierda a la izquierda: de arriba a la derecha
    // se va como las agujas del reloj.
    let turns: Vec<f64> =
        [one.0 * two.1, -one.1 * two.0].into_iter().filter(|turn| turn.abs() > 1e-2).collect();
    match turns[..] {
        [] => Err(NO_TWIST),
        [one, two] if one * two < 0.0 => Err("las cuñas de las dos puntas se contradicen"),
        [turn, ..] => Ok(Planar { ligands: [ends[0][0].0, ends[1][0].0], together: turn > 0.0 }),
    }
}

/// La geometría de todas las unidades de una molécula. Donde no la hay, por qué.
#[derive(Clone, Debug, PartialEq)]
pub struct Layout {
    /// Por átomo.
    pub centres: Vec<Result<Centre, &'static str>>,
    /// Por enlace.
    pub bonds: Vec<Result<Planar, &'static str>>,
    /// Las de [`cumulenes`], en el mismo orden.
    pub chains: Vec<Chain>,
}

impl Layout {
    /// Sin geometría ninguna.
    pub fn silent(m: &Molecule) -> Layout {
        Layout {
            centres: vec![Err(SILENT); m.atom_count()],
            bonds: vec![Err(SILENT); m.bond_count()],
            chains: cumulenes(m).into_iter().map(|atoms| Chain { atoms, seen: Err(SILENT) }).collect(),
        }
    }

    /// La imagen especular.
    pub fn mirrored(&self) -> Layout {
        let turn = |centre: &Result<Centre, _>| {
            centre.map(|centre| Centre { counterclockwise: !centre.counterclockwise, ..centre })
        };
        let other = |chain: &Chain| {
            let turned = chain.twisted();
            let seen = chain.seen.map(|seen| Planar { together: seen.together != turned, ..seen });
            Chain { seen, ..chain.clone() }
        };
        Layout {
            centres: self.centres.iter().map(turn).collect(),
            bonds: self.bonds.clone(),
            chains: self.chains.iter().map(other).collect(),
        }
    }
}

/// Si se va de un orden a otro con un número impar de cambios. `None` si no llevan lo mismo.
pub(crate) fn odd<T: PartialEq + Copy>(one: &[T], two: &[T]) -> Option<bool> {
    let mut rest = one.to_vec();
    let mut swaps = 0;
    if one.len() != two.len() {
        return None;
    }
    for (at, wanted) in two.iter().enumerate() {
        let found = at + rest[at..].iter().position(|have| have == wanted)?;
        if found != at {
            rest.swap(at, found);
            swaps += 1;
        }
    }
    Some(swaps % 2 == 1)
}

impl Centre {
    /// El sentido, con los ligandos de mayor a menor. El par libre puede faltar: es el último.
    pub fn hand(&self, order: &[Ligand]) -> Option<Hand> {
        let mut order = order.to_vec();
        if order.len() == 3 {
            order.push(Ligand::LonePair);
        }
        // Desde el primero, los demás al revés que las agujas del reloj: desde enfrente del
        // último, los tres primeros también, y eso es S.
        Some(if odd(&self.ligands, &order)? == self.counterclockwise { Hand::R } else { Hand::S })
    }

    /// Lo que dice un dibujo plano con cuñas, donde la `z` de cada [`Place`] es sólo una marca: hacia
    /// quien mira, hacia atrás o nada.
    ///
    /// Cada marca declara un sentido ella sola: el de los otros enlaces vistos desde la suya. Si
    /// dos se contradicen, la respuesta dependería de cuánto se imagine levantada cada una, y si
    /// los otros dos están alineados con el centro, de un grado más o menos. En los dos casos el
    /// dibujo no lo dice, y se contesta eso.
    pub fn drawn(m: &Molecule, center: usize, places: &[Place]) -> Result<Centre, &'static str> {
        // En una «T» exacta el volumen es cero y parecería que falta la cuña.
        let read = Centre::read(m, center, places);
        let seen: Vec<[f64; 3]> =
            places.iter().filter(|place| place.atom.is_some()).map(|place| place.at).collect();
        let cross = |a: [f64; 3], b: [f64; 3]| a[0] * b[1] - a[1] * b[0];
        let mut told: Option<bool> = None;
        for (index, arrow) in seen.iter().enumerate().filter(|(_, arrow)| arrow[2] != 0.0) {
            // Los demás, en el orden que conserva la mano al dejar éste el primero.
            let rest: Vec<[f64; 3]> = (1..seen.len()).map(|step| seen[(index + step) % seen.len()]).collect();
            let (turn, least) = match rest[..] {
                [a, b] => (cross(a, b), LEVEL),
                // Con cuatro, quitar uno y girar los demás cambia la mano una vez de cada dos.
                [a, b, c] => {
                    let turn = cross(a, b) + cross(b, c) + cross(c, a);
                    (if index % 2 == 0 { turn } else { -turn }, 1e-3)
                }
                _ => return read,
            };
            if turn.abs() < least {
                continue;
            }
            let sense = (turn > 0.0) == (arrow[2] > 0.0);
            if told.is_some_and(|told| told != sense) {
                return Err(CONTRARY);
            }
            told = Some(sense);
        }
        match told {
            None if seen.iter().any(|arrow| arrow[2] != 0.0) => Err(NO_SENSE),
            _ => read,
        }
    }

    /// La configuración de cuatro direcciones en el espacio. Ver [`hand`].
    pub fn read(m: &Molecule, center: usize, places: &[Place]) -> Result<Centre, &'static str> {
        let around = ligands(m, center).ok_or("un centro tetraédrico tiene cuatro sustituyentes")?;
        let mut arrows = [[f64::NAN; 3]; 4];
        for (ligand, arrow) in around.iter().zip(&mut arrows) {
            let Ligand::Atom(atom) = ligand else {
                // Quien sepa por dónde sale el hidrógeno puede decirlo.
                if let Some(place) = places.iter().find(|place| place.atom.is_none()) {
                    *arrow = unit(place.at);
                }
                continue;
            };
            *arrow = places
                .iter()
                .find(|place| place.atom == Some(*atom))
                .map(|place| unit(place.at))
                .filter(|arrow| !arrow[0].is_nan())
                .ok_or("el dibujo no dice hacia dónde sale un sustituyente")?;
        }
        // Si nada sale del papel, no es un dibujo que se lea mal, sino uno que no declara nada. Hay que
        // mirarlo antes que dónde cabe el cuarto: con los otros tres a 120° justos no cabe en el plano.
        if arrows.iter().all(|arrow| arrow[0].is_nan() || arrow[2] == 0.0) {
            return Err(NO_WEDGE);
        }
        if arrows.iter().filter(|arrow| arrow[0].is_nan()).count() > 1 {
            // Un hidrógeno y un par libre, como en el azufre de la 1λ⁴,3-tiazina.
            return Err("el dibujo no dice hacia dónde salen dos de los sustituyentes");
        }
        // El hidrógeno implícito, o el par libre, sale por donde no sale ningún otro.
        let mut sum = [0.0; 3];
        for arrow in arrows.iter().filter(|arrow| !arrow[0].is_nan()) {
            (0..3).for_each(|axis| sum[axis] += arrow[axis]);
        }
        if let Some(hole) = arrows.iter_mut().find(|arrow| arrow[0].is_nan()) {
            *hole = unit([-sum[0], -sum[1], -sum[2]]);
            if hole[0].is_nan() {
                return Err("los otros tres sustituyentes no dejan sitio al cuarto");
            }
        }
        // El volumen con signo de los cuatro: comprobado con un centro de configuración
        // conocida, en las pruebas.
        let volume = signed_volume(arrows[0], arrows[1], arrows[2], arrows[3]);
        if volume.abs() < 1e-6 {
            return Err(NO_WEDGE);
        }
        Ok(Centre { ligands: around, counterclockwise: volume > 0.0 })
    }
}

impl Planar {
    /// De qué lado están los dos ligandos que mandan, uno por extremo.
    pub fn side(&self, winners: [Ligand; 2]) -> Side {
        let turned = self.ligands.iter().zip(&winners).filter(|(one, two)| one != two).count() == 1;
        if self.together != turned {
            Side::Z
        } else {
            Side::E
        }
    }

    /// Lo que dice el dibujo. Ver [`side`].
    pub fn read(m: &Molecule, bond: usize, places: &[Place]) -> Result<Planar, &'static str> {
        if let Some(why) = cannot_turn(m, bond) {
            return Err(why);
        }
        let (a, b) = m.ends(bond);
        let at = |atom: usize| {
            let place = places.iter().find(|place| place.atom == Some(atom))?.at;
            (place[0].is_finite() && place[1].is_finite()).then_some([place[0], place[1]])
        };
        let (Some(one), Some(two)) = (at(a), at(b)) else {
            return Err("el dibujo no coloca los dos extremos del enlace");
        };
        let axis = [two[0] - one[0], two[1] - one[1]];
        let length = axis[0].hypot(axis[1]);
        if length < 1e-9 {
            return Err("los dos extremos del enlace están en el mismo sitio");
        }
        let mut chosen = Vec::new();
        for (end, other, origin) in [(a, b, one), (b, a, two)] {
            let around = end_ligands(m, end, other).ok_or("un extremo no tiene dos sustituyentes")?;
            // El seno del ángulo con el eje, con signo: de qué lado cae, sin que cuente
            // la escala del dibujo.
            let lean = |atom: usize| {
                let place = at(atom)?;
                let to = [place[0] - origin[0], place[1] - origin[1]];
                let far = to[0].hypot(to[1]);
                (far > length * 1e-6).then(|| (axis[0] * to[1] - axis[1] * to[0]) / (far * length))
            };
            let mut leans = Vec::new();
            for ligand in around {
                let Ligand::Atom(atom) = ligand else { continue };
                leans.push((ligand, lean(atom).ok_or("el dibujo no dice hacia dónde sale un sustituyente")?));
            }
            let clear: Vec<_> = leans.iter().filter(|(_, lean)| lean.abs() >= 1e-3).collect();
            if let [one, two] = clear[..] {
                if one.1 * two.1 > 0.0 {
                    return Err("los dos sustituyentes de un extremo están dibujados del mismo lado");
                }
            }
            let first =
                clear.first().ok_or("un sustituyente cae sobre el eje del enlace: el dibujo no decide")?;
            chosen.push(**first);
        }
        Ok(Planar { ligands: [chosen[0].0, chosen[1].0], together: chosen[0].1 * chosen[1].1 > 0.0 })
    }
}

/// Hacia dónde sale cada sustituyente de un centro, en un sistema de mano
/// derecha: `x` a la derecha, `y` hacia arriba y `z` hacia quien mira.
///
/// Un dibujo plano da `z = 0`; una cuña llena, `z > 0`; una de trazos,
/// `z < 0`. El hidrógeno implícito se da como `None` en `atom`: su
/// dirección se deduce de las demás.
#[derive(Clone, Copy, Debug)]
pub struct Place {
    pub atom: Option<usize>,
    pub at: [f64; 3],
}

/// R o S en un centro, con el dibujo delante.
///
/// Junta dos cosas que por separado no bastan: el orden de prioridad de los
/// sustituyentes —[`crate::cip`]— y hacia dónde sale cada uno. Si el
/// orden tiene un empate, o si el dibujo no dice de qué lado está nadie, la
/// respuesta es que no se puede decir.
///
/// Sólo un hidrógeno implícito puede faltar en `places`: su sitio es el que dejan
/// los demás. Que falte la dirección de un átomo dibujado —porque está encima del
/// centro, o porque nadie la dio— es que el dibujo está incompleto.
pub fn hand(m: &Molecule, center: usize, places: &[Place]) -> Decision<Hand> {
    let order = crate::cip::rank(m, center);
    let ranked = match &order {
        crate::cip::Order::Ranked(ranked) => ranked,
        crate::cip::Order::Undecided(why) => return Decision::No(why),
    };
    if crate::cip::tie(&order) {
        return Decision::No("dos sustituyentes no se separan: no hay centro que asignar");
    }
    let order: Vec<Ligand> =
        ranked.iter().map(|branch| branch.atom.map_or(Ligand::Hydrogen, Ligand::Atom)).collect();
    match Centre::read(m, center, places) {
        Ok(centre) => centre
            .hand(&order)
            .map_or(Decision::No("un centro tetraédrico tiene cuatro sustituyentes"), Decision::Is),
        Err(why) => Decision::No(why),
    }
}

/// Z o E en un doble enlace, con el dibujo delante.
///
/// Aquí `places` lleva **posiciones** en la hoja —los dos extremos del
/// enlace y lo que cuelga de ellos—, no direcciones: de qué lado cae un
/// sustituyente sólo se sabe respecto de la recta que une los extremos.
///
/// Comprueba por su cuenta que el enlace admite dos formas: no hace falta haber
/// pasado antes por [`sites`].
pub fn side(m: &Molecule, bond: usize, places: &[Place]) -> Decision<Side> {
    if let Some(why) = cannot_turn(m, bond) {
        return Decision::No(why);
    }
    let (a, b) = m.ends(bond);
    let mut winners = Vec::new();
    for (end, other) in [(a, b), (b, a)] {
        let order = crate::cip::rank_without(m, end, Some(other));
        let pair = match &order {
            crate::cip::Order::Ranked(pair) => pair,
            crate::cip::Order::Undecided(why) => return Decision::No(why),
        };
        match &pair[..] {
            [_, _] if crate::cip::tie(&order) => {
                return Decision::No("un extremo lleva dos sustituyentes iguales: no hay Z ni E")
            }
            [winner, ..] => winners.push(winner.atom.map_or(Ligand::Hydrogen, Ligand::Atom)),
            [] => return Decision::No("un extremo no tiene dos sustituyentes"),
        }
    }
    match Planar::read(m, bond, places) {
        Ok(planar) => Decision::Is(planar.side([winners[0], winners[1]])),
        Err(why) => Decision::No(why),
    }
}

// ── Asignar ────────────────────────────────────────────────────────────

/// Con qué certeza se contesta en un sitio.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    /// Hay descriptor, y es éste.
    Determined,
    /// Los ligandos son distintos, pero el dibujo no dice cómo están puestos.
    Undeclared,
    /// Demostrado: hay ligandos iguales por todas las reglas, y no hay dos formas.
    NotStereogenic,
    /// El orden no se pudo decidir.
    Undetermined,
}

impl Status {
    pub fn name(self) -> &'static str {
        match self {
            Status::Determined => "determined",
            Status::Undeclared => "undeclared",
            Status::NotStereogenic => "not-stereogenic",
            Status::Undetermined => "undetermined",
        }
    }
}

/// Los motivos que son no haber dicho nada, y no haberlo dicho mal.
const SILENT: &str = "nadie ha dicho cómo está dispuesto";
/// El dibujo dice expresamente que no se sabe.
pub const UNKNOWN: &str = "una línea ondulada dice que su configuración no se conoce";
pub const AUTOMATIC: &str =
    "el texto no declara su configuración y las coordenadas las ha puesto el programa";
const NO_WEDGE: &str = "el dibujo no dice de qué lado está ninguno: falta una cuña";
/// Los tres enlaces de un centro en «T» y la marca en medio.
pub const NO_SENSE: &str =
    "la cuña está en medio de dos enlaces alineados y no dice nada: ponla en uno de los otros dos";
const CONTRARY: &str = "las cuñas de este átomo se contradicen";
/// El seno de cinco grados. Más cerca de la línea recta que eso, la lectura cambia con el pulso de
/// quien dibuja; es también donde deja de contestar InChI.
const LEVEL: f64 = 0.0872;
const NO_TWIST: &str = "el dibujo no dice hacia dónde gira el eje: falta una cuña en una de sus puntas";

/// [`Status`], con el motivo de no saber: no es lo mismo que falte una cuña que haber agotado el
/// trabajo permitido.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Determined,
    /// Los ligandos son distintos y nadie ha declarado cómo están.
    Undeclared,
    /// El dibujo dice algo, pero se contradice o le falta un sitio.
    PoorGeometry,
    NotStereogenic,
    /// Depende de otra unidad que está sin declarar.
    Incomplete,
    /// Este motor, o la norma, no llega.
    Unsupported,
    /// Se acabó el trabajo permitido. Es un límite del programa, no de la molécula.
    OutOfBudget,
}

impl Verdict {
    pub fn name(self) -> &'static str {
        match self {
            Verdict::Determined => "determined",
            Verdict::Undeclared => "undeclared",
            Verdict::PoorGeometry => "insufficient-geometry",
            Verdict::NotStereogenic => "not-stereogenic",
            Verdict::Incomplete => "incomplete",
            Verdict::Unsupported => "unsupported",
            Verdict::OutOfBudget => "budget-exhausted",
        }
    }
}

/// Lo que se contesta de un sitio.
#[derive(Clone, Debug, PartialEq)]
pub struct Assignment {
    pub site: Site,
    pub status: Status,
    /// En un centro.
    pub hand: Option<Hand>,
    /// En un doble enlace, o en un número impar de ellos seguidos.
    pub side: Option<Side>,
    /// En un eje.
    pub turn: Option<Turn>,
    /// Por qué no hay descriptor.
    pub why: Option<&'static str>,
    /// El átomo de la unidad de la que depende, si es eso lo que falta.
    pub depends_on: Option<usize>,
    /// Cómo se ordenaron los ligandos: los del centro, o los de cada extremo.
    pub judged: Vec<crate::cip::Judged>,
}

impl Assignment {
    /// La respuesta, con su motivo.
    pub fn verdict(&self) -> Verdict {
        match (self.status, self.why) {
            (Status::Determined, _) => Verdict::Determined,
            (Status::NotStereogenic, _) => Verdict::NotStereogenic,
            (Status::Undeclared, Some(SILENT | NO_WEDGE | NO_TWIST | UNKNOWN | AUTOMATIC)) => {
                Verdict::Undeclared
            }
            (Status::Undeclared, _) => Verdict::PoorGeometry,
            (Status::Undetermined, Some(crate::cip::TOO_BIG | crate::cip::TOO_MUCH)) => Verdict::OutOfBudget,
            (Status::Undetermined, Some(crate::cip::NOT_DECLARED)) => Verdict::Incomplete,
            (Status::Undetermined, _) => Verdict::Unsupported,
        }
    }

    /// El descriptor, escrito.
    pub fn letter(&self) -> Option<&'static str> {
        self.hand.map(Hand::letter).or(self.side.map(Side::letter)).or(self.turn.map(Turn::letter))
    }
}

/// Cuántos descriptores auxiliares se cuentan de una molécula entera, como mucho.
const TOLD: usize = 10_000;

/// El descriptor de cada sitio de la molécula, con todas las reglas, dada la geometría de
/// **todas** las unidades: unas dependen de otras. `marks` es cuántos descriptores auxiliares
/// se quieren por evaluación en [`Assignment::judged`]; no cambia las respuestas.
pub fn assign(m: &Molecule, layout: &Layout, marks: usize) -> Vec<Assignment> {
    assign_telling(m, layout, marks, TOLD)
}

/// Cuántas veces se asigna todo, como mucho, para saber si un sitio depende de lo que falta.
const SETTLING: usize = 32;

/// Qué se sabe de un sitio dibujado que depende de otro sin declarar.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Settled {
    /// El descriptor es éste, esté como esté lo que falta.
    Always(&'static str),
    /// Ponerlo del revés deja el mismo conjunto de moléculas: el dibujo no dice nada, como una sola cuña
    /// en el 4-metilciclohexanol.
    Nothing,
    /// Dice algo, pero ningún descriptor lo cuenta sin saber lo que falta.
    Partly,
    /// No se ha podido probar.
    Unknown,
}

/// Prueba un sitio dibujado con las unidades sin declarar de las que depende puestas de todas las
/// maneras. No supone ninguna.
pub fn settled(m: &Molecule, layout: &Layout, one: &Assignment) -> Settled {
    let site = &one.site;
    let mut left = SETTLING;
    let mut told = Vec::new();
    if settle(m, layout, site, one.depends_on, &mut left, &mut told).is_none() {
        return Settled::Unknown;
    }
    if let Some((Some(letter), _)) = told.first().filter(|first| told.iter().all(|other| other.0 == first.0))
    {
        return Settled::Always(letter);
    }
    let mut turned = layout.clone();
    match (site.bond, &mut turned.centres[site.atom]) {
        (Some(bond), _) => {
            let Ok(planar) = &mut turned.bonds[bond] else { return Settled::Unknown };
            planar.together = !planar.together;
        }
        (None, Ok(centre)) if site.chain.is_none() => centre.counterclockwise = !centre.counterclockwise,
        _ => return Settled::Unknown,
    }
    let mut other = Vec::new();
    if settle(m, &turned, site, one.depends_on, &mut left, &mut other).is_none() {
        return Settled::Unknown;
    }
    let all = |told: Vec<(Option<&'static str>, Whole)>| {
        told.into_iter().map(|(_, whole)| whole).collect::<std::collections::BTreeSet<_>>()
    };
    if all(told) == all(other) {
        Settled::Nothing
    } else {
        Settled::Partly
    }
}

/// La configuración de la molécula entera, igual para los átomos que son el mismo: clase y descriptor.
type Whole = Vec<(usize, &'static str)>;

fn settle(
    m: &Molecule,
    layout: &Layout,
    site: &Site,
    missing: Option<usize>,
    left: &mut usize,
    told: &mut Vec<(Option<&'static str>, Whole)>,
) -> Option<()> {
    let missing = missing?;
    for turned in [false, true] {
        *left = left.checked_sub(1)?;
        let mut layout = layout.clone();
        let double = sites(m).into_iter().filter_map(|site| site.bond).find(|bond| {
            let (a, b) = m.ends(*bond);
            (a == missing || b == missing) && layout.bonds[*bond].is_err()
        });
        if let Some(bond) = double {
            let (a, b) = m.ends(bond);
            let beside = |end, inner| end_ligands(m, end, inner).and_then(|all| all.into_iter().next());
            layout.bonds[bond] = Ok(Planar { ligands: [beside(a, b)?, beside(b, a)?], together: turned });
        } else if layout.centres[missing].is_err() {
            layout.centres[missing] = Ok(Centre { ligands: ligands(m, missing)?, counterclockwise: turned });
        } else {
            return None;
        }
        let all = assign(m, &layout, 0);
        let found = all.iter().find(|found| found.site == *site)?;
        match found.verdict() {
            Verdict::Determined | Verdict::NotStereogenic => {
                let classes = crate::symmetry::classes(m);
                let mut whole: Whole = all
                    .iter()
                    .filter_map(|one| Some((classes.of_atom[one.site.atom], one.letter()?)))
                    .collect();
                whole.sort_unstable();
                told.push((found.letter(), whole));
            }
            _ => settle(m, &layout, site, found.depends_on, left, told)?,
        }
    }
    Some(())
}

fn assign_telling(m: &Molecule, layout: &Layout, marks: usize, told: usize) -> Vec<Assignment> {
    let sites = sites(m);
    // Lo que hay que ordenar: un centro, o cada extremo de un doble enlace por su lado.
    let asked: Vec<(usize, Option<usize>)> = sites
        .iter()
        .flat_map(|site| match site.ends(m, layout)[..] {
            [(a, near), (b, far)] => vec![(a, Some(near)), (b, Some(far))],
            _ => vec![(site.atom, None)],
        })
        .collect();
    // Un doble enlace son dos evaluaciones, y cada una cuenta las suyas.
    let marks = marks.min(told / asked.len().max(1));
    let mut answers = judge_all(m, layout, &asked, marks).into_iter();
    let one = |site: Site| {
        let judged: Vec<_> = answers.by_ref().take(if site.is_centre() { 1 } else { 2 }).collect();
        let mut out = Assignment {
            site,
            status: Status::Undetermined,
            hand: None,
            side: None,
            turn: None,
            why: None,
            depends_on: None,
            judged,
        };
        let mut swaps = false;
        // Un extremo sin dos formas basta para que no las haya, sepa lo que se sepa del otro.
        if out.judged.iter().any(|end| end.outcome == Outcome::Tied) {
            out.status = Status::NotStereogenic;
            out.why = Some("dos sustituyentes son iguales por todas las reglas: no hay dos formas");
            return out;
        }
        for end in &out.judged {
            match end.outcome {
                Outcome::Distinct { swaps: more } => swaps ^= more,
                Outcome::Tied => {}
                Outcome::Undecided { why, depends_on } => {
                    (out.why, out.depends_on) = (Some(why), depends_on);
                    return out;
                }
            }
        }
        let first = |end: usize| out.judged[end].order.first().copied().unwrap_or(Ligand::Hydrogen);
        let sided = |planar: Planar| match (planar.side([first(0), first(1)]), swaps) {
            (Side::Z, true) => Side::SeqCis,
            (Side::E, true) => Side::SeqTrans,
            (side, _) => side,
        };
        if let Some(chain) = out.site.chain.map(|chain| &layout.chains[chain]) {
            (out.status, out.why) = match chain.seen.map(sided) {
                Err(why) => (Status::Undeclared, Some(why)),
                Ok(side) => {
                    // Con las puntas giradas, «del mismo lado» es girar como el reloj: P.
                    if chain.twisted() {
                        out.turn = Some(match side {
                            Side::Z => Turn::P,
                            Side::E => Turn::M,
                            Side::SeqCis => Turn::LittleP,
                            Side::SeqTrans => Turn::LittleM,
                        });
                    } else {
                        out.side = Some(side);
                    }
                    (Status::Determined, None)
                }
            };
            return out;
        }
        let found = match out.site.bond {
            None => layout.centres[out.site.atom].and_then(|centre| {
                centre
                    .hand(&out.judged[0].order)
                    .map(|hand| {
                        out.hand = Some(match (hand, swaps) {
                            (Hand::R, true) => Hand::LittleR,
                            (Hand::S, true) => Hand::LittleS,
                            (hand, _) => hand,
                        })
                    })
                    .ok_or("un centro tetraédrico tiene cuatro sustituyentes")
            }),
            Some(bond) => layout.bonds[bond].map(|planar| out.side = Some(sided(planar))),
        };
        (out.status, out.why) = match found {
            Ok(()) => (Status::Determined, None),
            Err(why) => (Status::Undeclared, Some(why)),
        };
        out
    };
    sites.into_iter().map(one).collect()
}

/// Ordena los ligandos de todas esas evaluaciones con el presupuesto de **una** consulta.
fn judge_all(
    m: &Molecule,
    layout: &Layout,
    asked: &[(usize, Option<usize>)],
    marks: usize,
) -> Vec<crate::cip::Judged> {
    use crate::cip::auxiliary::{fair, WORK, WORK_IN_ALL};
    let mut answers = vec![None; asked.len()];
    fair(asked.len(), WORK_IN_ALL, WORK, |index, limit| {
        let (center, skip) = asked[index];
        let (judged, done) = crate::cip::judge_within(m, layout, center, skip, marks, limit);
        let spent = judged.work;
        answers[index] = Some(judged);
        (spent, done)
    });
    answers.into_iter().flatten().collect()
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let length = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !length.is_finite() || length < 1e-9 {
        return [f64::NAN; 3];
    }
    [v[0] / length, v[1] / length, v[2] / length]
}

/// `(a − d) · [(b − d) × (c − d)]`.
fn signed_volume(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let sub = |p: [f64; 3], q: [f64; 3]| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let (u, v, w) = (sub(a, d), sub(b, d), sub(c, d));
    let cross = [v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0]];
    u[0] * cross[0] + u[1] * cross[1] + u[2] * cross[2]
}

#[cfg(test)]
mod descriptors {
    use super::*;
    use crate::examples::drawn;

    fn place(atom: Option<usize>, x: f64, y: f64, z: f64) -> Place {
        Place { atom, at: [x, y, z] }
    }

    /// El (R)-bromoclorofluorometano del libro: con el hidrógeno hacia
    /// atrás, Br → Cl → F va en el sentido de las agujas del reloj.
    #[test]
    fn a_known_centre_comes_out_as_the_book_says() {
        let m = drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("F", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let root3 = 3.0_f64.sqrt() / 2.0;
        // Br arriba, Cl abajo a la derecha, F abajo a la izquierda: en el
        // sentido de las agujas. El hidrógeno, hacia dentro del papel.
        let clockwise = [
            place(Some(1), 0.0, 1.0, 0.0),
            place(Some(2), root3, -0.5, 0.0),
            place(Some(3), -root3, -0.5, 0.0),
            place(None, 0.0, 0.0, -1.0),
        ];
        assert_eq!(hand(&m, 0, &clockwise), Decision::Is(Hand::R));

        // El mismo dibujo con el hidrógeno hacia fuera: lo que se ve es el
        // enantiómero.
        let mut toward = clockwise;
        toward[3] = place(None, 0.0, 0.0, 1.0);
        assert_eq!(hand(&m, 0, &toward), Decision::Is(Hand::S));

        // Y cambiando dos sustituyentes de sitio, también.
        let swapped = [
            place(Some(1), root3, -0.5, 0.0),
            place(Some(2), 0.0, 1.0, 0.0),
            place(Some(3), -root3, -0.5, 0.0),
            place(None, 0.0, 0.0, -1.0),
        ];
        assert_eq!(hand(&m, 0, &swapped), Decision::Is(Hand::S));
    }

    /// Sin cuña no hay configuración, y eso se dice en vez de inventarla.
    #[test]
    fn a_flat_drawing_declares_nothing() {
        let m = drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("F", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let root3 = 3.0_f64.sqrt() / 2.0;
        let flat = [
            place(Some(1), 0.0, 1.0, 0.0),
            place(Some(2), root3, -0.5, 0.0),
            place(Some(3), -root3, -0.5, 0.0),
            place(None, 0.0, -1.0, 0.0),
        ];
        assert!(matches!(hand(&m, 0, &flat), Decision::No(_)), "un dibujo plano no declara nada");
    }

    /// Dos sustituyentes iguales: no hay centro, y la respuesta lo dice.
    #[test]
    fn two_equal_substituents_are_not_a_centre() {
        let m =
            drawn(&[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 1), (1, 3, 1), (1, 4, 1)]);
        let places = [
            place(Some(1), 0.0, 1.0, 0.0),
            place(Some(2), 0.87, -0.5, 0.0),
            place(Some(3), -0.87, -0.5, 0.0),
            place(None, 0.0, 0.0, -1.0),
        ];
        assert!(matches!(hand(&m, 0, &places), Decision::No(_)));
    }

    /// El cis-2-buteno es Z y el trans es E, y lo decide dónde están
    /// dibujados los metilos.
    #[test]
    fn the_two_butenes_come_out_as_they_are_drawn() {
        // C1=C2 con un metilo en cada extremo.
        let m =
            drawn(&[("C", 1, 0), ("C", 1, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 2), (1, 3, 1), (2, 4, 1)]);
        let cis = [
            place(Some(0), 0.0, 0.0, 0.0),
            place(Some(1), 1.0, 0.0, 0.0),
            place(Some(2), -0.5, 0.87, 0.0),
            place(Some(3), 1.5, 0.87, 0.0),
        ];
        assert_eq!(side(&m, 0, &cis), Decision::Is(Side::Z), "los dos metilos del mismo lado");
        let mut trans = cis;
        trans[3] = place(Some(3), 1.5, -0.87, 0.0);
        assert_eq!(side(&m, 0, &trans), Decision::Is(Side::E));
    }

    /// Un extremo con dos sustituyentes iguales no tiene Z ni E.
    #[test]
    fn isobutylene_has_no_side() {
        let m =
            drawn(&[("C", 0, 0), ("C", 2, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 2), (1, 3, 1), (1, 4, 1)]);
        let places = [
            place(Some(0), 0.0, 0.0, 0.0),
            place(Some(1), 1.0, 0.0, 0.0),
            place(Some(2), -0.5, 0.87, 0.0),
            place(Some(3), -0.5, -0.87, 0.0),
        ];
        assert!(matches!(side(&m, 0, &places), Decision::No(_)));
    }

    /// ST-02: un sustituyente dibujado sin dirección no es un hidrógeno implícito.
    #[test]
    fn a_drawn_substituent_without_a_direction_leaves_the_centre_open() {
        let m = drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("F", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let good = [
            place(Some(1), 0.0, 1.0, 0.0),
            place(Some(2), 0.87, -0.5, 0.0),
            place(Some(3), -0.87, -0.5, 1.0),
            place(None, f64::NAN, f64::NAN, f64::NAN),
        ];
        let Decision::Is(right) = hand(&m, 0, &good) else { panic!("el H implícito sí se deduce") };
        let mut mirror = good;
        mirror[2].at[2] = -1.0;
        let Decision::Is(left) = hand(&m, 0, &mirror) else { panic!("la cuña de trazos también") };
        assert_ne!(right, left, "dos geometrías opuestas, dos letras");
        for spoiled in 0..3 {
            for at in [[0.0; 3], [f64::NAN; 3], [f64::INFINITY, 0.0, 0.0]] {
                let mut bad = good;
                bad[spoiled].at = at;
                assert!(matches!(hand(&m, 0, &bad), Decision::No(_)), "{spoiled} {at:?}");
            }
            let mut absent = good.to_vec();
            absent.remove(spoiled);
            assert!(matches!(hand(&m, 0, &absent), Decision::No(_)), "falta el {spoiled}");
        }
        // Con el hidrógeno dibujado da lo mismo, y también tiene que tener su sitio.
        let full = crate::testing::with_drawn_hydrogens(&m, || true).m;
        let mut places = good.to_vec();
        places[3] = place(Some(4), 0.0, 0.0, -1.0);
        assert_eq!(hand(&full, 0, &places), Decision::Is(right));
        places[3].at = [0.0; 3];
        assert!(matches!(hand(&full, 0, &places), Decision::No(_)));
    }

    /// ST-03: `side` no se fía de que quien pregunta haya mirado antes si hay dos formas.
    #[test]
    fn a_small_ring_has_no_side_even_when_asked_directly() {
        let ring = |size: usize| {
            let mut atoms = vec![("C", 1, 0), ("C", 1, 0)];
            atoms.resize(size, ("C", 2, 0));
            let mut bonds = vec![(1, 2, 2)];
            bonds.extend((2..=size as i64).map(|i| (i, i % size as i64 + 1, 1)));
            let full = crate::testing::with_drawn_hydrogens(&drawn(&atoms, &bonds), || true).m;
            // Un polígono regular, con cada hidrógeno hacia fuera.
            let corner = |i: usize, r: f64| {
                let turn = std::f64::consts::TAU * i as f64 / size as f64;
                [r * turn.cos(), r * turn.sin(), 0.0]
            };
            let places: Vec<Place> = (0..full.atom_count())
                .map(|i| {
                    let at = if i < size { corner(i, 3.0) } else { corner(full.neighbors(i)[0].atom, 4.0) };
                    Place { atom: Some(i), at }
                })
                .collect();
            side(&full, 0, &places)
        };
        for size in 3..8 {
            assert!(matches!(ring(size), Decision::No(_)), "{size}");
        }
        assert_eq!(ring(8), Decision::Is(Side::Z), "un cis-cicloocteno");
    }

    #[test]
    fn a_crooked_double_bond_is_not_read() {
        let m =
            drawn(&[("C", 1, 0), ("C", 1, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 2), (1, 3, 1), (2, 4, 1)]);
        let good = [
            place(Some(0), 0.0, 0.0, 0.0),
            place(Some(1), 1.0, 0.0, 0.0),
            place(Some(2), -0.5, 0.87, 0.0),
            place(Some(3), 1.5, 0.87, 0.0),
        ];
        for (index, at) in
            [(1, [0.0; 3]), (2, [0.0; 3]), (2, [-1.0, 0.0, 0.0]), (3, [f64::NAN; 3]), (0, [f64::NAN; 3])]
        {
            let mut bad = good;
            bad[index].at = at;
            assert!(matches!(side(&m, 0, &bad), Decision::No(_)), "{index} {at:?}");
        }
        // La escala del dibujo no cuenta.
        let tiny = good.map(|p| Place { at: p.at.map(|x| x * 1e-4), ..p });
        assert_eq!(side(&m, 0, &tiny), Decision::Is(Side::Z));
    }

    /// ST-01: el centro del que cuelgan dos dobles enlaces iguales se señala, y no se
    /// le pone letra.
    #[test]
    fn a_centre_that_hangs_on_the_shape_of_its_branches_is_pointed_out() {
        let kinds = |m: &Molecule| {
            let count = |kind: Kind| sites(m).iter().filter(|site| site.kind == kind).count();
            [count(Kind::Tetrahedral), count(Kind::DoubleBond), count(Kind::Dependent)]
        };
        // CH₃–CH=CH–CH(OH)–CH=CH–CH₃
        let diene = drawn(
            &[
                ("C", 3, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 3, 0),
            ],
            &[(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 1), (4, 6, 1), (6, 7, 2), (7, 8, 1)],
        );
        assert_eq!(kinds(&diene), [0, 2, 1]);
        assert!(crate::cip::tie(&crate::cip::rank(&diene, 3)), "las reglas 1 y 2 empatan");
        // Un anillo con metilos en 1 y 4: cis y trans, y los dos se sostienen.
        let ring = |at: &[i64]| {
            let mut atoms = vec![("C", 2, 0); 6];
            let mut bonds: Vec<_> = (1..=6).map(|i| (i, i % 6 + 1, 1)).collect();
            for place in at {
                atoms[*place as usize - 1].1 -= 1;
                atoms.push(("C", 3, 0));
                bonds.push((*place, atoms.len() as i64, 1));
            }
            drawn(&atoms, &bonds)
        };
        assert_eq!(kinds(&ring(&[1, 4])), [0, 0, 2]);
        assert_eq!(kinds(&ring(&[1])), [0, 0, 0], "el metilciclohexano no tiene ninguno");
        assert_eq!(kinds(&ring(&[1, 4, 4])), [0, 0, 0], "ni el 1,4,4-trimetilado");
        // Y un isopropilo corriente tampoco.
        let propanol =
            drawn(&[("C", 3, 0), ("C", 1, 0), ("C", 3, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(kinds(&propanol), [0, 0, 0]);
    }

    /// Un hidrógeno dibujado de un CH₂ no es un cuarto sustituyente distinto.
    #[test]
    fn half_drawn_hydrogens_do_not_make_a_centre() {
        let m = drawn(
            &[("C", 1, 0), ("H", 0, 0), ("Cl", 0, 0), ("Br", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert!(sites(&m).is_empty());
    }
}
