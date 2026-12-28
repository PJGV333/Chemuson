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

// ───────────────────────────────────────────────────────────────────────
// Descriptores: qué forma es la dibujada
// ───────────────────────────────────────────────────────────────────────

/// Los dos sentidos de un centro tetraédrico.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hand {
    R,
    S,
}

impl Hand {
    pub fn letter(self) -> &'static str {
        match self {
            Hand::R => "R",
            Hand::S => "S",
        }
    }
}

/// Los dos sentidos de un doble enlace.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Z,
    E,
}

impl Side {
    pub fn letter(self) -> &'static str {
        match self {
            Side::Z => "Z",
            Side::E => "E",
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
pub fn hand(m: &Molecule, center: usize, places: &[Place]) -> Decision<Hand> {
    let order = crate::cip::rank(m, center);
    let crate::cip::Order::Ranked(ranked) = &order else {
        return Decision::No("no se pudieron ordenar los sustituyentes");
    };
    if crate::cip::tie(&order) {
        return Decision::No("dos sustituyentes no se separan: no hay centro que asignar");
    }
    if ranked.len() != 4 {
        return Decision::No("un centro tetraédrico tiene cuatro sustituyentes");
    }
    // Las cuatro direcciones, en el orden de prioridad.
    let mut arrows: Vec<[f64; 3]> = Vec::new();
    for branch in ranked {
        let found = places.iter().find(|place| place.atom == branch.atom);
        match found {
            Some(place) => arrows.push(unit(place.at)),
            // El sustituyente sin dirección —el hidrógeno implícito— sale
            // por donde no sale ningún otro.
            None => arrows.push([f64::NAN; 3]),
        }
    }
    let missing = arrows.iter().filter(|arrow| arrow[0].is_nan()).count();
    if missing > 1 {
        return Decision::No("el dibujo no dice hacia dónde salen dos de los sustituyentes");
    }
    if missing == 1 {
        let mut sum = [0.0; 3];
        for arrow in arrows.iter().filter(|arrow| !arrow[0].is_nan()) {
            for axis in 0..3 {
                sum[axis] += arrow[axis];
            }
        }
        let opposite = unit([-sum[0], -sum[1], -sum[2]]);
        if opposite[0].is_nan() {
            return Decision::No("los otros tres sustituyentes no dejan sitio al cuarto");
        }
        if let Some(hole) = arrows.iter_mut().find(|arrow| arrow[0].is_nan()) {
            *hole = opposite;
        }
    }
    // El volumen con signo de los cuatro. Negativo es R: comprobado con un
    // centro de configuración conocida, en la prueba de aquí abajo.
    let volume = signed_volume(arrows[0], arrows[1], arrows[2], arrows[3]);
    if volume.abs() < 1e-6 {
        return Decision::No("el dibujo no dice de qué lado está ninguno: falta una cuña");
    }
    Decision::Is(if volume < 0.0 { Hand::R } else { Hand::S })
}

/// Z o E en un doble enlace, con el dibujo delante.
///
/// Aquí `places` lleva **posiciones** en la hoja —los dos extremos del
/// enlace y lo que cuelga de ellos—, no direcciones: de qué lado cae un
/// sustituyente sólo se sabe respecto de la recta que une los extremos.
pub fn side(m: &Molecule, bond: usize, places: &[Place]) -> Decision<Side> {
    let (a, b) = m.ends(bond);
    if m.bond(bond).order != 2 {
        return Decision::No("no es un doble enlace");
    }
    let mut winners = Vec::new();
    for (end, other) in [(a, b), (b, a)] {
        let order = crate::cip::rank(m, end);
        let crate::cip::Order::Ranked(ranked) = &order else {
            return Decision::No("no se pudieron ordenar los sustituyentes");
        };
        // El del otro extremo no cuenta: lo que se compara son los dos que
        // cuelgan de este lado.
        let mut side: Vec<_> = ranked.iter().filter(|branch| branch.atom != Some(other)).collect();
        if side.len() != 2 {
            return Decision::No("un extremo no tiene dos sustituyentes");
        }
        if crate::cip::compare_branches(side[0], side[1]) == std::cmp::Ordering::Equal {
            return Decision::No("un extremo lleva dos sustituyentes iguales: no hay Z ni E");
        }
        let winner = side.remove(0);
        let Some(place) = places.iter().find(|place| place.atom == winner.atom) else {
            return Decision::No("el dibujo no dice hacia dónde sale un sustituyente");
        };
        winners.push((end, place.at));
    }
    // De qué lado de la recta que une los dos extremos cae cada ganador.
    let Some((origin, axis)) = ends_axis(places, a, b) else {
        return Decision::No("el dibujo no coloca los dos extremos del enlace");
    };
    let sides: Vec<f64> = winners
        .iter()
        .map(|(_, at)| {
            let to = [at[0] - origin[0], at[1] - origin[1]];
            axis[0] * to[1] - axis[1] * to[0]
        })
        .collect();
    if sides.iter().any(|value| value.abs() < 1e-6) {
        return Decision::No("un sustituyente cae sobre el eje del enlace: el dibujo no decide");
    }
    Decision::Is(if sides[0] * sides[1] > 0.0 { Side::Z } else { Side::E })
}

/// Dónde empieza el doble enlace y hacia dónde va, de las posiciones
/// dadas. En este caso `Place::at` son posiciones en la hoja, no
/// direcciones: para decir de qué lado cae alguien hace falta la recta.
fn ends_axis(places: &[Place], a: usize, b: usize) -> Option<([f64; 2], [f64; 2])> {
    let one = places.iter().find(|place| place.atom == Some(a))?.at;
    let two = places.iter().find(|place| place.atom == Some(b))?.at;
    let axis = [two[0] - one[0], two[1] - one[1]];
    (axis[0].hypot(axis[1]) > 1e-9).then_some(([one[0], one[1]], axis))
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let length = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if length < 1e-9 {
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
}
