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
//! [`Kind::Dependent`]: si hay dos formas depende de lo que se declare en las ramas, y su
//! descriptor pide las reglas 3 a 5, que este motor no tiene. Se señalan; no se resuelven.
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
    /// Un átomo tetraédrico con dos sustituyentes iguales en la constitución que
    /// pueden diferir en la configuración: serlo o no depende de ella.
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
    let mut unit = vec![false; m.atom_count()];
    for (atom, marked) in unit.iter_mut().enumerate() {
        if let Some(site) = tetrahedral(m, &classes, atom) {
            *marked = true;
            found.push(site);
        }
    }
    for bond in 0..m.bond_count() {
        if let Some(site) = double_bond(m, &classes, bond) {
            let (a, b) = m.ends(bond);
            unit[a] = true;
            unit[b] = true;
            found.push(site);
        }
    }
    found.extend(dependent(m, &classes, unit));
    found
}

/// Las clases de los sustituyentes de un átomo, con los hidrógenos dentro. Un
/// hidrógeno dibujado es uno más.
fn substituents(m: &Molecule, classes: &Classes, atom: usize) -> Vec<usize> {
    let class = |other: usize| if m.is_drawn_hydrogen(other) { HYDROGEN } else { classes.of_atom[other] };
    let mut around: Vec<usize> = m.neighbors(atom).iter().map(|neighbor| class(neighbor.atom)).collect();
    around.extend(std::iter::repeat_n(HYDROGEN, m.atoms()[atom].hydrogens.max(0) as usize));
    around
}

/// Cuatro enlaces σ y ningún π: tetraédrico. Con pares libres cuenta el número
/// estérico, que para un nitrógeno de amina es cuatro y por eso no entra: su
/// inversión es rápida y no hay dos formas separables.
fn four_ligands(m: &Molecule, classes: &Classes, atom: usize) -> Option<Vec<usize>> {
    if m.atom(atom).is_pseudo() || m.degree(atom) < 3 {
        return None;
    }
    let shell = crate::chemistry::shell(m, atom);
    (shell.pi == 0 && shell.sigma == 4).then(|| substituents(m, classes, atom))
}

fn how_many_kinds(around: &[usize]) -> usize {
    let mut distinct = around.to_vec();
    distinct.sort_unstable();
    distinct.dedup();
    distinct.len()
}

fn tetrahedral(m: &Molecule, classes: &Classes, atom: usize) -> Option<Site> {
    let around = four_ligands(m, classes, atom)?;
    (how_many_kinds(&around) == 4).then_some(Site {
        kind: Kind::Tetrahedral,
        atom,
        bond: None,
        why: "cuatro sustituyentes constitucionalmente distintos",
    })
}

/// Los centros que sólo pueden serlo por la configuración de sus ramas. `unit` dice qué
/// átomos llevan ya un sitio.
fn dependent(m: &Molecule, classes: &Classes, unit: Vec<bool>) -> Vec<Site> {
    // Candidatos: exactamente dos sustituyentes iguales, y que no sean hidrógenos.
    let mut open: Vec<(usize, [usize; 2])> = Vec::new();
    for atom in 0..m.atom_count() {
        let Some(around) = four_ligands(m, classes, atom) else { continue };
        if how_many_kinds(&around) != 3 {
            continue;
        }
        let near = m.neighbors(atom);
        let pair = (0..near.len()).find_map(|i| {
            let twin = (i + 1..near.len()).find(|j| around[i] == around[*j] && around[i] != HYDROGEN)?;
            Some([near[i].atom, near[twin].atom])
        });
        open.extend(pair.map(|pair| (atom, pair)));
    }
    // Cada una de las dos ramas tiene que llevar algo con configuración: un sitio, u
    // otro candidato que siga en pie —los dos carbonos de un 1,4-dimetilciclohexano
    // se sostienen el uno al otro—. Se quitan hasta que no cae ninguno.
    loop {
        let mut live = unit.clone();
        open.iter().for_each(|(atom, _)| live[*atom] = true);
        let before = open.len();
        open.retain(|(center, pair)| {
            pair.iter().all(|start| {
                let mut seen = vec![false; m.atom_count()];
                seen[*center] = true;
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
    open.into_iter()
        .map(|(atom, _)| Site {
            kind: Kind::Dependent,
            atom,
            bond: None,
            why: "dos sustituyentes iguales en la constitución que pueden diferir en la configuración",
        })
        .collect()
}

/// Por qué un doble enlace no admite dos formas, si no las admite.
fn cannot_turn(m: &Molecule, bond: usize) -> Option<&'static str> {
    if m.order(bond) != 2 {
        return Some("no es un doble enlace");
    }
    if m.bond(bond).aromatic {
        return Some("es un enlace aromático");
    }
    // En un anillo pequeño el doble enlace no puede ser trans: no hay dos formas. Ocho es
    // el tamaño a partir del cual sí las hay.
    let small = m.rings().rings.iter().any(|ring| ring.size() < 8 && ring.bonds.contains(&bond));
    small.then_some("en un anillo de menos de ocho átomos no hay dos formas")
}

fn double_bond(m: &Molecule, classes: &Classes, bond: usize) -> Option<Site> {
    if cannot_turn(m, bond).is_some() {
        return None;
    }
    let (a, b) = m.ends(bond);
    for (end, other) in [(a, b), (b, a)] {
        let mut around = substituents(m, classes, end);
        let at = m.neighbors(end).iter().position(|neighbor| neighbor.atom == other)?;
        around.remove(at);
        // Un extremo con un solo sustituyente no distingue, y con dos iguales
        // tampoco.
        if around.len() != 2 || around[0] == around[1] {
            return None;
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
    if ranked.len() != 4 {
        return Decision::No("un centro tetraédrico tiene cuatro sustituyentes");
    }
    // Las cuatro direcciones, en el orden de prioridad.
    let mut arrows: Vec<[f64; 3]> = Vec::new();
    for branch in ranked {
        let found = places.iter().find(|place| place.atom == branch.atom).map(|place| unit(place.at));
        match found {
            Some(arrow) if !arrow[0].is_nan() => arrows.push(arrow),
            // El hidrógeno implícito sale por donde no sale ningún otro.
            _ if branch.atom.is_none() => arrows.push([f64::NAN; 3]),
            _ => return Decision::No("el dibujo no dice hacia dónde sale un sustituyente"),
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
///
/// Comprueba por su cuenta que el enlace admite dos formas: no hace falta haber
/// pasado antes por [`sites`].
pub fn side(m: &Molecule, bond: usize, places: &[Place]) -> Decision<Side> {
    if let Some(why) = cannot_turn(m, bond) {
        return Decision::No(why);
    }
    let (a, b) = m.ends(bond);
    let at = |atom: Option<usize>| {
        let place = places.iter().find(|place| place.atom == atom && atom.is_some())?.at;
        (place[0].is_finite() && place[1].is_finite()).then_some([place[0], place[1]])
    };
    let (Some(one), Some(two)) = (at(Some(a)), at(Some(b))) else {
        return Decision::No("el dibujo no coloca los dos extremos del enlace");
    };
    let axis = [two[0] - one[0], two[1] - one[1]];
    let length = axis[0].hypot(axis[1]);
    if length < 1e-9 {
        return Decision::No("los dos extremos del enlace están en el mismo sitio");
    }
    let mut sides = Vec::new();
    for (end, other, origin) in [(a, b, one), (b, a, two)] {
        let order = crate::cip::rank_without(m, end, Some(other));
        let pair = match &order {
            crate::cip::Order::Ranked(pair) => pair,
            crate::cip::Order::Undecided(why) => return Decision::No(why),
        };
        let [winner, loser] = &pair[..] else {
            return Decision::No("un extremo no tiene dos sustituyentes");
        };
        if crate::cip::compare_branches(winner, loser) == std::cmp::Ordering::Equal {
            return Decision::No("un extremo lleva dos sustituyentes iguales: no hay Z ni E");
        }
        // El seno del ángulo con el eje, con signo: de qué lado cae, sin que cuente
        // la escala del dibujo.
        let lean = |atom: Option<usize>| {
            let place = at(atom)?;
            let to = [place[0] - origin[0], place[1] - origin[1]];
            let far = to[0].hypot(to[1]);
            (far > length * 1e-6).then(|| (axis[0] * to[1] - axis[1] * to[0]) / (far * length))
        };
        let Some(which) = lean(winner.atom) else {
            return Decision::No("el dibujo no dice hacia dónde sale un sustituyente");
        };
        if which.abs() < 1e-3 {
            return Decision::No("un sustituyente cae sobre el eje del enlace: el dibujo no decide");
        }
        if lean(loser.atom).is_some_and(|back| back.abs() >= 1e-3 && back * which > 0.0) {
            return Decision::No("los dos sustituyentes de un extremo están dibujados del mismo lado");
        }
        sides.push(which);
    }
    Decision::Is(if sides[0] * sides[1] > 0.0 { Side::Z } else { Side::E })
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
