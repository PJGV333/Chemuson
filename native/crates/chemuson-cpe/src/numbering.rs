//! Numeración química: por dónde empieza a contar un progenitor y hacia dónde.
//!
//! Numerar no es recorrer. El recorrido lo da la conectividad; la numeración
//! la decide la química, y la decide por criterios en orden: los
//! localizadores bajos van primero a unas cosas y luego a otras, y en cuanto
//! un criterio separa, se acabó.
//!
//! El orden es el de **P-14.4**, leído palabra por palabra: «When several
//! structural features appear in cyclic and acyclic compounds, low locants are
//! assigned to them in the following decreasing order of seniority». De esa
//! lista, aquí están los criterios que el motor puede aplicar hoy, en su
//! orden: (c) los sufijos, (e)(ii) los enlaces múltiples y luego los dobles,
//! (f) los prefijos todos juntos, y (i) los átomos marcados isotópicamente.
//!
//! # Lo que no está, y por qué
//!
//! - **(a) la numeración fija** de un sistema policíclico. Un naftaleno no se
//!   numera como a uno le parezca: tiene su numeración, la de la nomenclatura
//!   de fusión. Eso es otro capítulo entero (P-25) y aquí no está, así que de
//!   un sistema de más de un anillo este módulo **no contesta**.
//! - **(b) y (d) el hidrógeno indicado**, que pide anillos mancude.
//! - **(g) el prefijo citado primero** por orden alfanumérico: eso necesita
//!   los nombres de los sustituyentes, que son del oficio de nombrar y no de
//!   éste.
//! - **(h) las valencias no estándar** y **(j) los estereodescriptores**.
//!
//! # Una convención que la norma no fija
//!
//! P-14.3.5 define el conjunto más bajo comparando término a término «in
//! order of increasing value», y **no dice nada** de comparar conjuntos de
//! distinto tamaño. Aquí, cuando uno es principio del otro, se toma por más
//! bajo el corto: lo que le falta no es un localizador bajo, es que no hay
//! localizador. Es convención de esta implementación, no de la norma. En la
//! práctica no se llega ahí: cuántos hay de cada cosa ya lo decidió la
//! elección del progenitor.

use crate::graph::Molecule;

/// A dónde van los localizadores bajos, en el orden de P-14.4.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Low {
    /// P-14.4(c): «principal characteristic groups and free valences
    /// (suffixes)».
    Suffixes,
    /// P-14.4(e)(ii), primera parte: «low locants are given first to multiple
    /// bonds as a set».
    MultipleBonds,
    /// P-14.4(e)(ii), segunda parte: «and then to double bonds».
    DoubleBonds,
    /// P-14.4(f): «detachable alphabetized prefixes, all considered together
    /// in a series of increasing numerical order».
    Prefixes,
    /// P-14.4(i): los átomos modificados isotópicamente, como conjunto.
    Isotopes,
}

impl Low {
    pub fn reference(self) -> &'static str {
        match self {
            Low::Suffixes => "P-14.4(c)",
            Low::MultipleBonds | Low::DoubleBonds => "P-14.4(e)(ii)",
            Low::Prefixes => "P-14.4(f)",
            Low::Isotopes => "P-14.4(i)",
        }
    }

    pub fn told(self) -> &'static str {
        match self {
            Low::Suffixes => "da localizadores más bajos al grupo principal",
            Low::MultipleBonds => "da localizadores más bajos a los enlaces múltiples",
            Low::DoubleBonds => "da localizadores más bajos a los dobles",
            Low::Prefixes => "da localizadores más bajos a los prefijos",
            Low::Isotopes => "da localizadores más bajos a los átomos marcados",
        }
    }
}

/// El orden de aplicación. Eliminación por etapas, nunca una suma.
pub const ORDER: [Low; 5] =
    [Low::Suffixes, Low::MultipleBonds, Low::DoubleBonds, Low::Prefixes, Low::Isotopes];

/// Qué criterio descartó cuántas numeraciones.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Step {
    pub low: Low,
    pub before: usize,
    pub after: usize,
}

/// Una numeración del progenitor: qué átomo lleva cada número.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Numbering {
    /// `atoms[0]` es el átomo 1, `atoms[1]` el 2, y así.
    pub atoms: Vec<usize>,
    pub steps: Vec<Step>,
    /// Si quedaron varias numeraciones y se eligió porque son **la misma**:
    /// hay un automorfismo que lleva una a otra.
    pub tie_was_symmetry: bool,
    /// Cuántas quedaron empatadas.
    pub tied: usize,
}

impl Numbering {
    /// El número que le toca a un átomo, si es del progenitor.
    pub fn of(&self, atom: usize) -> Option<usize> {
        self.atoms.iter().position(|other| *other == atom).map(|index| index + 1)
    }

    /// Los números de estos átomos, en orden ascendente.
    pub fn set(&self, atoms: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = atoms.iter().filter_map(|atom| self.of(*atom)).collect();
        out.sort_unstable();
        out
    }
}

/// Lo que hace falta saber para numerar: la molécula, dónde está el grupo
/// principal y qué átomos del progenitor llevan algo colgando.
pub struct What<'a> {
    pub m: &'a Molecule,
    /// Los átomos que llevan el grupo característico principal, tal como los
    /// da `priorities::principal_group`.
    pub principal: &'a [usize],
    /// Todos los átomos de esos grupos. Lo que es del grupo no es un
    /// sustituyente: el oxígeno de un carbonilo no se cita como prefijo.
    pub members: &'a [usize],
}

/// Numera una **cadena**: las dos numeraciones posibles son la de ir y la de
/// volver.
pub fn chain(what: &What, path: &[usize]) -> Numbering {
    let forward = path.to_vec();
    let mut backward = forward.clone();
    backward.reverse();
    decide(what, vec![forward, backward])
}

/// Numera un **anillo sencillo**: todas las numeraciones posibles son empezar
/// por cualquiera de sus átomos e ir en cualquiera de los dos sentidos.
///
/// `None` si esos átomos no forman un ciclo simple, que es lo que pasa en
/// cuanto hay dos anillos fusionados: ahí manda la numeración fija de la
/// nomenclatura de fusión, que no está en este módulo.
pub fn ring(what: &What, atoms: &[usize]) -> Option<Numbering> {
    let cycle = cycle_order(what.m, atoms)?;
    let size = cycle.len();
    let mut candidates = Vec::with_capacity(size * 2);
    for start in 0..size {
        let mut one: Vec<usize> = (0..size).map(|step| cycle[(start + step) % size]).collect();
        candidates.push(one.clone());
        one[1..].reverse();
        candidates.push(one);
    }
    Some(decide(what, candidates))
}

/// Pone los átomos de un ciclo simple en el orden en que se recorren. `None`
/// si alguno no tiene exactamente dos vecinos dentro del conjunto, que es
/// decir que esto no es un ciclo simple.
fn cycle_order(m: &Molecule, atoms: &[usize]) -> Option<Vec<usize>> {
    if atoms.len() < 3 {
        return None;
    }
    let inside = |atom: usize| atoms.contains(&atom);
    let around = |atom: usize| -> Vec<usize> {
        m.neighbors(atom).iter().map(|n| n.atom).filter(|other| inside(*other)).collect()
    };
    if atoms.iter().any(|atom| around(*atom).len() != 2) {
        return None;
    }
    let mut order = vec![atoms[0]];
    let mut previous = usize::MAX;
    while order.len() < atoms.len() {
        let at = *order.last().expect("hay alguno");
        let next = around(at).into_iter().find(|other| *other != previous)?;
        if next == atoms[0] {
            break;
        }
        previous = at;
        order.push(next);
    }
    (order.len() == atoms.len()).then_some(order)
}

/// Aplica los criterios en orden a las numeraciones candidatas.
fn decide(what: &What, candidates: Vec<Vec<usize>>) -> Numbering {
    let mut alive = candidates;
    let mut steps = Vec::new();
    for low in ORDER {
        if alive.len() == 1 {
            break;
        }
        let before = alive.len();
        let keys: Vec<Vec<i64>> = alive.iter().map(|one| key(what, one, low)).collect();
        let best = keys.iter().max().expect("hay candidatas").clone();
        alive = alive.iter().zip(&keys).filter(|(_, k)| **k == best).map(|(one, _)| one.clone()).collect();
        if alive.len() != before {
            steps.push(Step { low, before, after: alive.len() });
        }
    }
    let tied = alive.len();
    if tied == 1 {
        return Numbering { atoms: alive.remove(0), steps, tie_was_symmetry: false, tied: 1 };
    }
    // Varias numeraciones que ningún criterio separa. Si son **la misma** vista
    // de otra manera —hay un automorfismo que lleva una a otra—, da igual cuál
    // se tome y se dice. Si no, se toma la menor para ser determinista, y
    // también se dice.
    let orbits = crate::symmetry::orbits(what.m);
    let first = alive[0].clone();
    let equivalent = orbits.complete()
        && alive.iter().all(|other| other.iter().zip(&first).all(|(a, b)| orbits.same(*a, *b)));
    alive.sort();
    Numbering { atoms: alive.remove(0), steps, tie_was_symmetry: equivalent, tied }
}

/// La clave de una numeración para un criterio. Mayor es mejor: los
/// localizadores van en negativo, para que «más bajo» sea «mayor» y el sentido
/// de la comparación no cambie de un criterio a otro.
fn key(what: &What, order: &[usize], low: Low) -> Vec<i64> {
    let m = what.m;
    let place = |atom: usize| order.iter().position(|other| *other == atom).map(|index| index as i64 + 1);
    let set = |atoms: Vec<usize>| -> Vec<i64> {
        let mut out: Vec<i64> = atoms.into_iter().filter_map(place).collect();
        out.sort_unstable();
        // En negativo y en orden: comparar término a término estas claves es
        // comparar los conjuntos de localizadores de P-14.3.5.
        out.into_iter().map(|value| -value).collect()
    };
    match low {
        // El localizador de un sufijo es el del átomo del progenitor que lo
        // lleva: el hidroxilo del ciclohexanol no es del anillo, y aun así es
        // el 1, porque lo es el carbono del que cuelga.
        Low::Suffixes => set(order
            .iter()
            .copied()
            .filter(|atom| {
                what.principal.contains(atom)
                    || m.neighbors(*atom).iter().any(|n| {
                        // Sólo cuenta el grupo que cuelga de fuera: si su
                        // átomo ya es del progenitor, el localizador es el
                        // suyo y no el del vecino.
                        what.principal.contains(&n.atom) && !order.contains(&n.atom)
                    })
            })
            .collect()),
        Low::MultipleBonds => set(unsaturated(m, order, |order| order > 1)),
        Low::DoubleBonds => set(unsaturated(m, order, |order| order == 2)),
        // Un prefijo cuelga de un átomo del progenitor: el localizador del
        // prefijo es el de ese átomo. Se cuentan los vecinos pesados que no
        // son del progenitor ni llevan el grupo principal.
        Low::Prefixes => set(order
            .iter()
            .copied()
            .filter(|atom| {
                m.neighbors(*atom).iter().any(|neighbor| {
                    !order.contains(&neighbor.atom)
                        && !m.atoms()[neighbor.atom].is_hydrogen()
                        && !what.members.contains(&neighbor.atom)
                })
            })
            .collect()),
        Low::Isotopes => {
            set(order.iter().copied().filter(|atom| m.atoms()[*atom].isotope.is_some()).collect())
        }
    }
}

/// El localizador de un enlace es el más bajo de sus dos átomos, y sólo cuenta
/// si el enlace es del progenitor: los dos extremos dentro.
fn unsaturated(m: &Molecule, order: &[usize], want: impl Fn(i32) -> bool) -> Vec<usize> {
    let mut atoms = Vec::new();
    for bond in 0..m.bond_count() {
        if !want(m.bonds()[bond].order) {
            continue;
        }
        let (a, b) = m.ends(bond);
        let (Some(first), Some(second)) =
            (order.iter().position(|x| *x == a), order.iter().position(|x| *x == b))
        else {
            continue;
        };
        // En un anillo, el enlace que cierra el ciclo va del último al
        // primero: su localizador es el del último, no el del primero.
        let consecutive = first.abs_diff(second) == 1;
        let closing = first.abs_diff(second) == order.len() - 1;
        atoms.push(if closing && !consecutive { order[first.max(second)] } else { order[first.min(second)] });
    }
    atoms
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;
    use crate::priorities;

    /// Numera la cadena principal de una molécula acíclica y devuelve los
    /// números del grupo principal.
    fn number_chain(m: &Molecule) -> (Numbering, Vec<usize>) {
        let principal = priorities::principal_group(m);
        let choice = priorities::principal_chain(m).expect("hay cadena");
        let parent = choice.winner.expect("se decide");
        let numbering =
            chain(&What { m, principal: &principal.sites, members: &principal.members }, &parent.atoms);
        let sites = numbering.set(&principal.sites);
        (numbering, sites)
    }

    /// El grupo principal manda sobre todo lo demás: en el butan-2-ol el
    /// hidroxilo es el 2, no el 3, aunque el oxígeno no sea de la cadena.
    #[test]
    fn the_suffix_gets_the_lowest_locant_it_can() {
        // Butan-2-ol: C1-C2(OH)-C3-C4.
        let m = drawn(
            &[("C", 3, 0), ("C", 1, 0), ("C", 2, 0), ("C", 3, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)],
        );
        let (numbering, _) = number_chain(&m);
        // El oxígeno cuelga del átomo 2 de la cadena.
        let carbon = numbering.of(1).expect("el carbono del hidroxilo está numerado");
        assert_eq!(carbon, 2, "butan-2-ol: {:?}", numbering.atoms);

        // Pentan-2-ona: el carbonilo es el 2.
        let m = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 3, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 2)],
        );
        let (_, sites) = number_chain(&m);
        assert_eq!(sites, vec![2], "pentan-2-ona");
    }

    /// Sin grupo característico, mandan los enlaces múltiples: pent-1-eno, no
    /// pent-4-eno.
    #[test]
    fn with_no_suffix_the_double_bond_takes_the_low_locant() {
        let m = drawn(
            &[("C", 2, 0), ("C", 1, 0), ("C", 2, 0), ("C", 2, 0), ("C", 3, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 1)],
        );
        let principal = priorities::principal_group(&m);
        let choice = priorities::principal_chain(&m).expect("cadena");
        let numbering = chain(
            &What { m: &m, principal: &principal.sites, members: &principal.members },
            &choice.winner.expect("una").atoms,
        );
        assert_eq!(numbering.of(0), Some(1), "el carbono del doble enlace es el 1");
        assert!(
            numbering.steps.iter().any(|step| step.low == Low::MultipleBonds),
            "y lo decidió el criterio de los enlaces múltiples: {:?}",
            numbering.steps
        );
    }

    /// Y después de los enlaces múltiples, los prefijos: en el 2-metilbutano
    /// el metilo es el 2, no el 3.
    #[test]
    fn then_come_the_prefixes() {
        let m = drawn(
            &[("C", 3, 0), ("C", 1, 0), ("C", 2, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)],
        );
        let principal = priorities::principal_group(&m);
        let choice = priorities::principal_chain(&m).expect("cadena");
        let parent = choice.winner.expect("una");
        let numbering =
            chain(&What { m: &m, principal: &principal.sites, members: &principal.members }, &parent.atoms);
        assert_eq!(numbering.of(1), Some(2), "el carbono que lleva el metilo es el 2");
        assert!(numbering.steps.iter().any(|step| step.low == Low::Prefixes));
    }

    /// Un anillo se numera por donde convenga: el hidroxilo del ciclohexanol
    /// es el 1 y el metilo del 4-metilciclohexan-1-ol es el 4.
    #[test]
    fn a_ring_is_numbered_wherever_it_suits_the_suffix() {
        // 4-metilciclohexan-1-ol.
        let m = drawn(
            &[
                ("C", 1, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 1, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 1, 0),
                ("C", 3, 0),
            ],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 1, 1), (1, 7, 1), (4, 8, 1)],
        );
        let principal = priorities::principal_group(&m);
        let what = What { m: &m, principal: &principal.sites, members: &principal.members };
        let numbering = ring(&what, &[0, 1, 2, 3, 4, 5]).expect("es un ciclo simple");
        assert_eq!(numbering.of(0), Some(1), "el carbono del hidroxilo es el 1");
        assert_eq!(numbering.of(3), Some(4), "y el del metilo, el 4: {:?}", numbering.atoms);
    }

    /// En un anillo sin nada que lo distinga, todas las numeraciones son la
    /// misma, y eso se dice en vez de disimularlo.
    #[test]
    fn in_a_bare_ring_every_numbering_is_the_same_one() {
        let m = crate::examples::ring(6);
        let what = What { m: &m, principal: &[], members: &[] };
        let numbering = ring(&what, &[0, 1, 2, 3, 4, 5]).expect("ciclo simple");
        assert_eq!(numbering.tied, 12, "seis comienzos por dos sentidos");
        assert!(numbering.tie_was_symmetry, "y son la misma numeración");
    }

    /// De un sistema de dos anillos fusionados este módulo no contesta: ahí
    /// manda la numeración fija de la nomenclatura de fusión, que no está.
    #[test]
    fn a_fused_system_is_not_numbered_here() {
        let m = crate::examples::fused(&[(0, 0), (1, 0)]);
        let atoms: Vec<usize> = (0..m.atom_count()).collect();
        assert!(ring(&What { m: &m, principal: &[], members: &[] }, &atoms).is_none());
    }

    #[test]
    fn every_criterion_says_where_it_comes_from() {
        for low in ORDER {
            assert!(low.reference().starts_with("P-14.4"), "{low:?}");
            assert!(!low.told().is_empty());
        }
        // El orden de P-14.4: sufijos, insaturación, prefijos, isótopos.
        let at = |low: Low| ORDER.iter().position(|other| *other == low).expect("está");
        assert!(at(Low::Suffixes) < at(Low::MultipleBonds), "(c) antes que (e)");
        assert!(at(Low::MultipleBonds) < at(Low::DoubleBonds), "múltiples antes que dobles");
        assert!(at(Low::DoubleBonds) < at(Low::Prefixes), "(e) antes que (f)");
        assert!(at(Low::Prefixes) < at(Low::Isotopes), "(f) antes que (i)");
    }
}
