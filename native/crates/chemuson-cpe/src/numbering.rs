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
//! lista, aquí están: (a) los heteroátomos de un anillo sencillo, que son parte
//! de su numeración (P-22.2.2.1.3, y P-22.2.3.2 en los de once o más); (b) el hidrógeno
//! indicado de un anillo aromático como el imidazol; (c) los sufijos; (e)(ii) los
//! enlaces múltiples y luego los dobles; (f) los prefijos todos juntos; (g) el que se
//! cita primero; y (i) los átomos marcados isotópicamente.
//!
//! # Lo que no está, y qué se contesta entonces
//!
//! Donde falta un criterio, los que van **detrás** no deciden por él: la respuesta
//! es que no se sabe ([`Status::Undecided`]), `atoms` queda vacío y las numeraciones en
//! pie se ofrecen en `candidates`.
//!
//! - **La numeración fija** de un sistema policíclico (P-25): de un sistema de más
//!   de un anillo este módulo **no contesta**.
//! - **El hidrógeno indicado, el añadido y los «hidro»** de un heterociclo que no es ni
//!   aromático ni saturado: un pirano, una dihidropiridina, una piridona.
//! - **(g) cuando un sustituyente es complejo**: se saben los nombres de los sencillos
//!   —halógenos, hidroxi, oxo, amino, nitro, ciano, alquilos y alcoxis lineales—.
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
pub use crate::priorities::Status;

/// A dónde van los localizadores bajos, en el orden de P-14.4.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Low {
    /// P-14.4(a), por P-22.2.2.1.3: el 1 al heteroátomo más antiguo, los más bajos a
    /// todos juntos, y luego por antigüedad.
    Heteroatoms,
    /// P-14.4(b): «indicated hydrogen».
    IndicatedHydrogen,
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
    /// P-14.4(g): «lowest locants for the substituent cited first as a prefix in the
    /// name».
    FirstCited,
    /// P-14.4(i): los átomos modificados isotópicamente, como conjunto.
    Isotopes,
}

impl Low {
    pub fn reference(self) -> &'static str {
        match self {
            Low::Heteroatoms => "P-14.4(a), P-22.2.2.1.3",
            Low::IndicatedHydrogen => "P-14.4(b)",
            Low::FirstCited => "P-14.4(g)",
            Low::Suffixes => "P-14.4(c)",
            Low::MultipleBonds | Low::DoubleBonds => "P-14.4(e)(ii)",
            Low::Prefixes => "P-14.4(f)",
            Low::Isotopes => "P-14.4(i)",
        }
    }

    pub fn told(self) -> &'static str {
        match self {
            Low::Heteroatoms => "da localizadores más bajos a los heteroátomos",
            Low::IndicatedHydrogen => "da localizadores más bajos al hidrógeno indicado",
            Low::FirstCited => "da el localizador más bajo al prefijo que se cita antes",
            Low::Suffixes => "da localizadores más bajos al grupo principal",
            Low::MultipleBonds => "da localizadores más bajos a los enlaces múltiples",
            Low::DoubleBonds => "da localizadores más bajos a los dobles",
            Low::Prefixes => "da localizadores más bajos a los prefijos",
            Low::Isotopes => "da localizadores más bajos a los átomos marcados",
        }
    }
}

/// El orden de aplicación. Eliminación por etapas, nunca una suma.
pub const ORDER: [Low; 8] = [
    Low::Heteroatoms,
    Low::IndicatedHydrogen,
    Low::Suffixes,
    Low::MultipleBonds,
    Low::DoubleBonds,
    Low::Prefixes,
    Low::FirstCited,
    Low::Isotopes,
];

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
    /// `atoms[0]` es el átomo 1, `atoms[1]` el 2, y así. **Vacío** si no se ha podido
    /// decidir: ver `status` y `candidates`.
    pub atoms: Vec<usize>,
    pub steps: Vec<Step>,
    /// Si quedaron varias numeraciones y se eligió porque son **la misma**:
    /// hay un automorfismo que lleva una a otra.
    pub tie_was_symmetry: bool,
    /// Cuántas quedaron empatadas.
    pub tied: usize,
    /// En qué se apoya la respuesta.
    pub status: Status,
    /// Las que quedaron en pie. Una sola, si se decidió.
    pub candidates: Vec<Vec<usize>>,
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
    Some(decide(what, ring_candidates(what.m, atoms)?))
}

/// Todas las numeraciones de un anillo sencillo.
pub(crate) fn ring_candidates(m: &Molecule, atoms: &[usize]) -> Option<Vec<Vec<usize>>> {
    let cycle = cycle_order(m, atoms)?;
    let size = cycle.len();
    let mut candidates = Vec::with_capacity(size * 2);
    for start in 0..size {
        let mut one: Vec<usize> = (0..size).map(|step| cycle[(start + step) % size]).collect();
        candidates.push(one.clone());
        one[1..].reverse();
        candidates.push(one);
    }
    Some(candidates)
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
    let parent = Parent::new(what, &candidates[0]);
    let mut alive = candidates;
    let mut steps = Vec::new();
    for low in ORDER {
        if alive.len() == 1 {
            break;
        }
        // Un criterio que no se sabe aplicar corta: los de detrás no lo suplen.
        let Some(keys) = alive.iter().map(|one| parent.key(one, low)).collect::<Option<Vec<_>>>() else {
            break;
        };
        let before = alive.len();
        let best = keys.iter().max().expect("hay candidatas").clone();
        let mut keep = keys.iter().map(|k| *k == best);
        alive.retain(|_| keep.next().unwrap_or(false));
        if alive.len() != before {
            steps.push(Step { low, before, after: alive.len() });
        }
    }
    let tied = alive.len();
    if tied == 1 {
        let atoms = alive[0].clone();
        return Numbering {
            atoms,
            steps,
            tie_was_symmetry: false,
            tied,
            status: Status::Decided,
            candidates: alive,
        };
    }
    // Varias numeraciones que ningún criterio separa. Si son **la misma** vista
    // de otra manera —un mismo automorfismo lleva cada posición de una a la de la
    // otra—, da igual cuál se tome y se dice. Si no, no se toma ninguna: elegir
    // la de índices menores sería contestar con el orden en que se dibujó.
    let mut symmetry = crate::symmetry::Symmetry::new(what.m);
    let equivalent = alive[1..]
        .iter()
        .all(|other| symmetry.paths(&alive[0], other, false) == crate::symmetry::Same::Proven);
    alive.sort();
    Numbering {
        atoms: if equivalent { alive[0].clone() } else { Vec::new() },
        steps,
        tie_was_symmetry: equivalent,
        tied,
        status: if equivalent { Status::Symmetric } else { Status::Undecided },
        candidates: alive,
    }
}

/// Lo que cuelga de cada átomo del progenitor. No depende de cómo se numere, así que
/// se mira una vez.
pub(crate) struct Parent<'a> {
    what: &'a What<'a>,
    /// Si es un anillo sencillo.
    cycle: bool,
    inside: Vec<bool>,
    /// Los enlaces múltiples del progenitor que lo son de verdad: no los de un
    /// anillo aromático, donde cuál es el doble depende de cómo se dibujó.
    multiple: Vec<(usize, usize, i32)>,
    /// Hidrógeno indicado: átomos de un anillo aromático a los que no les toca doble.
    indicated: Vec<usize>,
    /// El último criterio que se puede aplicar antes de llegar a uno que falta.
    last: Low,
}

impl<'a> Parent<'a> {
    pub(crate) fn new(what: &'a What, atoms: &[usize]) -> Parent<'a> {
        let m = what.m;
        let mut inside = vec![false; m.atom_count()];
        atoms.iter().for_each(|atom| inside[*atom] = true);
        let bonds: Vec<usize> = (0..m.bond_count())
            .filter(|bond| {
                let (a, b) = m.ends(*bond);
                inside[a] && inside[b]
            })
            .collect();
        let cycle = atoms.len() > 2 && bonds.len() == atoms.len();
        let soft = &m.mancude().soft;
        let multiple: Vec<_> = bonds
            .iter()
            .filter(|bond| !soft[**bond] && m.order(**bond) > 1)
            .map(|bond| (m.ends(*bond).0, m.ends(*bond).1, m.order(*bond)))
            .collect();
        let hetero = atoms.iter().any(|atom| m.atom(*atom).z != 6);
        let aromatic = cycle && bonds.iter().all(|bond| soft[*bond]);
        let mut last = Low::Isotopes;
        let mut indicated = Vec::new();
        if atoms.iter().any(|atom| nonstandard(m, *atom)) {
            last = Low::FirstCited;
        }
        if cycle && hetero {
            let single =
                |atom: &&usize| m.neighbors(**atom).iter().all(|o| !inside[o.atom] || m.order(o.bond) == 1);
            let bare: Vec<usize> = atoms
                .iter()
                .filter(single)
                .copied()
                .filter(|a| !matches!(m.atom(*a).z, 8 | 16 | 34 | 52))
                .collect();
            match (aromatic, &bare[..]) {
                (true, []) => {}
                (true, [one]) if matches!(m.atom(*one).z, 7 | 15) && m.atom(*one).charge == 0 => {
                    indicated.push(*one);
                }
                // Una piridona: el hidrógeno añadido (d) va detrás del sufijo.
                (true, _) => last = Low::Suffixes,
                // Un pirano, una dihidropiridina: el indicado (b) va antes.
                (false, _) if !multiple.is_empty() => last = Low::Heteroatoms,
                (false, _) => {}
            }
        }
        if bonds.iter().any(|bond| m.kekule().unresolved[*bond]) {
            last = Low::Heteroatoms;
        }
        Parent { what, cycle, inside, multiple, indicated, last }
    }

    /// La clave de una numeración para un criterio, o `None` si no se sabe aplicar.
    /// Mayor es mejor: los localizadores van en negativo, para que «más bajo» sea
    /// «mayor» y el sentido de la comparación no cambie de un criterio a otro.
    pub(crate) fn key(&self, order: &[usize], low: Low) -> Option<Vec<i64>> {
        let rank = |low: Low| ORDER.iter().position(|other| *other == low);
        if rank(low) > rank(self.last) {
            return None;
        }
        let m = self.what.m;
        // Los localizadores de unos átomos, **uno por aparición**: dos metilos en el
        // mismo carbono son dos localizadores iguales, {2,2,4} y no {2,4}.
        let times = |count: &dyn Fn(usize) -> usize| -> Vec<i64> {
            (1i64..).zip(order).flat_map(|(place, atom)| std::iter::repeat_n(-place, count(*atom))).collect()
        };
        Some(match low {
            Low::Heteroatoms => self.heteroatoms(order),
            Low::IndicatedHydrogen => times(&|atom| usize::from(self.indicated.contains(&atom))),
            // El localizador de un sufijo es el del átomo del progenitor que lo
            // lleva: el hidroxilo del ciclohexanol no es del anillo, y aun así es
            // el 1, porque lo es el carbono del que cuelga.
            Low::Suffixes => times(&|atom| {
                let outside = m
                    .neighbors(atom)
                    .iter()
                    .filter(|n| !self.inside[n.atom] && self.what.principal.contains(&n.atom))
                    .count();
                outside + usize::from(self.what.principal.contains(&atom))
            }),
            Low::MultipleBonds => self.unsaturated(order, |_| true),
            Low::DoubleBonds => self.unsaturated(order, |order| order == 2),
            Low::Prefixes => times(&|atom| self.hanging(atom).count()),
            Low::FirstCited => {
                let mut names: Vec<(String, i64)> = Vec::new();
                for (place, atom) in (1i64..).zip(order) {
                    for (other, bond) in self.hanging(*atom) {
                        names.push((prefix(m, *atom, other, m.order(bond))?, -place));
                    }
                }
                // Por orden alfabético, y dentro de cada nombre del más bajo al más
                // alto: el primero que se cita se lleva el menor.
                names.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
                names.into_iter().map(|(_, place)| place).collect()
            }
            Low::Isotopes => times(&|atom| {
                let heavy = |n: &&crate::graph::Neighbor| {
                    m.atom(n.atom).is_hydrogen() && m.atom(n.atom).isotope.is_some()
                };
                usize::from(m.atom(atom).isotope.is_some()) + m.neighbors(atom).iter().filter(heavy).count()
            }),
        })
    }

    /// Los sustituyentes que se citan como prefijo: los vecinos pesados que no son del
    /// progenitor ni del grupo principal, con su enlace.
    fn hanging(&self, atom: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        let m = self.what.m;
        m.neighbors(atom)
            .iter()
            .filter(|n| {
                !self.inside[n.atom]
                    && !m.atom(n.atom).is_hydrogen()
                    && !self.what.members.contains(&n.atom)
                    && !self.what.principal.contains(&n.atom)
            })
            .map(|n| (n.atom, n.bond))
    }

    fn heteroatoms(&self, order: &[usize]) -> Vec<i64> {
        let mut found: Vec<(usize, i64)> = Vec::new();
        for (place, atom) in (1i64..).zip(order) {
            let z = self.what.m.atom(*atom).z;
            if z != 6 {
                // Lo que no está en la secuencia de antigüedad, al final.
                found.push((crate::priorities::in_sequence(z).unwrap_or(usize::MAX), -place));
            }
        }
        let mut key: Vec<i64> = Vec::new();
        let all: Vec<i64> = found.iter().map(|(_, place)| *place).collect();
        found.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
        // Hantzsch–Widman: el 1 es para el más antiguo. En once o más, el anillo se
        // nombra por reemplazo y mandan todos juntos.
        if self.cycle && order.len() <= 10 {
            key.extend(found.first().map(|(_, place)| *place));
        }
        key.extend(all);
        key.extend(found.iter().map(|(_, place)| *place));
        key
    }

    /// El localizador de un enlace es el más bajo de sus dos átomos.
    fn unsaturated(&self, order: &[usize], want: impl Fn(i32) -> bool) -> Vec<i64> {
        let mut place = std::collections::HashMap::new();
        for (index, atom) in (1i64..).zip(order) {
            place.insert(*atom, index);
        }
        let mut out: Vec<i64> = self
            .multiple
            .iter()
            .filter(|(_, _, order)| want(*order))
            .map(|(a, b, _)| {
                let (low, high) = (place[a].min(place[b]), place[a].max(place[b]));
                // En un anillo, el enlace que cierra el ciclo va del último al
                // primero: su localizador es el del último, no el del primero.
                let closing = self.cycle && low == 1 && high == order.len() as i64;
                -if closing { high } else { low }
            })
            .collect();
        out.sort_unstable_by(|a, b| b.cmp(a));
        out
    }
}

/// Si un átomo del progenitor lleva más enlaces de los de su valencia habitual (λ).
fn nonstandard(m: &Molecule, atom: usize) -> bool {
    let usual = match m.atom(atom).z {
        15 | 33 | 51 => 3,
        16 | 34 | 52 => 2,
        17 | 35 | 53 => 1,
        _ => return false,
    };
    let used: i32 = m.neighbors(atom).iter().map(|n| m.order(n.bond)).sum();
    used + m.atom(atom).hydrogens.max(0) - m.atom(atom).charge > usual
}

/// Cómo se llama un sustituyente sencillo, para saber cuál se cita antes. `None` si
/// no es de los que se saben: entonces el criterio no se aplica.
fn prefix(m: &Molecule, from: usize, atom: usize, order: i32) -> Option<String> {
    let seen = m.atom(atom);
    let beyond: Vec<usize> = m
        .neighbors(atom)
        .iter()
        .map(|n| n.atom)
        .filter(|other| *other != from && !m.is_drawn_hydrogen(*other))
        .collect();
    let hydrogens = m.implicit_hydrogens(atom);
    let text = |name: &str| Some(name.to_owned());
    if seen.isotope.is_some() || seen.radical {
        return None;
    }
    if seen.z == 7 && beyond.len() == 2 && hydrogens == 0 {
        let oxygen = |o: &usize| m.atom(*o).z == 8 && m.degree(*o) == 1 && m.implicit_hydrogens(*o) == 0;
        return beyond.iter().all(oxygen).then(|| "nitro".to_owned());
    }
    if seen.charge != 0 {
        return None;
    }
    match (seen.z, order, &beyond[..], hydrogens) {
        (9, 1, [], _) => text("fluoro"),
        (17, 1, [], _) => text("chloro"),
        (35, 1, [], _) => text("bromo"),
        (53, 1, [], _) => text("iodo"),
        (8, 1, [], 1) => text("hydroxy"),
        (8, 2, [], 0) => text("oxo"),
        (16, 1, [], 1) => text("sulfanyl"),
        (16, 2, [], 0) => text("sulfanylidene"),
        (7, 1, [], 2) => text("amino"),
        (7, 2, [], 1) => text("imino"),
        (6, 1, [only], 0) if m.atom(*only).z == 7 && m.degree(*only) == 1 => {
            let bond = m.bond_between(atom, *only)?;
            (m.order(bond) == 3 && m.atom(*only).charge == 0).then(|| "cyano".to_owned())
        }
        (6, 1, _, _) => alkyl(m, from, atom).map(|stem| format!("{stem}yl")),
        // «methoxy» a «butoxy», y de ahí en adelante «pentyloxy».
        (8, 1, [next], 0) => {
            let stem = alkyl(m, atom, *next)?;
            Some(if ["meth", "eth", "prop", "but"].contains(&stem) {
                format!("{stem}oxy")
            } else {
                format!("{stem}yloxy")
            })
        }
        _ => None,
    }
}

/// La raíz de un alquilo lineal unido por su extremo.
fn alkyl(m: &Molecule, from: usize, start: usize) -> Option<&'static str> {
    const STEMS: [&str; 10] = ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"];
    let (mut last, mut at) = (from, start);
    for stem in STEMS {
        let seen = m.atom(at);
        if seen.z != 6 || seen.charge != 0 || seen.isotope.is_some() || seen.radical {
            return None;
        }
        let mut next = m.neighbors(at).iter().filter(|n| n.atom != last && !m.is_drawn_hydrogen(n.atom));
        let Some(only) = next.next() else {
            return (m.implicit_hydrogens(at) == 3).then_some(stem);
        };
        if next.next().is_some() || m.implicit_hydrogens(at) != 2 || m.order(only.bond) != 1 {
            return None;
        }
        (last, at) = (at, only.atom);
    }
    None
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

    fn ring_of(m: &Molecule, size: usize) -> Numbering {
        let principal = priorities::principal_group(m);
        let atoms: Vec<usize> = (0..size).collect();
        ring(&What { m, principal: &principal.sites, members: &principal.members }, &atoms).expect("ciclo")
    }

    /// NU-01: un localizador por sustituyente, no por átomo que lleva algo.
    #[test]
    fn two_substituents_on_one_atom_are_two_locants() {
        // 2,2,4-trimetilpentano.
        let m = drawn(
            &[
                ("C", 3, 0),
                ("C", 0, 0),
                ("C", 2, 0),
                ("C", 1, 0),
                ("C", 3, 0),
                ("C", 3, 0),
                ("C", 3, 0),
                ("C", 3, 0),
            ],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1), (2, 7, 1), (4, 8, 1)],
        );
        let mut dice = crate::testing::Dice::new(5);
        for _ in 0..100 {
            let other = crate::testing::shuffled(&m, &mut dice);
            let (numbering, _) = number_chain(&other.m);
            let quaternary = other.from.iter().position(|from| *from == Some(1)).expect("está");
            // La cadena puede pasar por cualquiera de los tres metilos del C2: son
            // el mismo. El cuaternario es siempre el 2.
            assert_eq!(numbering.of(quaternary), Some(2));
        }
    }

    /// NU-02: el heteroátomo es el 1 aunque no haya sufijo, y a igualdad manda el
    /// que se cita antes.
    #[test]
    fn heteroatoms_come_first_and_the_alphabet_breaks_the_tie() {
        let hetero = |list: &[(&'static str, i32)], subst: &[(i64, &'static str, i32)]| {
            let mut atoms: Vec<_> = list.iter().map(|(e, h)| (*e, *h, 0)).collect();
            let size = atoms.len() as i64;
            let mut bonds: Vec<_> = (1..=size).map(|i| (i, i % size + 1, 1)).collect();
            for (at, element, h) in subst {
                atoms[*at as usize - 1].1 -= 1;
                atoms.push((element, *h, 0));
                bonds.push((*at, atoms.len() as i64, 1));
            }
            drawn(&atoms, &bonds)
        };
        const C: (&str, i32) = ("C", 2);
        // Piperidina.
        let m = hetero(&[C, C, C, ("N", 1), C, C], &[]);
        assert_eq!(ring_of(&m, 6).of(3), Some(1));
        // Morfolina: O1, N4. 3-metilmorfolina: el metilo, junto al N.
        let m = hetero(&[("N", 1), C, C, ("O", 0), C, C], &[(6, "C", 3)]);
        let n = ring_of(&m, 6);
        assert_eq!((n.of(3), n.of(0), n.of(5)), (Some(1), Some(4), Some(3)));
        // 1,3-oxazolidina: O1, N3 y no N4.
        let m = hetero(&[C, ("N", 1), C, ("O", 0), C], &[]);
        let n = ring_of(&m, 5);
        assert_eq!((n.of(3), n.of(1), n.status), (Some(1), Some(3), Status::Decided));
        // Un heteroátomo en un anillo de catorce: 1-oxa-4,8,11-triaza.
        let mut large = vec![C; 14];
        for (at, what) in [(5, ("O", 0)), (8, ("N", 1)), (12, ("N", 1)), (1, ("N", 1))] {
            large[at] = what;
        }
        let n = ring_of(&hetero(&large, &[]), 14);
        assert_eq!(n.set(&[5, 8, 12, 1]), [1, 4, 8, 11]);
        assert_eq!(n.of(5), Some(1));
        // 1-bromo-5-cloropentano, y 1-cloro-3-metilciclohexano con el cloro el 1.
        for (one, two) in [("Br", "Cl"), ("Cl", "Br")] {
            let m = drawn(
                &[("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), (one, 0, 0), (two, 0, 0)],
                &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (1, 6, 1), (5, 7, 1)],
            );
            let (n, _) = number_chain(&m);
            assert_eq!(n.of(if one == "Br" { 0 } else { 4 }), Some(1));
            assert_eq!(n.steps.last().map(|step| step.low), Some(Low::FirstCited));
        }
        let m = hetero(&[C, C, C, C, C, C], &[(2, "C", 3), (4, "Cl", 0)]);
        assert_eq!((ring_of(&m, 6).of(3), ring_of(&m, 6).of(1)), (Some(1), Some(3)));
    }

    /// Lo que no se sabe se dice: un sustituyente sin nombre conocido, un pirano.
    #[test]
    fn an_unknown_criterion_stops_the_ones_behind_it() {
        // 1-(isopropil)-3-(ciclo…) aquí: isopropilo y sililo en 1 y 3 de un ciclohexano.
        let m = drawn(
            &[
                ("C", 1, 0),
                ("C", 2, 0),
                ("C", 1, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 1, 0),
                ("C", 3, 0),
                ("C", 3, 0),
                ("Si", 3, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 1, 1),
                (1, 7, 1),
                (7, 8, 1),
                (7, 9, 1),
                (3, 10, 1),
            ],
        );
        let n = ring_of(&m, 6);
        assert_eq!((n.status, n.atoms.len(), n.candidates.len()), (Status::Undecided, 0, 2));
        assert_eq!(n.of(0), None);
        // 2H-pirano: O1 sí, y el sentido depende del hidrógeno indicado.
        let pyran = drawn(
            &[("O", 0, 0), ("C", 2, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)],
        );
        assert_eq!(ring_of(&pyran, 6).status, Status::Undecided);
    }

    /// NU-04: qué enlaces son dobles en un anillo aromático no decide nada.
    #[test]
    fn a_kekule_form_does_not_number_the_ring() {
        for shift in [0, 1] {
            // m-cresol: OH en 1 y metilo en 3.
            let mut bonds: Vec<_> = (1..=6).map(|i| (i, i % 6 + 1, 1 + (i as i32 + shift) % 2)).collect();
            bonds.extend([(1, 7, 1), (3, 8, 1)]);
            let mut atoms = vec![("C", 1, 0); 6];
            atoms[0].1 = 0;
            atoms[2].1 = 0;
            atoms.extend([("O", 1, 0), ("C", 3, 0)]);
            let m = drawn(&atoms, &bonds);
            for m in [crate::testing::marked(&m), m] {
                let n = ring_of(&m, 6);
                assert_eq!((n.of(0), n.of(2), n.status), (Some(1), Some(3), Status::Decided));
            }
        }
        // 4-metil-1H-imidazol: N1 es el del hidrógeno.
        let m = drawn(
            &[("N", 1, 0), ("C", 1, 0), ("N", 0, 0), ("C", 0, 0), ("C", 1, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 1, 1), (4, 6, 1)],
        );
        let n = ring_of(&m, 5);
        assert_eq!((n.of(0), n.of(2), n.of(3)), (Some(1), Some(3), Some(4)));
    }
}
