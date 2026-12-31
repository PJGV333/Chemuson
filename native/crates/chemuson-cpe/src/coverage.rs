//! La estereoquímica que este motor **no** decide, señalada para que nadie crea que no la hay.
//!
//! [`crate::stereo::assign`] contesta en los centros tetraédricos, los dobles enlaces y los
//! cumulenos. Fuera quedan familias enteras. Aquí se reconocen por su esqueleto, y sólo eso: que
//! un biarilo tenga con qué frenar el giro no dice que lo frene, y ninguna respuesta de este
//! módulo afirma que una molécula sea quiral ni que un atropoisómero sea estable. Las barreras
//! de rotación no están en el grafo.

use crate::chemistry::{aromaticity, Aromatic};
use crate::graph::{Link, Molecule};
use crate::symmetry::{classes, Classes};

/// Qué clase de estereoquímica podría haber.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Family {
    /// Dos anillos aromáticos unidos por un enlace que quizá no gire libremente.
    Biaryl,
    /// Anillos fusionados que se cierran sobre sí mismos.
    Helix,
    /// Un anillo aromático con un puente por encima.
    Plane,
    /// Un nitrógeno que no se puede invertir porque lo sujetan tres puentes.
    Bridgehead,
    /// Un centro de coordinación, o un átomo con cinco o más sustituyentes.
    Coordination,
    /// Dobles enlaces seguidos que no se leen: en un anillo pequeño, o con un nitrógeno al final.
    Chain,
    /// Un macrociclo: puede tener conformaciones que no se interconviertan.
    Macrocycle,
}

impl Family {
    pub fn key(self) -> &'static str {
        match self {
            Family::Biaryl => "biaryl-axis",
            Family::Helix => "helix",
            Family::Plane => "planar",
            Family::Bridgehead => "bridgehead-nitrogen",
            Family::Coordination => "coordination",
            Family::Chain => "cumulated-chain",
            Family::Macrocycle => "macrocycle",
        }
    }

    /// Qué se sabe y qué no.
    pub fn why(self) -> &'static str {
        match self {
            Family::Biaryl => {
                "puede haber un eje quiral si el giro está impedido; la barrera no se evalúa y el \
                 descriptor M/P no se asigna"
            }
            Family::Helix => "los anillos se solapan y puede haber una hélice M o P; no se asigna",
            Family::Plane => {
                "puede haber un plano quiral si el puente no deja girar el anillo; no se \
                 comprueba la simetría ni se asigna"
            }
            Family::Bridgehead => {
                "un nitrógeno en cabeza de puente no se invierte y puede ser un centro; no se asigna"
            }
            Family::Coordination => {
                "la geometría alrededor del centro —cis/trans, fac/mer, Δ/Λ— no se evalúa"
            }
            Family::Chain => "dobles enlaces seguidos cuya geometría este motor no lee",
            Family::Macrocycle => "la conformación de un macrociclo no se evalúa",
        }
    }
}

/// Un sitio fuera de lo que se decide.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Zone {
    pub family: Family,
    pub atoms: Vec<usize>,
    /// En un biarilo, cuántas de las cuatro posiciones vecinas al eje llevan algo que no es
    /// hidrógeno. Dice lo impedido que está, no si basta.
    pub crowded: Option<usize>,
}

/// Desde cuántos átomos se habla de macrociclo.
const LARGE: usize = 12;
/// Desde cuántos anillos en curva empiezan a chocar los de las puntas.
const COILED: usize = 5;
/// Hasta dónde se busca un puente sobre un anillo.
const BRIDGE: usize = 16;

/// Todo lo que se reconoce y no se decide.
pub fn uncovered(m: &Molecule) -> Vec<Zone> {
    let rings = m.rings();
    let soft: Vec<bool> = aromaticity(m, rings).iter().map(|(is, _)| *is == Aromatic::Yes).collect();
    let classes = classes(m);
    let mut out = Vec::new();
    biaryls(m, &soft, &classes, &mut out);
    helices(m, &soft, &mut out);
    planes(m, &soft, &classes, &mut out);
    bridgeheads(m, &soft, &classes, &mut out);
    centres(m, &mut out);
    chains(m, &mut out);
    for ring in rings.rings.iter().filter(|ring| ring.size() >= LARGE) {
        out.push(Zone { family: Family::Macrocycle, atoms: ring.atoms.clone(), crowded: None });
    }
    out.sort_by(|a, b| (a.family, &a.atoms).cmp(&(b.family, &b.atoms)));
    out.dedup();
    out
}

/// Los vecinos pesados de un átomo.
fn heavy(m: &Molecule, atom: usize) -> usize {
    m.neighbors(atom).iter().filter(|near| !m.is_drawn_hydrogen(near.atom)).count()
}

/// Los átomos de los anillos aromáticos.
fn aromatic(m: &Molecule, soft: &[bool]) -> Vec<bool> {
    let mut flat = vec![false; m.atom_count()];
    for (ring, _) in m.rings().rings.iter().zip(soft).filter(|(_, soft)| **soft) {
        ring.atoms.iter().for_each(|atom| flat[*atom] = true);
    }
    flat
}

fn biaryls(m: &Molecule, soft: &[bool], classes: &Classes, out: &mut Vec<Zone>) {
    let rings = m.rings();
    let flat = aromatic(m, soft);
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        // Dentro de un anillo también, si no es de cinco o seis: ésos lo dejan plano, y uno de
        // siete ya lo retuerce.
        let small = rings.rings.iter().any(|ring| ring.size() < 7 && ring.bonds.contains(&bond));
        if !(flat[a] && flat[b]) || m.order(bond) != 1 || m.bond(bond).aromatic || small {
            continue;
        }
        let beside = |end: usize, other: usize| -> Vec<usize> {
            m.neighbors(end).iter().map(|near| near.atom).filter(|atom| *atom != other).collect()
        };
        let sides = [beside(a, b), beside(b, a)];
        let filled = |side: &[usize]| side.iter().filter(|atom| heavy(m, **atom) > 2).count();
        let uneven = |side: &[usize]| side.len() == 2 && !classes.same(side[0], side[1]);
        let crowded = [filled(&sides[0]), filled(&sides[1])];
        if sides.iter().all(|side| uneven(side)) && crowded.iter().all(|count| *count > 0) {
            let crowded = Some(crowded[0] + crowded[1]);
            out.push(Zone { family: Family::Biaryl, atoms: vec![a, b], crowded });
        }
    }
}

/// Anillos en fila que giran siempre hacia el mismo lado. De uno a otro se pasa por un enlace
/// compartido, y por dentro de la curva los enlaces compartidos seguidos quedan a un paso.
fn helices(m: &Molecule, soft: &[bool], out: &mut Vec<Zone>) {
    let rings = &m.rings().rings;
    let mut shared: Vec<Vec<usize>> = vec![Vec::new(); m.bond_count()];
    for (index, ring) in rings.iter().enumerate().filter(|(index, _)| soft[*index]) {
        ring.bonds.iter().for_each(|bond| shared[*bond].push(index));
    }
    let mut rows: Vec<Vec<usize>> = Vec::new();
    for bond in (0..m.bond_count()).filter(|bond| shared[*bond].len() == 2) {
        for (from, to) in [(0, 1), (1, 0)] {
            for inner in [m.ends(bond).0, m.ends(bond).1] {
                let mut row = vec![shared[bond][from], shared[bond][to]];
                let (mut last, mut at) = (bond, inner);
                // El siguiente enlace compartido sale del vecino del átomo de dentro.
                while let Some((next, atom)) = {
                    let ring = &rings[row[row.len() - 1]];
                    ring.bonds.iter().find_map(|step| {
                        let (a, b) = m.ends(*step);
                        if *step == last || (a != at && b != at) {
                            return None;
                        }
                        let atom = if a == at { b } else { a };
                        ring.bonds
                            .iter()
                            .find(|next| {
                                let (a, b) = m.ends(**next);
                                **next != *step && (a == atom || b == atom) && shared[**next].len() == 2
                            })
                            .map(|next| (*next, atom))
                    })
                } {
                    let here = row[row.len() - 1];
                    let Some(other) = shared[next].iter().copied().find(|ring| *ring != here) else { break };
                    if row.contains(&other) {
                        break;
                    }
                    row.push(other);
                    (last, at) = (next, atom);
                }
                if row.len() >= COILED {
                    row.sort_unstable();
                    rows.push(row);
                }
            }
        }
    }
    // Se encuentran por las dos puntas y desde cada enlace: sólo cuentan las enteras.
    rows.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    let mut whole: Vec<Vec<usize>> = Vec::new();
    for row in rows {
        if !whole.iter().any(|other| row.iter().all(|ring| other.contains(ring))) {
            whole.push(row);
        }
    }
    for row in whole {
        let mut atoms: Vec<usize> = row.iter().flat_map(|ring| rings[*ring].atoms.iter().copied()).collect();
        atoms.sort_unstable();
        atoms.dedup();
        out.push(Zone { family: Family::Helix, atoms, crowded: None });
    }
}

fn planes(m: &Molecule, soft: &[bool], classes: &Classes, out: &mut Vec<Zone>) {
    let rings = m.rings();
    for (ring, _) in rings.rings.iter().zip(soft).filter(|(ring, soft)| **soft && ring.size() >= 5) {
        let size = ring.size();
        let outward = |place: usize| {
            m.neighbors(ring.atoms[place])
                .iter()
                .find(|near| !ring.atoms.contains(&near.atom) && rings.bond_in_ring[near.bond])
                .map(|near| near.atom)
        };
        let mut found = false;
        for one in 0..size {
            for two in one + 2..size {
                if (one, two) == (0, size - 1) || found {
                    continue;
                }
                let (Some(from), Some(to)) = (outward(one), outward(two)) else { continue };
                // Con un puente por fuera, sin pisar el anillo ni otro fusionado con él.
                let outside = |_: &Molecule, atom: usize| !ring.atoms.contains(&atom);
                let walk = crate::topology::Walk::anywhere().atoms(&outside).within(BRIDGE as u32);
                let Some(bridge) = crate::topology::shortest_path(m, from, to, &walk) else { continue };
                let beside = |at: usize| [ring.atoms[(at + 1) % size], ring.atoms[(at + size - 1) % size]];
                let straight = two - one == size / 2 && size.is_multiple_of(2);
                let uneven = if straight {
                    let [a, b] = beside(one);
                    !classes.same(a, b)
                } else {
                    !classes.same(ring.atoms[one], ring.atoms[two])
                };
                // Un puente de menos de seis átomos en para no cierra; uno de dos o tres es un
                // anillo fusionado, que está en el plano.
                if uneven && bridge.len() >= 6 {
                    let mut atoms = ring.atoms.clone();
                    atoms.sort_unstable();
                    out.push(Zone { family: Family::Plane, atoms, crowded: None });
                    found = true;
                }
            }
        }
    }
}

fn bridgeheads(m: &Molecule, soft: &[bool], classes: &Classes, out: &mut Vec<Zone>) {
    let rings = m.rings();
    let flat = aromatic(m, soft);
    let inside = |atom: usize| m.neighbors(atom).iter().filter(|near| rings.bond_in_ring[near.bond]).count();
    for atom in 0..m.atom_count() {
        let (seen, near) = (m.atom(atom), m.neighbors(atom));
        let single = near.iter().all(|near| m.order(near.bond) == 1 && !m.bond(near.bond).aromatic);
        if seen.z != 7 || near.len() != 3 || seen.charge != 0 || !single || inside(atom) != 3 {
            continue;
        }
        // Unido directamente a otra cabeza no hay puente, sino dos anillos fusionados: ésos sí
        // dejan que se invierta. Y los tres anillos tienen que ser del mismo sistema.
        let held = near.iter().all(|near| inside(near.atom) == 2 || flat[near.atom]);
        let one_system = rings.systems.iter().any(|system| {
            near.iter().all(|near| system.bonds.contains(&near.bond)) && system.rings.len() >= 2
        });
        let [a, b, c] = [0, 1, 2].map(|at| near[at].atom);
        let uneven = !classes.same(a, b) && !classes.same(b, c) && !classes.same(a, c);
        if held && one_system && uneven {
            out.push(Zone { family: Family::Bridgehead, atoms: vec![atom], crowded: None });
        }
    }
}

fn centres(m: &Molecule, out: &mut Vec<Zone>) {
    for atom in 0..m.atom_count() {
        let near = m.neighbors(atom);
        let metal = matches!(m.atom(atom).z, 21..=30 | 39..=48 | 57..=80 | 89..=112);
        let held = near.iter().any(|near| m.bond(near.bond).kind == Link::Coordination);
        let many = near.len() + m.atom(atom).hydrogens.max(0) as usize;
        let mixed = near.iter().any(|one| {
            let look = |atom: usize| (m.atom(atom).z, m.degree(atom), m.atom(atom).hydrogens);
            look(one.atom) != look(near[0].atom)
        });
        if (metal && near.len() >= 4) || (held && metal && near.len() >= 3) || (many >= 5 && mixed) {
            out.push(Zone { family: Family::Coordination, atoms: vec![atom], crowded: None });
        }
    }
}

fn chains(m: &Molecule, out: &mut Vec<Zone>) {
    let read: Vec<Vec<usize>> = crate::stereo::cumulenes(m);
    for atom in 0..m.atom_count() {
        let near = m.neighbors(atom);
        if m.atom(atom).z != 6 || near.len() != 2 || near.iter().any(|near| m.order(near.bond) != 2) {
            continue;
        }
        // Las dos puntas tienen que llevar algo más; el CO₂ y un isocianato no dan dos formas.
        let ends = near.iter().all(|near| m.degree(near.atom) > 1);
        if ends && !read.iter().any(|chain| chain.contains(&atom)) {
            // Un extremo con dos hidrógenos o dos ligandos iguales ya es la respuesta: no hay dos
            // formas, y eso no es una falta de cobertura.
            let odd = near.iter().any(|near| m.atom(near.atom).z == 7) || m.rings().atom_in_ring[atom];
            if odd {
                out.push(Zone {
                    family: Family::Chain,
                    atoms: vec![near[0].atom, atom, near[1].atom],
                    crowded: None,
                });
            }
        }
    }
}
