//! Cuándo la norma prefiere un nombre de fano (P-26, P-52.2.5), que aquí no se construye.
//!
//! Un calixareno, un ciclofano o una cadena de cuatro anillos tienen nombre preferido de fano. El
//! motor los nombra con von Baeyer, con puentes o por sustitución, que son nombres correctos y que otro
//! programa puede releer; lo que no puede es callar que la norma prefiere otro. Esto lo reconoce.

use std::collections::{BTreeSet, VecDeque};

use chemuson_cpe::Molecule;

/// A partir de aquí un anillo es «el grande» que une a los demás, y no uno de ellos.
const LARGE: usize = 9;

/// Los sistemas de anillos pequeños: los que comparten átomos, sin contar el anillo grande.
fn clusters(m: &Molecule) -> Vec<BTreeSet<usize>> {
    let mut out: Vec<BTreeSet<usize>> = Vec::new();
    for ring in m.rings().rings.iter().filter(|ring| ring.atoms.len() < LARGE) {
        let mut one: BTreeSet<usize> = ring.atoms.iter().copied().collect();
        let (touching, apart) = out.into_iter().partition(|other: &BTreeSet<usize>| !other.is_disjoint(&one));
        out = apart;
        let touching: Vec<BTreeSet<usize>> = touching;
        one.extend(touching.into_iter().flatten());
        out.push(one);
    }
    out
}

pub struct Nodes {
    /// El nudo de cada átomo: los de un sistema comparten el suyo. Los sistemas van primero.
    of: Vec<usize>,
    near: Vec<BTreeSet<usize>>,
    systems: Vec<BTreeSet<usize>>,
}

impl Nodes {
    fn new(m: &Molecule) -> Nodes {
        let systems = clusters(m);
        let mut of = vec![usize::MAX; m.atom_count()];
        for (at, system) in systems.iter().enumerate() {
            system.iter().for_each(|atom| of[*atom] = at);
        }
        let mut count = systems.len();
        for (atom, node) in of.iter_mut().enumerate() {
            if *node == usize::MAX && !m.atom(atom).is_hydrogen() {
                *node = count;
                count += 1;
            }
        }
        let mut near = vec![BTreeSet::new(); count];
        for bond in 0..m.bond_count() {
            let (a, b) = m.ends(bond);
            let (x, y) = (of[a], of[b]);
            if x != y && x != usize::MAX && y != usize::MAX {
                near[x].insert(y);
                near[y].insert(x);
            }
        }
        Nodes { of, near, systems }
    }

    /// El camino más corto entre dos nudos, sin pasar por el enlace directo si `around`.
    fn path(&self, from: usize, to: usize, around: bool) -> Option<Vec<usize>> {
        let mut before = vec![usize::MAX; self.near.len()];
        before[from] = from;
        let mut queue = VecDeque::from([from]);
        while let Some(at) = queue.pop_front() {
            for &next in &self.near[at] {
                if before[next] != usize::MAX || (around && at == from && next == to) {
                    continue;
                }
                before[next] = at;
                if next == to {
                    let mut path = vec![to];
                    while path[path.len() - 1] != from {
                        path.push(before[path[path.len() - 1]]);
                    }
                    return Some(path);
                }
                queue.push_back(next);
            }
        }
        None
    }
}

/// Si la norma daría un nombre de fano. `principal` son los átomos del grupo principal: una cadena que
/// los lleva dentro no es el esqueleto de un fano.
pub fn preferred(m: &Molecule, principal: &[usize]) -> bool {
    let nodes = Nodes::new(m);
    if nodes.systems.len() < 2 {
        return false;
    }
    cyclic(m, &nodes) || linear(&nodes, principal)
}

/// Un ciclo de seis nudos o más con dos sistemas que no estén fusionados a él por dos átomos vecinos, y
/// uno de ellos mancudo (P-52.2.5.1, 1).
fn cyclic(m: &Molecule, nodes: &Nodes) -> bool {
    for (at, system) in nodes.systems.iter().enumerate() {
        for &next in &nodes.near[at] {
            let Some(ring) = nodes.path(at, next, true) else { continue };
            if ring.len() < 6 {
                continue;
            }
            // Por dónde entra y sale el ciclo de cada sistema.
            let inside = |node: usize| {
                let system = &nodes.systems[node];
                let gate = |atom: &usize| {
                    m.neighbors(*atom).iter().any(|n| {
                        let other = nodes.of[n.atom];
                        other != node && ring.contains(&other)
                    })
                };
                let gates: Vec<usize> = system.iter().copied().filter(gate).collect();
                gates.len() > 1
                    && !gates
                        .iter()
                        .any(|a| gates.iter().any(|b| m.neighbors(*a).iter().any(|n| n.atom == *b)))
            };
            let bridged: Vec<usize> =
                ring.iter().copied().filter(|node| *node < nodes.systems.len() && inside(*node)).collect();
            let mancude = |node: &usize| {
                nodes.systems[*node]
                    .iter()
                    .filter(|a| m.neighbors(**a).iter().any(|n| m.order(n.bond) == 2))
                    .count()
                    + 1
                    >= nodes.systems[*node].len()
            };
            if bridged.len() > 1 && bridged.iter().any(mancude) && !system.is_empty() {
                return true;
            }
        }
    }
    false
}

/// Una cadena de siete nudos o más con cuatro sistemas, dos de ellos en las puntas (P-52.2.5.1, 2). Un
/// trozo de un macrociclo no es una cadena: cada paso tiene que ser el único camino.
fn linear(nodes: &Nodes, principal: &[usize]) -> bool {
    let count = nodes.systems.len();
    if count < 4 {
        return false;
    }
    let busy: BTreeSet<usize> = principal.iter().map(|atom| nodes.of[*atom]).collect();
    (0..count).any(|from| {
        (from + 1..count).any(|to| {
            nodes.path(from, to, false).is_some_and(|path| {
                path.len() >= 7
                    && path.iter().filter(|node| **node < count).count() >= 4
                    && !path.iter().any(|node| *node >= count && busy.contains(node))
                    && path.windows(2).all(|step| nodes.path(step[0], step[1], true).is_none())
            })
        })
    })
}
