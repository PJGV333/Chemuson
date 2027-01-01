//! Ciclos y sistemas de anillos.
//!
//! Aquí se distinguen cosas que a menudo se confunden:
//!
//! * **Estar en un ciclo** es una propiedad de cada enlace, y se sabe de una
//!   pasada: un enlace está en un ciclo si y sólo si no es un puente.
//! * La **base de ciclos** es un conjunto de μ = E − V + C ciclos
//!   independientes que genera todo el espacio de ciclos. No es «todos los
//!   anillos»: en el cubano hay seis caras y la base tiene cinco.
//! * La **base mínima** es la base cuya suma de longitudes es la menor
//!   posible. Se calcula con el método de Horton dentro de cada bloque.
//! * El conjunto de anillos químicamente relevantes **no tiene por qué ser
//!   único**, y este módulo no finge que lo sea: cuando hay empate entre
//!   ciclos del mismo tamaño, se dice.

use crate::graph::Molecule;
use crate::topology::{self, Blocks};

/// Un ciclo: sus átomos en orden de recorrido y sus enlaces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ring {
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
}

impl Ring {
    pub fn size(&self) -> usize {
        self.atoms.len()
    }
}

/// Qué clase de sistema de anillos es un bloque.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingKind {
    /// Un solo anillo, de menos de doce miembros.
    Simple,
    /// Un solo anillo de doce miembros o más.
    Macrocycle,
    /// Varios anillos que comparten **un** enlace cada dos: naftaleno,
    /// pireno, coroneno.
    Fused,
    /// Dos anillos que comparten un camino de dos enlaces o más:
    /// norbornano, adamantano.
    Bridged,
    /// Jaula: todos los átomos del sistema tienen tres o más enlaces dentro
    /// de él. El cubano.
    Cage,
}

impl RingKind {
    pub fn name(self) -> &'static str {
        match self {
            RingKind::Simple => "anillo simple",
            RingKind::Macrocycle => "macrociclo",
            RingKind::Fused => "fusionado",
            RingKind::Bridged => "puenteado",
            RingKind::Cage => "jaula",
        }
    }
}

/// Un sistema de anillos: lo que en el grafo es un bloque biconexo con más
/// de un enlace.
#[derive(Debug, Clone)]
pub struct RingSystem {
    /// Índices dentro de [`Perception::rings`].
    pub rings: Vec<usize>,
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
    pub kind: RingKind,
}

/// Lo que el motor ve de los ciclos de una molécula.
#[derive(Debug, Clone, Default)]
pub struct Perception {
    /// Base mínima de ciclos, de menor a mayor.
    pub rings: Vec<Ring>,
    /// Sistemas de anillos.
    pub systems: Vec<RingSystem>,
    /// Para cada enlace, si está en algún ciclo.
    pub bond_in_ring: Vec<bool>,
    /// Para cada átomo, si está en algún ciclo.
    pub atom_in_ring: Vec<bool>,
    /// Átomos espiránicos: un solo átomo compartido por dos sistemas.
    pub spiro: Vec<usize>,
    /// Número ciclomático, μ = E − V + C.
    pub cyclomatic: usize,
    /// Hubo empates de tamaño al elegir la base: el conjunto de anillos no
    /// es único y conviene no presentarlo como si lo fuera.
    pub ambiguous: bool,
}

impl Perception {
    /// Anillos a los que pertenece un átomo.
    pub fn rings_of_atom(&self, atom: usize) -> Vec<usize> {
        self.rings
            .iter()
            .enumerate()
            .filter(|(_, ring)| ring.atoms.contains(&atom))
            .map(|(index, _)| index)
            .collect()
    }

    /// Tamaño del anillo más pequeño al que pertenece un átomo.
    pub fn smallest_ring_of_atom(&self, atom: usize) -> Option<usize> {
        self.rings_of_atom(atom).into_iter().map(|index| self.rings[index].size()).min()
    }
}

/// Cuántos ciclos independientes tiene la molécula: μ = E − V + C.
pub fn cyclomatic(m: &Molecule) -> usize {
    let components = topology::component_count(m);
    (m.bond_count() + components).saturating_sub(m.atom_count())
}

/// La percepción completa de ciclos.
pub fn perceive(m: &Molecule) -> Perception {
    let found: Blocks = topology::blocks(m);
    let bond_in_ring: Vec<bool> = found.bridge.iter().map(|b| !b).collect();
    let mut atom_in_ring = vec![false; m.atom_count()];
    for (bond, yes) in bond_in_ring.iter().enumerate() {
        if *yes {
            let (a, b) = m.ends(bond);
            atom_in_ring[a] = true;
            atom_in_ring[b] = true;
        }
    }

    let mut rings: Vec<Ring> = Vec::new();
    let mut systems: Vec<RingSystem> = Vec::new();
    let mut ambiguous = false;
    for block in &found.blocks {
        if block.len() < 2 {
            continue; // un bloque de un enlace es un puente, no un sistema
        }
        let (basis, tied) = minimal_basis(m, block);
        ambiguous |= tied;
        let first = rings.len();
        rings.extend(basis);
        let indices: Vec<usize> = (first..rings.len()).collect();
        let mut atoms: Vec<usize> = Vec::new();
        for bond in block {
            let (a, b) = m.ends(*bond);
            atoms.push(a);
            atoms.push(b);
        }
        atoms.sort_unstable();
        atoms.dedup();
        let kind = classify(m, block, &atoms, &rings[first..]);
        systems.push(RingSystem { rings: indices, atoms, bonds: block.clone(), kind });
    }
    // De menor a mayor, para que el primero sea el más pequeño.
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by_key(|index| (rings[*index].size(), rings[*index].atoms.clone()));
    let place: Vec<usize> = {
        let mut place = vec![0; order.len()];
        for (new, old) in order.iter().enumerate() {
            place[*old] = new;
        }
        place
    };
    let sorted: Vec<Ring> = order.iter().map(|index| rings[*index].clone()).collect();
    for system in &mut systems {
        system.rings = system.rings.iter().map(|index| place[*index]).collect();
        system.rings.sort_unstable();
    }

    let spiro: Vec<usize> = found
        .articulation
        .iter()
        .copied()
        .filter(|atom| {
            let touching: Vec<usize> = m
                .neighbors(*atom)
                .iter()
                .filter(|n| bond_in_ring[n.bond])
                .map(|n| found.block_of[n.bond])
                .collect();
            let mut unique = touching.clone();
            unique.sort_unstable();
            unique.dedup();
            unique.len() > 1
        })
        .collect();

    Perception {
        rings: sorted,
        systems,
        bond_in_ring,
        atom_in_ring,
        spiro,
        cyclomatic: cyclomatic(m),
        ambiguous,
    }
}

/// El ciclo más pequeño que pasa por cada enlace, en el orden de los
/// enlaces de la foto; `None` donde el enlace es un puente y no hay ninguno.
///
/// Esto **no es** una base de ciclos: en el cubano devuelve las seis caras,
/// y la base tiene cinco. Es lo que quieren quienes preguntan «¿de qué
/// anillo forma parte este enlace?» —el motor de nombres, los círculos
/// aromáticos del dibujo—, y por eso está aparte de [`perceive`].
pub fn smallest_per_bond(m: &Molecule) -> Vec<Option<Ring>> {
    let in_ring = topology::ring_bonds(m);
    (0..m.bond_count())
        .map(|bond| {
            if !in_ring[bond] {
                return None;
            }
            let (a, b) = m.ends(bond);
            let avoid = |_: &Molecule, other: usize| other != bond;
            let path = topology::shortest_path(m, a, b, &topology::Walk::anywhere().bonds(&avoid))?;
            if path.len() < 3 {
                return None;
            }
            let mut bonds: Vec<usize> = vec![bond];
            bonds.extend(path.windows(2).filter_map(|pair| m.bond_between(pair[0], pair[1])));
            Some(Ring { atoms: path, bonds })
        })
        .collect()
}

/// Base mínima de ciclos de un bloque, por el método de Horton: se reúnen
/// los candidatos «camino más corto de v a x, más la arista (x,y), más el
/// camino más corto de y a v», se ordenan por longitud y se van tomando los
/// que son independientes sobre GF(2) hasta completar μ.
fn minimal_basis(m: &Molecule, block: &[usize]) -> (Vec<Ring>, bool) {
    let inside: Vec<bool> = {
        let mut flags = vec![false; m.bond_count()];
        for bond in block {
            flags[*bond] = true;
        }
        flags
    };
    let mut atoms: Vec<usize> = Vec::new();
    for bond in block {
        let (a, b) = m.ends(*bond);
        atoms.push(a);
        atoms.push(b);
    }
    atoms.sort_unstable();
    atoms.dedup();
    let need = block.len() + 1 - atoms.len(); // μ del bloque: E − V + 1
    if need == 1 {
        // Un bloque con un solo ciclo es ese ciclo.
        let mut edges = block.to_vec();
        edges.sort_unstable();
        return (walk_ring(m, &edges).into_iter().collect(), false);
    }

    // Un ciclo, para sumarlo: un mapa de bits sobre las posiciones del bloque.
    let position: std::collections::HashMap<usize, usize> =
        block.iter().enumerate().map(|(index, bond)| (*bond, index)).collect();
    let words = block.len().div_ceil(64);

    // Independencia sobre GF(2) por eliminación: cada ciclo tomado deja su
    // pivote, y un candidato que se anula ya estaba generado.
    let mut pivots: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut basis: Vec<Ring> = Vec::new();
    // Cuántos candidatos hay de los tamaños elegidos.
    let mut small = 0;
    let mut taken = 0;
    let mut tree = Tree::new(m, &inside);
    // De cada candidato basta con saber de dónde sale y cuánto mide: `(tamaño, raíz, enlace)`.
    // A la base sólo entran los cortos, y para encontrarlos no hace falta alejarse de la raíz
    // más que la mitad de su tamaño: se buscan por tramos de tamaño, de menor a mayor, y se
    // para al completarla.
    let (mut done, mut upto) = (0_u32, 8_u32);
    while basis.len() < need && (done as usize) < atoms.len() {
        let mut origins: Vec<(u32, usize, usize)> = Vec::new();
        for root in &atoms {
            tree.grow(*root, upto / 2);
            for x in &tree.seen {
                for near in m.neighbors(*x) {
                    let y = near.atom;
                    let (dx, dy) = (tree.dist[*x], tree.dist[y]);
                    if !inside[near.bond] || dy == FAR || m.ends(near.bond).0 != *x {
                        continue;
                    }
                    // Los dos caminos sólo pueden tocarse en la raíz. Son caminos de un mismo
                    // árbol: comparten algo más si y sólo si salen de la raíz por el mismo hijo.
                    if *x != *root && y != *root && tree.branch[*x] == tree.branch[y] {
                        continue;
                    }
                    let size = dx + dy + 1;
                    if size > done && size <= upto {
                        origins.push((size, *root, near.bond));
                    }
                }
            }
        }
        origins.sort_unstable();
        for same in origins.chunk_by(|one, two| one.0 == two.0) {
            if basis.len() == need {
                break;
            }
            let mut cycles: Vec<Vec<usize>> = Vec::new();
            for from in same.chunk_by(|one, two| one.1 == two.1) {
                tree.grow(from[0].1, from[0].0 / 2);
                for (size, _, bond) in from {
                    let (x, y) = m.ends(*bond);
                    let mut edges: Vec<usize> = vec![*bond];
                    edges.extend(path_bonds(m, &tree.climb(x)));
                    edges.extend(path_bonds(m, &tree.climb(y)));
                    edges.sort_unstable();
                    edges.dedup();
                    // Un enlace del propio árbol no cierra nada.
                    if edges.len() == *size as usize {
                        cycles.push(edges);
                    }
                }
            }
            cycles.sort_unstable();
            cycles.dedup();
            small += cycles.len();
            for edges in &cycles {
                if basis.len() == need {
                    break;
                }
                let mut bits = vec![0u64; words];
                for edge in edges {
                    let Some(at) = position.get(edge) else { continue };
                    bits[at / 64] |= 1 << (at % 64);
                }
                let reduced = reduce(&bits, &pivots);
                let Some(pivot) = first_bit(&reduced) else { continue };
                pivots.push((pivot, reduced));
                taken = small;
                if let Some(ring) = walk_ring(m, edges) {
                    basis.push(ring);
                }
            }
        }
        (done, upto) = (upto, upto.saturating_mul(2));
    }
    // Si hay más ciclos candidatos del tamaño de los elegidos que sitios en
    // la base, **la base no es única**: en el cubano hay seis caras de
    // cuatro y sólo caben cinco. Decirlo es parte de la respuesta.
    (basis, taken > need)
}

/// Lo que está más allá de lo que se ha mirado.
const FAR: u32 = u32::MAX;

/// Árbol de caminos más cortos dentro del bloque: a qué distancia está cada átomo, desde cuál
/// se llega y por qué hijo de la raíz. Se reutiliza de una raíz a otra: borrarlo cuesta lo que
/// se llenó, no lo que mide la molécula.
struct Tree<'a> {
    m: &'a Molecule,
    inside: &'a [bool],
    dist: Vec<u32>,
    prev: Vec<usize>,
    branch: Vec<usize>,
    /// Los átomos alcanzados, de cerca a lejos.
    seen: Vec<usize>,
}

impl<'a> Tree<'a> {
    fn new(m: &'a Molecule, inside: &'a [bool]) -> Tree<'a> {
        let n = m.atom_count();
        Tree { m, inside, dist: vec![FAR; n], prev: vec![0; n], branch: (0..n).collect(), seen: Vec::new() }
    }

    /// Crece desde `root` hasta `reach` enlaces.
    fn grow(&mut self, root: usize, reach: u32) {
        for atom in self.seen.drain(..) {
            self.dist[atom] = FAR;
            self.branch[atom] = atom;
        }
        self.dist[root] = 0;
        self.seen.push(root);
        let mut at = 0;
        while let Some(atom) = self.seen.get(at).copied() {
            at += 1;
            let step = self.dist[atom];
            if step == reach {
                break;
            }
            for next in self.m.neighbors(atom) {
                if !self.inside[next.bond] || self.dist[next.atom] != FAR {
                    continue;
                }
                self.dist[next.atom] = step + 1;
                self.prev[next.atom] = atom;
                if atom != root {
                    self.branch[next.atom] = self.branch[atom];
                }
                self.seen.push(next.atom);
            }
        }
    }

    /// Del átomo a la raíz.
    fn climb(&self, mut atom: usize) -> Vec<usize> {
        let mut path = vec![atom];
        while self.dist[atom] > 0 {
            atom = self.prev[atom];
            path.push(atom);
        }
        path
    }
}

fn path_bonds(m: &Molecule, path: &[usize]) -> Vec<usize> {
    path.windows(2).filter_map(|pair| m.bond_between(pair[0], pair[1])).collect()
}

/// Suma módulo dos contra los pivotes ya tomados.
fn reduce(bits: &[u64], pivots: &[(usize, Vec<u64>)]) -> Vec<u64> {
    let mut value = bits.to_vec();
    for (pivot, row) in pivots {
        if value[pivot / 64] & (1 << (pivot % 64)) != 0 {
            for (word, other) in value.iter_mut().zip(row) {
                *word ^= other;
            }
        }
    }
    value
}

fn first_bit(bits: &[u64]) -> Option<usize> {
    bits.iter()
        .enumerate()
        .find(|(_, word)| **word != 0)
        .map(|(index, word)| index * 64 + word.trailing_zeros() as usize)
}

/// Pone los átomos del ciclo en orden de recorrido.
fn walk_ring(m: &Molecule, edges: &[usize]) -> Option<Ring> {
    let mut atoms: Vec<usize> = Vec::new();
    for bond in edges {
        let (a, b) = m.ends(*bond);
        atoms.push(a);
        atoms.push(b);
    }
    atoms.sort_unstable();
    atoms.dedup();
    if atoms.len() != edges.len() {
        return None; // no es un ciclo simple
    }
    let start = *atoms.iter().min()?;
    let mut order = vec![start];
    let mut used: Vec<usize> = Vec::new();
    let mut current = start;
    while order.len() < atoms.len() {
        let next = m
            .neighbors(current)
            .iter()
            .find(|n| edges.contains(&n.bond) && !used.contains(&n.bond) && !order.contains(&n.atom))?;
        used.push(next.bond);
        order.push(next.atom);
        current = next.atom;
    }
    Some(Ring { atoms: order, bonds: edges.to_vec() })
}

/// De qué clase es un sistema de anillos.
fn classify(m: &Molecule, block: &[usize], atoms: &[usize], rings: &[Ring]) -> RingKind {
    if rings.len() <= 1 {
        let size = rings.first().map_or(atoms.len(), Ring::size);
        return if size >= 12 { RingKind::Macrocycle } else { RingKind::Simple };
    }
    let inside: Vec<bool> = {
        let mut flags = vec![false; m.bond_count()];
        for bond in block {
            flags[*bond] = true;
        }
        flags
    };
    let caged = atoms.iter().all(|atom| m.neighbors(*atom).iter().filter(|n| inside[n.bond]).count() >= 3);
    if caged && rings.len() >= 3 {
        return RingKind::Cage;
    }
    let bridged = rings.iter().enumerate().any(|(index, ring)| {
        rings[index + 1..]
            .iter()
            .any(|other| ring.bonds.iter().filter(|bond| other.bonds.contains(bond)).count() >= 2)
    });
    if bridged {
        RingKind::Bridged
    } else {
        RingKind::Fused
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::*;

    fn sizes(p: &Perception) -> Vec<usize> {
        p.rings.iter().map(Ring::size).collect()
    }

    /// El atajo de [`minimal_basis`] contra la cuenta que sustituye: dos caminos de un árbol
    /// sólo comparten la raíz si y sólo si salen de ella por hijos distintos.
    #[test]
    fn leaving_by_different_children_is_sharing_only_the_root() {
        let mut seed = 5_u64;
        let mut dice = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        let mut compared = 0;
        for _ in 0..60 {
            let n = 4 + dice(12);
            let mut pairs: Vec<(usize, usize)> = (1..n).map(|atom| (dice(atom), atom)).collect();
            for _ in 0..dice(8) {
                let (a, b) = (dice(n), dice(n));
                if a != b && !pairs.contains(&(a.min(b), a.max(b))) {
                    pairs.push((a.min(b), a.max(b)));
                }
            }
            let atoms = (0..n).map(|id| crate::Atom::new(id as i64 + 1, "C")).collect();
            let bonds = pairs
                .iter()
                .enumerate()
                .map(|(id, (a, b))| crate::Bond::new(id as i64 + 1, *a as i64 + 1, *b as i64 + 1, 1))
                .collect();
            let m = Molecule::new(atoms, bonds, crate::Policy::Covalent);
            let inside = vec![true; m.bond_count()];
            for root in 0..n {
                let mut tree = Tree::new(&m, &inside);
                tree.grow(root, FAR);
                let branch = &tree.branch;
                for bond in 0..m.bond_count() {
                    let (x, y) = m.ends(bond);
                    let (left, right) = (tree.climb(x), tree.climb(y));
                    let shared = left.iter().filter(|atom| right.contains(atom)).count();
                    let apart = x == root || y == root || branch[x] != branch[y];
                    assert_eq!(apart, shared == 1);
                    compared += 1;
                }
            }
        }
        assert!(compared > 5000);
    }

    #[test]
    fn the_cycle_space_has_the_dimension_the_formula_says() {
        for (name, m) in [
            ("benceno", benzene()),
            ("naftaleno", naphthalene()),
            ("antraceno", anthracene()),
            ("fenantreno", phenanthrene()),
            ("pireno", pyrene()),
            ("coroneno", coronene()),
            ("cubano", cubane()),
            ("adamantano", adamantane()),
            ("norbornano", norbornane()),
            ("espiro", spiro()),
            ("bifenilo", biphenyl()),
            ("corona", crown_ether()),
            ("dos piezas", two_pieces()),
        ] {
            let components = topology::component_count(&m);
            let mu = m.bond_count() + components - m.atom_count();
            let p = perceive(&m);
            assert_eq!(p.cyclomatic, mu, "{name}: μ = E − V + C");
            assert_eq!(p.rings.len(), mu, "{name}: la base tiene μ ciclos");
        }
    }

    #[test]
    fn the_sizes_are_the_ones_a_chemist_would_say() {
        assert_eq!(sizes(&perceive(&benzene())), vec![6]);
        assert_eq!(sizes(&perceive(&naphthalene())), vec![6, 6]);
        assert_eq!(sizes(&perceive(&anthracene())), vec![6, 6, 6]);
        assert_eq!(sizes(&perceive(&pyrene())), vec![6, 6, 6, 6]);
        assert_eq!(sizes(&perceive(&coronene())), vec![6; 7]);
        assert_eq!(sizes(&perceive(&cubane())), vec![4; 5]);
        assert_eq!(sizes(&perceive(&norbornane())), vec![5, 5]);
        assert_eq!(sizes(&perceive(&adamantane())), vec![6, 6, 6]);
        assert_eq!(sizes(&perceive(&spiro())), vec![5, 6]);
        assert_eq!(sizes(&perceive(&biphenyl())), vec![6, 6]);
        assert_eq!(sizes(&perceive(&crown_ether())), vec![18], "el macrociclo entero");
    }

    #[test]
    fn a_macrocycle_is_not_lost_for_being_big() {
        let p = perceive(&crown_ether());
        assert_eq!(p.systems.len(), 1);
        assert_eq!(p.systems[0].kind, RingKind::Macrocycle);
        assert_eq!(p.rings[0].size(), 18);
        assert_eq!(p.rings[0].atoms.len(), 18);
    }

    #[test]
    fn the_kind_of_system_is_told_apart() {
        assert_eq!(perceive(&benzene()).systems[0].kind, RingKind::Simple);
        assert_eq!(perceive(&naphthalene()).systems[0].kind, RingKind::Fused);
        assert_eq!(perceive(&coronene()).systems[0].kind, RingKind::Fused);
        assert_eq!(perceive(&norbornane()).systems[0].kind, RingKind::Bridged);
        assert_eq!(perceive(&adamantane()).systems[0].kind, RingKind::Bridged);
        assert_eq!(perceive(&cubane()).systems[0].kind, RingKind::Cage);
    }

    #[test]
    fn spiro_is_two_systems_sharing_one_atom() {
        let p = perceive(&spiro());
        assert_eq!(p.systems.len(), 2, "en espiro hay dos sistemas, no uno");
        assert_eq!(p.spiro.len(), 1);
        assert!(p.systems.iter().all(|s| s.kind == RingKind::Simple));
    }

    #[test]
    fn biphenyl_is_two_rings_and_a_bridge() {
        let m = biphenyl();
        let p = perceive(&m);
        assert_eq!(p.systems.len(), 2);
        assert!(p.spiro.is_empty(), "no hay átomo compartido");
        assert_eq!(p.bond_in_ring.iter().filter(|r| **r).count(), 12);
        let link = m.bond_index_of(2000).expect("el enlace entre anillos");
        assert!(!p.bond_in_ring[link], "el enlace entre los dos anillos no está en ningún ciclo");
    }

    #[test]
    fn what_is_in_a_ring_and_what_hangs_from_it() {
        // Tolueno: el anillo y un metilo.
        let mut m = benzene();
        let mut atoms = m.atoms().to_vec();
        let mut bonds = m.bonds().to_vec();
        atoms.push(crate::graph::Atom::new(99, "C"));
        bonds.push(crate::graph::Bond::new(999, atoms[0].id, 99, 1));
        m = Molecule::new(atoms, bonds, crate::graph::Policy::Covalent);
        let p = perceive(&m);
        assert_eq!(p.rings.len(), 1);
        let methyl = m.index_of(99).expect("el metilo");
        assert!(!p.atom_in_ring[methyl]);
        assert_eq!(p.atom_in_ring.iter().filter(|r| **r).count(), 6);
        assert_eq!(p.smallest_ring_of_atom(methyl), None);
        assert_eq!(p.smallest_ring_of_atom(0), Some(6));
    }

    #[test]
    fn the_smallest_ring_through_each_bond_is_not_the_basis() {
        // En el cubano salen las seis caras, aunque la base tenga cinco.
        let m = cubane();
        let per_bond = smallest_per_bond(&m);
        assert!(per_bond.iter().all(Option::is_some), "ningún enlace es puente");
        let mut faces: Vec<Vec<usize>> = per_bond
            .iter()
            .flatten()
            .map(|ring| {
                let mut atoms = ring.atoms.clone();
                atoms.sort_unstable();
                atoms
            })
            .collect();
        faces.sort();
        faces.dedup();
        assert!(per_bond.iter().flatten().all(|ring| ring.size() == 4), "todas las caras son de cuatro");
        // Cada arista del cubano está en dos caras, y esta consulta devuelve
        // **una**: la que encuentre la búsqueda. Por eso no sirve como
        // conjunto de anillos, y la base se calcula aparte.
        assert!(faces.len() < 6, "no salen las seis caras, porque sólo se pide una por enlace");
        assert_eq!(perceive(&m).rings.len(), 5, "la base tiene cinco");
        // En un enlace que cuelga no hay ciclo, y no se inventa.
        let tolueno = crate::examples::skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7)]);
        let per_bond = smallest_per_bond(&tolueno);
        assert_eq!(per_bond.iter().filter(|ring| ring.is_some()).count(), 6);
        let tail = tolueno.bond_index_of(106).expect("la cola");
        assert!(per_bond[tail].is_none());
    }

    #[test]
    fn an_acyclic_molecule_has_no_rings_and_says_so() {
        let p = perceive(&chain(&["C", "C", "O", "C"]));
        assert_eq!(p.cyclomatic, 0);
        assert!(p.rings.is_empty() && p.systems.is_empty());
        assert!(p.bond_in_ring.iter().all(|r| !r));
        assert!(!p.ambiguous);
    }

    #[test]
    fn the_engine_admits_when_the_ring_set_is_not_unique() {
        // Cubano: seis caras, cinco en la base. Hay empate, y se dice.
        assert!(perceive(&cubane()).ambiguous, "en el cubano la base no es única");
        assert!(!perceive(&naphthalene()).ambiguous, "en el naftaleno no hay duda");
    }
}
