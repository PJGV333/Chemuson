//! Recorridos: quién llega a quién, por dónde y a qué distancia.
//!
//! Todo lo de aquí es **topológico**: sale de la conectividad y de lo que se
//! declaró, sin elegir modelo químico y sin mirar el papel. Los recorridos
//! se pueden filtrar por criterios químicos —sólo carbonos, sólo enlaces de
//! anillo, alcance máximo— y el filtro va aparte del algoritmo, que es
//! siempre el mismo.

use std::collections::VecDeque;

use crate::graph::Molecule;

/// Una condición sobre un átomo o sobre un enlace de la foto.
pub type Test<'a> = &'a dyn Fn(&Molecule, usize) -> bool;

/// Por dónde se puede pasar. Lo que no se dice, se permite.
#[derive(Clone, Default)]
pub struct Walk<'a> {
    /// Qué átomos se pueden pisar.
    pub atom: Option<Test<'a>>,
    /// Qué enlaces se pueden cruzar.
    pub bond: Option<Test<'a>>,
    /// Cuántos enlaces como mucho desde el principio. `None`, sin límite.
    pub reach: Option<u32>,
}

impl<'a> Walk<'a> {
    pub fn anywhere() -> Self {
        Self::default()
    }

    pub fn atoms(mut self, test: Test<'a>) -> Self {
        self.atom = Some(test);
        self
    }

    pub fn bonds(mut self, test: Test<'a>) -> Self {
        self.bond = Some(test);
        self
    }

    pub fn within(mut self, bonds: u32) -> Self {
        self.reach = Some(bonds);
        self
    }

    fn allows_atom(&self, m: &Molecule, atom: usize) -> bool {
        self.atom.is_none_or(|test| test(m, atom))
    }

    fn allows_bond(&self, m: &Molecule, bond: usize) -> bool {
        self.bond.is_none_or(|test| test(m, bond))
    }
}

/// Distancias en número de enlaces desde cada semilla. `None` donde no se
/// llega: **no alcanzable no es distancia cero**, y por eso no se devuelve
/// un número.
pub fn distances(m: &Molecule, seeds: &[usize], walk: &Walk) -> Vec<Option<u32>> {
    let mut found: Vec<Option<u32>> = vec![None; m.atom_count()];
    let mut queue: VecDeque<usize> = VecDeque::new();
    for seed in seeds {
        if *seed < m.atom_count() && walk.allows_atom(m, *seed) && found[*seed].is_none() {
            found[*seed] = Some(0);
            queue.push_back(*seed);
        }
    }
    while let Some(atom) = queue.pop_front() {
        let step = found[atom].unwrap_or(0);
        if walk.reach.is_some_and(|limit| step >= limit) {
            continue;
        }
        for next in m.neighbors(atom) {
            if found[next.atom].is_some()
                || !walk.allows_bond(m, next.bond)
                || !walk.allows_atom(m, next.atom)
            {
                continue;
            }
            found[next.atom] = Some(step + 1);
            queue.push_back(next.atom);
        }
    }
    found
}

/// Camino más corto entre dos átomos, con los átomos por los que pasa. El
/// primero es `from` y el último `to`.
pub fn shortest_path(m: &Molecule, from: usize, to: usize, walk: &Walk) -> Option<Vec<usize>> {
    if from >= m.atom_count() || to >= m.atom_count() || !walk.allows_atom(m, from) {
        return None;
    }
    if from == to {
        return Some(vec![from]);
    }
    let mut previous: Vec<Option<usize>> = vec![None; m.atom_count()];
    let mut seen = vec![false; m.atom_count()];
    let mut queue = VecDeque::from([(from, 0u32)]);
    seen[from] = true;
    while let Some((atom, step)) = queue.pop_front() {
        if walk.reach.is_some_and(|limit| step >= limit) {
            continue;
        }
        for next in m.neighbors(atom) {
            if seen[next.atom] || !walk.allows_bond(m, next.bond) || !walk.allows_atom(m, next.atom) {
                continue;
            }
            seen[next.atom] = true;
            previous[next.atom] = Some(atom);
            if next.atom == to {
                let mut path = vec![to];
                let mut current = to;
                while let Some(before) = previous[current] {
                    path.push(before);
                    current = before;
                }
                path.reverse();
                return Some(path);
            }
            queue.push_back((next.atom, step + 1));
        }
    }
    None
}

/// Capas alrededor de unas semillas: la capa 0 son las semillas, la 1 sus
/// vecinos, y así. Es el entorno atómico por capas que piden la simetría y
/// el reconocimiento de motivos.
pub fn shells(m: &Molecule, seeds: &[usize], depth: u32, walk: &Walk) -> Vec<Vec<usize>> {
    let reach = Walk { reach: Some(depth), ..walk.clone() };
    let found = distances(m, seeds, &reach);
    let mut layers: Vec<Vec<usize>> = vec![Vec::new(); depth as usize + 1];
    for (atom, step) in found.iter().enumerate() {
        if let Some(step) = step {
            layers[*step as usize].push(atom);
        }
    }
    layers
}

/// Las componentes conexas, cada una con sus átomos en orden.
pub fn components(m: &Molecule) -> Vec<Vec<usize>> {
    let mut seen = vec![false; m.atom_count()];
    let mut pieces = Vec::new();
    for start in 0..m.atom_count() {
        if seen[start] {
            continue;
        }
        let mut piece = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(atom) = stack.pop() {
            piece.push(atom);
            for next in m.neighbors(atom) {
                if !seen[next.atom] {
                    seen[next.atom] = true;
                    stack.push(next.atom);
                }
            }
        }
        piece.sort_unstable();
        pieces.push(piece);
    }
    pieces
}

/// Cuántos trozos independientes hay.
pub fn component_count(m: &Molecule) -> usize {
    components(m).len()
}

/// A qué componente pertenece cada átomo.
pub fn component_of(m: &Molecule) -> Vec<usize> {
    let mut label = vec![0usize; m.atom_count()];
    for (number, piece) in components(m).iter().enumerate() {
        for atom in piece {
            label[*atom] = number;
        }
    }
    label
}

/// Resultado de la descomposición biconexa: lo que hace falta para hablar
/// de anillos, de puentes y de lo que cuelga.
#[derive(Debug, Clone, Default)]
pub struct Blocks {
    /// Para cada enlace, si al quitarlo la molécula se parte en dos. Un
    /// puente **no puede** estar en ningún ciclo, y eso es un teorema, no
    /// una heurística: así se sabe lo que está en un anillo en una sola
    /// pasada.
    pub bridge: Vec<bool>,
    /// Átomos cuya desaparición parte su componente.
    pub articulation: Vec<usize>,
    /// Bloques: cada uno, los enlaces de una componente biconexa. Un bloque
    /// con un solo enlace es un puente; con más, un sistema de anillos.
    pub blocks: Vec<Vec<usize>>,
    /// A qué bloque pertenece cada enlace.
    pub block_of: Vec<usize>,
}

/// Puentes, puntos de articulación y bloques, de una sola pasada
/// (Hopcroft–Tarjan, escrito sin recursión para que una cadena larga no
/// reviente la pila).
pub fn blocks(m: &Molecule) -> Blocks {
    let n = m.atom_count();
    let mut depth: Vec<Option<u32>> = vec![None; n];
    let mut low: Vec<u32> = vec![0; n];
    let mut parent_bond: Vec<Option<usize>> = vec![None; n];
    let mut bridge = vec![false; m.bond_count()];
    let mut articulation: Vec<usize> = Vec::new();
    let mut blocks: Vec<Vec<usize>> = Vec::new();
    let mut block_of = vec![usize::MAX; m.bond_count()];
    let mut stack_of_bonds: Vec<usize> = Vec::new();
    let mut timer = 0u32;

    for root in 0..n {
        if depth[root].is_some() {
            continue;
        }
        let mut roots_children = 0;
        // Pila explícita: (átomo, cuántos vecinos ya miró).
        let mut stack: Vec<(usize, usize)> = vec![(root, 0)];
        depth[root] = Some(timer);
        low[root] = timer;
        timer += 1;
        while let Some((atom, seen)) = stack.pop() {
            let neighbors = m.neighbors(atom);
            if seen < neighbors.len() {
                stack.push((atom, seen + 1));
                let next = neighbors[seen];
                if parent_bond[atom] == Some(next.bond) {
                    continue;
                }
                match depth[next.atom] {
                    Some(when) => {
                        if when < depth[atom].unwrap_or(0) {
                            // Arista hacia atrás: cierra un ciclo.
                            stack_of_bonds.push(next.bond);
                            low[atom] = low[atom].min(when);
                        }
                    }
                    None => {
                        stack_of_bonds.push(next.bond);
                        parent_bond[next.atom] = Some(next.bond);
                        depth[next.atom] = Some(timer);
                        low[next.atom] = timer;
                        timer += 1;
                        if atom == root {
                            roots_children += 1;
                        }
                        stack.push((next.atom, 0));
                    }
                }
                continue;
            }
            // Ya se miraron todos los vecinos: se vuelve al padre.
            let Some(bond) = parent_bond[atom] else { continue };
            let father = m.other(bond, atom);
            low[father] = low[father].min(low[atom]);
            if low[atom] > depth[father].unwrap_or(0) {
                bridge[bond] = true;
            }
            if low[atom] >= depth[father].unwrap_or(0) {
                // Se cierra un bloque: los enlaces apilados hasta éste.
                let mut group = Vec::new();
                while let Some(top) = stack_of_bonds.pop() {
                    group.push(top);
                    if top == bond {
                        break;
                    }
                }
                for edge in &group {
                    block_of[*edge] = blocks.len();
                }
                blocks.push(group);
                if father != root {
                    articulation.push(father);
                }
            }
        }
        if roots_children > 1 {
            articulation.push(root);
        }
    }
    articulation.sort_unstable();
    articulation.dedup();
    for group in &mut blocks {
        group.sort_unstable();
    }
    Blocks { bridge, articulation, blocks, block_of }
}

/// Enlaces que no son puente: los que están en algún ciclo.
pub fn ring_bonds(m: &Molecule) -> Vec<bool> {
    blocks(m).bridge.iter().map(|is_bridge| !is_bridge).collect()
}

/// Átomos que están en algún ciclo.
pub fn ring_atoms(m: &Molecule) -> Vec<bool> {
    let in_ring = ring_bonds(m);
    let mut flags = vec![false; m.atom_count()];
    for (bond, yes) in in_ring.iter().enumerate() {
        if *yes {
            let (a, b) = m.ends(bond);
            flags[a] = true;
            flags[b] = true;
        }
    }
    flags
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::{benzene, chain, coronene, naphthalene, ring, spiro, two_pieces};

    #[test]
    fn distances_along_a_chain_and_what_is_out_of_reach() {
        let m = chain(&["C", "C", "C", "O"]);
        let far = distances(&m, &[0], &Walk::anywhere());
        assert_eq!(far, vec![Some(0), Some(1), Some(2), Some(3)]);
        let near = distances(&m, &[0], &Walk::anywhere().within(2));
        assert_eq!(near, vec![Some(0), Some(1), Some(2), None], "lo que no se alcanza no es cero");
    }

    #[test]
    fn two_pieces_do_not_reach_each_other() {
        let m = two_pieces();
        let pieces = components(&m);
        assert_eq!(pieces.len(), 2);
        assert_eq!((pieces[0].len(), pieces[1].len()), (6, 3));
        let from_benzene = distances(&m, &[pieces[0][0]], &Walk::anywhere());
        assert!(pieces[1].iter().all(|atom| from_benzene[*atom].is_none()));
    }

    #[test]
    fn a_walk_can_be_told_where_not_to_go() {
        // Cadena C-C-O-C: prohibido pisar el oxígeno.
        let m = chain(&["C", "C", "O", "C"]);
        let only_carbon = |m: &Molecule, atom: usize| m.atom(atom).element == "C";
        let found = distances(&m, &[0], &Walk::anywhere().atoms(&only_carbon));
        assert_eq!(found, vec![Some(0), Some(1), None, None]);
    }

    #[test]
    fn the_path_is_recoverable() {
        let m = ring(6);
        let path = shortest_path(&m, 0, 3, &Walk::anywhere()).expect("hay camino");
        assert_eq!(path.len(), 4, "por el anillo hay tres enlaces");
        assert_eq!((path[0], path[3]), (0, 3));
        for pair in path.windows(2) {
            assert!(m.bond_between(pair[0], pair[1]).is_some());
        }
    }

    #[test]
    fn shells_around_an_atom() {
        let m = naphthalene();
        let layers = shells(&m, &[0], 2, &Walk::anywhere());
        assert_eq!(layers[0], vec![0]);
        assert_eq!(layers[1].len(), m.degree(0));
        assert!(!layers[2].is_empty());
    }

    #[test]
    fn bridges_are_what_is_not_in_a_ring() {
        // Un anillo con una cola: los del anillo no son puente; la cola sí.
        let m = crate::examples::skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7)]);
        let found = blocks(&m);
        let tail = m.bond_index_of(106).expect("la cola");
        assert!(found.bridge[tail], "la cola es un puente");
        assert_eq!(found.bridge.iter().filter(|b| **b).count(), 1);
        assert_eq!(found.articulation, vec![0], "el átomo que une la cola al anillo");
        assert_eq!(ring_bonds(&m).iter().filter(|r| **r).count(), 6);
    }

    #[test]
    fn a_spiro_atom_is_an_articulation_point() {
        let m = spiro();
        let found = blocks(&m);
        assert!(found.bridge.iter().all(|b| !b), "en espiro no hay puentes");
        assert_eq!(found.articulation.len(), 1, "el carbono espiránico");
        assert_eq!(found.blocks.len(), 2, "dos bloques, uno por anillo");
    }

    #[test]
    fn a_fused_system_is_a_single_block() {
        for m in [benzene(), naphthalene(), coronene()] {
            let found = blocks(&m);
            assert_eq!(found.blocks.len(), 1, "los fusionados son un solo bloque");
            assert!(found.articulation.is_empty());
            assert!(ring_atoms(&m).iter().all(|yes| *yes));
        }
    }

    #[test]
    fn a_long_chain_does_not_blow_the_stack() {
        let elements = vec!["C"; 20_000];
        let m = chain(&elements);
        let found = blocks(&m);
        assert!(found.bridge.iter().all(|b| *b), "en una cadena todo es puente");
        assert_eq!(found.articulation.len(), 19_998);
    }
}
