//! Conectividad de moléculas: vecinos, componentes, caminos y ciclos.
//!
//! Los átomos se identifican por su `id`, que puede ser cualquier entero y no
//! tiene por qué ser consecutivo. Nada depende de Python ni de Qt y ningún
//! resultado depende del orden interno de una tabla hash.

use std::collections::{HashMap, HashSet, VecDeque};

pub type AtomId = i64;
pub type Edge = (AtomId, AtomId);

/// Grafo inmutable. Conserva el orden en que se recibieron los vecinos.
#[derive(Debug, Clone, Default)]
pub struct Graph {
    ids: Vec<AtomId>,
    index: HashMap<AtomId, usize>,
    neighbors: Vec<Vec<usize>>,
}

impl Graph {
    /// Grafo con los vecinos en orden creciente de `id`. Ignora lazos y repetidos.
    pub fn from_edges(edges: &[Edge]) -> Self {
        let mut ids: Vec<AtomId> = edges.iter().flat_map(|&(a, b)| [a, b]).collect();
        ids.sort_unstable();
        ids.dedup();
        let index: HashMap<_, _> = ids.iter().enumerate().map(|(i, &id)| (id, i)).collect();
        let mut neighbors = vec![Vec::new(); ids.len()];
        for (a, b) in edges {
            let (a, b) = (index[a], index[b]);
            if a != b {
                neighbors[a].push(b);
                neighbors[b].push(a);
            }
        }
        for list in &mut neighbors {
            list.sort_unstable();
            list.dedup();
        }
        Self { ids, index, neighbors }
    }

    /// Grafo con los vecinos en el orden dado, que decide los empates.
    pub fn from_neighbors(lists: &[(AtomId, Vec<AtomId>)]) -> Self {
        let mut ids: Vec<AtomId> = Vec::with_capacity(lists.len());
        let mut index = HashMap::with_capacity(lists.len());
        for id in lists.iter().map(|(id, _)| *id).chain(lists.iter().flat_map(|(_, n)| n.clone())) {
            index.entry(id).or_insert_with(|| {
                ids.push(id);
                ids.len() - 1
            });
        }
        let mut neighbors = vec![Vec::new(); ids.len()];
        for (id, list) in lists {
            neighbors[index[id]] = list.iter().map(|other| index[other]).collect();
        }
        Self { ids, index, neighbors }
    }

    pub fn len(&self) -> usize {
        self.ids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// Componentes conexas, cada una y todas ordenadas por `id`.
    pub fn components(&self) -> Vec<Vec<AtomId>> {
        let mut seen = vec![false; self.len()];
        let mut result = Vec::new();
        for start in 0..self.len() {
            if seen[start] {
                continue;
            }
            seen[start] = true;
            let mut members = vec![start];
            let mut next = 0;
            while next < members.len() {
                for &other in &self.neighbors[members[next]] {
                    if !seen[other] {
                        seen[other] = true;
                        members.push(other);
                    }
                }
                next += 1;
            }
            let mut ids: Vec<_> = members.into_iter().map(|node| self.ids[node]).collect();
            ids.sort_unstable();
            result.push(ids);
        }
        result.sort_unstable();
        result
    }

    /// Camino más corto entre los extremos de un enlace sin usar ese enlace.
    ///
    /// Búsqueda en anchura: entre caminos de igual longitud gana el primero que
    /// aparece siguiendo el orden de los vecinos.
    pub fn path_without_edge(&self, start: AtomId, end: AtomId) -> Option<Vec<AtomId>> {
        let (&start, &end) = (self.index.get(&start)?, self.index.get(&end)?);
        self.path_nodes(start, end, &mut Search::new(self.len()))
    }

    fn path_nodes(&self, start: usize, end: usize, search: &mut Search) -> Option<Vec<AtomId>> {
        search.reset(start);
        while let Some(node) = search.queue.pop_front() {
            if node == end && node != start {
                let mut path = vec![self.ids[end]];
                let mut current = end;
                while current != start {
                    current = search.parent[current];
                    path.push(self.ids[current]);
                }
                path.reverse();
                return Some(path);
            }
            for &other in &self.neighbors[node] {
                let blocked = (node == start && other == end) || (node == end && other == start);
                if !blocked && search.visit(other, node) {
                    search.queue.push_back(other);
                }
            }
        }
        None
    }

    /// Un ciclo mínimo por enlace, en el orden de `edges`; `None` si es un puente.
    pub fn cycles_for_edges(&self, edges: &[Edge]) -> Vec<Option<Vec<AtomId>>> {
        let bridges = self.bridges();
        let mut search = Search::new(self.len());
        edges
            .iter()
            .map(|edge| {
                let (&a, &b) = (self.index.get(&edge.0)?, self.index.get(&edge.1)?);
                if bridges.contains(&(a.min(b), a.max(b))) {
                    return None; // Sin alternativa: buscarla recorrería toda la molécula.
                }
                self.path_nodes(a, b, &mut search)
            })
            .collect()
    }

    /// Enlaces cuya eliminación separa la molécula, como índices ordenados.
    fn bridges(&self) -> HashSet<(usize, usize)> {
        const UNSEEN: usize = usize::MAX;
        let mut order = vec![UNSEEN; self.len()];
        let mut low = vec![0; self.len()];
        let mut count = 0;
        let mut bridges = HashSet::new();
        for root in 0..self.len() {
            if order[root] != UNSEEN {
                continue;
            }
            order[root] = count;
            low[root] = count;
            count += 1;
            // Recorrido en profundidad sin recursión: (nodo, padre, siguiente vecino).
            let mut stack = vec![(root, UNSEEN, 0)];
            while let Some(top) = stack.last_mut() {
                let (node, parent) = (top.0, top.1);
                if let Some(&other) = self.neighbors[node].get(top.2) {
                    top.2 += 1;
                    if other == parent {
                        continue;
                    }
                    if order[other] == UNSEEN {
                        order[other] = count;
                        low[other] = count;
                        count += 1;
                        stack.push((other, node, 0));
                    } else {
                        low[node] = low[node].min(order[other]);
                    }
                } else {
                    stack.pop();
                    if parent != UNSEEN {
                        low[parent] = low[parent].min(low[node]);
                        if low[node] > order[parent] {
                            bridges.insert((node.min(parent), node.max(parent)));
                        }
                    }
                }
            }
        }
        bridges
    }
}

/// Memoria de trabajo reutilizable entre búsquedas.
struct Search {
    parent: Vec<usize>,
    stamp: Vec<u32>,
    current: u32,
    queue: VecDeque<usize>,
}

impl Search {
    fn new(size: usize) -> Self {
        Self { parent: vec![0; size], stamp: vec![0; size], current: 0, queue: VecDeque::new() }
    }

    fn reset(&mut self, start: usize) {
        self.current += 1;
        self.queue.clear();
        self.queue.push_back(start);
        self.stamp[start] = self.current;
    }

    fn visit(&mut self, node: usize, from: usize) -> bool {
        if self.stamp[node] == self.current {
            return false;
        }
        self.stamp[node] = self.current;
        self.parent[node] = from;
        true
    }
}

/// Para cada enlace, si pertenece a algún anillo. Coste lineal.
///
/// Un enlace está en un anillo exactamente cuando no es un puente. Un enlace
/// repetido entre los mismos átomos no forma anillo.
pub fn ring_edges(edges: &[Edge]) -> Vec<bool> {
    let graph = Graph::from_edges(edges);
    let bridges = graph.bridges();
    edges
        .iter()
        .map(|(a, b)| {
            let (a, b) = (graph.index[a], graph.index[b]);
            a != b && !bridges.contains(&(a.min(b), a.max(b)))
        })
        .collect()
}

/// Anillos de hasta `max_size` átomos: uno por enlace, en ese orden y sin repetir.
pub fn cycle_basis(edges: &[Edge], max_size: usize) -> Vec<Vec<AtomId>> {
    let mut seen = HashSet::new();
    Graph::from_edges(edges)
        .cycles_for_edges(edges)
        .into_iter()
        .flatten()
        .filter(|path| (3..=max_size).contains(&path.len()))
        .filter(|path| {
            let mut key = path.clone();
            key.sort_unstable();
            seen.insert(key)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEXAGON: [Edge; 6] = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1)];

    #[test]
    fn empty_and_single_bond() {
        assert!(ring_edges(&[]).is_empty());
        assert!(Graph::from_edges(&[]).is_empty());
        assert!(cycle_basis(&[], 8).is_empty());
        assert_eq!(ring_edges(&[(7, 3)]), [false]);
        assert_eq!(Graph::from_edges(&[(7, 3)]).path_without_edge(7, 3), None);
    }

    #[test]
    fn substituents_and_loops_are_not_in_rings() {
        let mut edges = HEXAGON.to_vec();
        edges.extend([(1, 900), (900, -4), (50, 50), (900, 1)]);
        let flags = ring_edges(&edges);
        assert!(flags[..6].iter().all(|flag| *flag));
        assert!(flags[6..].iter().all(|flag| !flag));
    }

    #[test]
    fn a_ring_is_found_once_from_its_first_bond() {
        assert_eq!(cycle_basis(&HEXAGON, 8), [vec![1, 6, 5, 4, 3, 2]]);
        assert!(cycle_basis(&HEXAGON, 5).is_empty());
    }

    #[test]
    fn fused_and_spiro_rings() {
        let mut fused = HEXAGON.to_vec();
        fused.extend([(1, 7), (7, 8), (8, 9), (9, 10), (10, 2)]);
        assert_eq!(cycle_basis(&fused, 6).len(), 2);
        let spiro = [(1, 2), (2, 3), (3, 1), (1, 4), (4, 5), (5, 1)];
        assert_eq!(cycle_basis(&spiro, 6), [vec![1, 3, 2], vec![1, 5, 4]]);
    }

    #[test]
    fn neighbor_order_breaks_ties() {
        // Cuadrado con dos caminos iguales entre 1 y 4.
        let lists = |first: [AtomId; 3]| {
            Graph::from_neighbors(&[
                (1, first.to_vec()),
                (2, vec![1, 4]),
                (3, vec![1, 4]),
                (4, vec![1, 2, 3]),
            ])
        };
        assert_eq!(lists([4, 2, 3]).path_without_edge(1, 4), Some(vec![1, 2, 4]));
        assert_eq!(lists([4, 3, 2]).path_without_edge(1, 4), Some(vec![1, 3, 4]));
    }

    #[test]
    fn components_are_sorted() {
        let graph = Graph::from_edges(&[(9, 8), (1, 5), (5, 3)]);
        assert_eq!(graph.components(), [vec![1, 3, 5], vec![8, 9]]);
    }

    #[test]
    fn a_long_chain_does_not_overflow_the_stack() {
        let edges: Vec<Edge> = (0..200_000).map(|i| (i, i + 1)).collect();
        assert!(ring_edges(&edges).iter().all(|flag| !flag));
    }
}
