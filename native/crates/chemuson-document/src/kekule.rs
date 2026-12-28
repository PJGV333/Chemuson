//! Reparto de dobles enlaces en sistemas aromáticos dibujados con líneas.

use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use crate::{AtomId, BondId, Document, MolGraph};

/// Átomos que no pueden recibir un doble enlace dentro del anillo.
fn is_saturated(graph: &MolGraph, id: AtomId) -> bool {
    let Some(atom) = graph.atom(id) else {
        return true;
    };
    let mut outside = 0;
    let mut degree = 0;
    for bond in graph.bonds_of(id).filter(|b| b.style.affects_valence()) {
        degree += 1;
        if !bond.is_aromatic {
            if bond.order >= 2 {
                return true;
            }
            outside += bond.order.max(1);
        }
    }
    // Los hidrógenos que el documento le reconoce, no sólo los que llevaba
    // escritos: el nitrógeno de un pirrol tiene el suyo aunque nadie lo haya
    // tecleado, y por eso aporta su par al anillo y no recibe doble enlace.
    let hydrogens = graph.implicit_hydrogens(id) + graph.assigned_hydrogens(id);
    match (&*atom.element, atom.charge) {
        ("O" | "S" | "Se" | "Te", 0) => true,
        ("N" | "P" | "As", 0) => degree >= 3 || hydrogens > 0 || outside > 0,
        // Un carbono catiónico de un anillo aromático —el tropilio— tiene el
        // orbital p vacío: no aporta electrones y no recibe doble enlace,
        // igual que el boro neutro. Sin esto, un anillo impar no se puede
        // repartir y la molécula se queda sin kekulizar.
        ("N" | "P", -1) | ("C", -1 | 1) | ("B", 0) => true,
        _ => false,
    }
}

/// Emparejamiento máximo en un grafo cualquiera (algoritmo de Edmonds).
struct Matching {
    links: Vec<Vec<usize>>,
    mate: Vec<Option<usize>>,
}

impl Matching {
    fn solve(links: Vec<Vec<usize>>) -> Vec<Option<usize>> {
        let count = links.len();
        let mut state = Matching { links, mate: vec![None; count] };
        // Empezar por los átomos con menos opciones deja menos huecos.
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by_key(|v| state.links[*v].len());
        for v in order {
            if state.mate[v].is_none() {
                state.augment(v);
            }
        }
        state.mate
    }

    fn augment(&mut self, root: usize) -> bool {
        let count = self.links.len();
        let mut parent: Vec<Option<usize>> = vec![None; count];
        let mut base: Vec<usize> = (0..count).collect();
        let mut seen = vec![false; count];
        seen[root] = true;
        let mut queue = VecDeque::from([root]);
        while let Some(v) = queue.pop_front() {
            for to in self.links[v].clone() {
                if base[v] == base[to] || self.mate[v] == Some(to) {
                    continue;
                }
                let blossom = to == root || self.mate[to].is_some_and(|m| parent[m].is_some());
                if blossom {
                    let top = self.common(&base, &parent, v, to);
                    let mut inside = vec![false; count];
                    self.mark(&base, &mut parent, &mut inside, v, top, to);
                    self.mark(&base, &mut parent, &mut inside, to, top, v);
                    for i in 0..count {
                        if inside[base[i]] {
                            base[i] = top;
                            if !seen[i] {
                                seen[i] = true;
                                queue.push_back(i);
                            }
                        }
                    }
                } else if parent[to].is_none() {
                    parent[to] = Some(v);
                    match self.mate[to] {
                        None => {
                            let mut end = Some(to);
                            while let Some(current) = end {
                                let previous = parent[current].expect("camino");
                                let next = self.mate[previous];
                                self.mate[current] = Some(previous);
                                self.mate[previous] = Some(current);
                                end = next;
                            }
                            return true;
                        }
                        Some(m) => {
                            seen[m] = true;
                            queue.push_back(m);
                        }
                    }
                }
            }
        }
        false
    }

    fn common(&self, base: &[usize], parent: &[Option<usize>], a: usize, b: usize) -> usize {
        let mut visited = BTreeSet::new();
        let mut v = a;
        loop {
            v = base[v];
            visited.insert(v);
            match self.mate[v].and_then(|m| parent[m]) {
                Some(next) => v = next,
                None => break,
            }
        }
        v = b;
        loop {
            v = base[v];
            if visited.contains(&v) {
                return v;
            }
            v = parent[self.mate[v].expect("en el árbol")].expect("en el árbol");
        }
    }

    fn mark(
        &self,
        base: &[usize],
        parent: &mut [Option<usize>],
        inside: &mut [bool],
        from: usize,
        top: usize,
        child: usize,
    ) {
        let (mut v, mut child) = (from, child);
        while base[v] != top {
            let m = self.mate[v].expect("en la flor");
            inside[base[v]] = true;
            inside[base[m]] = true;
            parent[v] = Some(child);
            child = m;
            v = parent[m].expect("en la flor");
        }
    }
}

/// Órdenes 1 y 2 de los enlaces aromáticos conectados con `seeds`.
pub fn orders(graph: &MolGraph, seeds: Option<&BTreeSet<AtomId>>) -> BTreeMap<BondId, i32> {
    let mut adjacency: BTreeMap<AtomId, Vec<(AtomId, BondId)>> = BTreeMap::new();
    for bond in graph.bonds().filter(|b| b.is_aromatic) {
        adjacency.entry(bond.a1_id).or_default().push((bond.a2_id, bond.id));
        adjacency.entry(bond.a2_id).or_default().push((bond.a1_id, bond.id));
    }
    let mut atoms: BTreeSet<AtomId> = BTreeSet::new();
    let mut stack: Vec<AtomId> = match seeds {
        Some(seeds) => seeds.iter().copied().filter(|id| adjacency.contains_key(id)).collect(),
        None => adjacency.keys().copied().collect(),
    };
    while let Some(id) = stack.pop() {
        if atoms.insert(id) {
            stack.extend(adjacency[&id].iter().map(|(other, _)| *other));
        }
    }
    let open: Vec<AtomId> = atoms.iter().copied().filter(|id| !is_saturated(graph, *id)).collect();
    let index: HashMap<AtomId, usize> = open.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let links = open
        .iter()
        .map(|id| adjacency[id].iter().filter_map(|(other, _)| index.get(other).copied()).collect())
        .collect();
    let mate = Matching::solve(links);
    let mut result = BTreeMap::new();
    for id in &atoms {
        for (other, bond) in &adjacency[id] {
            let paired = match (index.get(id), index.get(other)) {
                (Some(a), Some(b)) => mate[*a] == Some(*b),
                _ => false,
            };
            result.insert(*bond, if paired { 2 } else { 1 });
        }
    }
    result
}

/// Átomos marcados como aromáticos que no pueden recibir doble enlace de
/// ningún vecino: el sistema no se puede repartir en simples y dobles.
///
/// Es lo mismo que RDKit llama «unkekulized atoms», y es lo que convierte una
/// molécula entera en un fallo. Saberlo aquí permite avisar en la hoja, con
/// los átomos señalados, en vez de dejar que el análisis se caiga.
pub fn unpaired(graph: &MolGraph) -> BTreeSet<AtomId> {
    let mut adjacency: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for bond in graph.bonds().filter(|b| b.is_aromatic && b.style.affects_valence()) {
        adjacency.entry(bond.a1_id).or_default().push(bond.a2_id);
        adjacency.entry(bond.a2_id).or_default().push(bond.a1_id);
    }
    let open: Vec<AtomId> = adjacency.keys().copied().filter(|id| !is_saturated(graph, *id)).collect();
    let index: HashMap<AtomId, usize> = open.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let links: Vec<Vec<usize>> = open
        .iter()
        .map(|id| adjacency[id].iter().filter_map(|other| index.get(other).copied()).collect())
        .collect();
    let mate = Matching::solve(links);
    open.iter().zip(mate).filter(|(_, pair)| pair.is_none()).map(|(id, _)| *id).collect()
}

/// Fija los órdenes dibujados de los anillos aromáticos afectados.
pub fn apply(document: &mut Document, seeds: Option<&BTreeSet<AtomId>>) {
    for (id, order) in orders(document.graph(), seeds) {
        let same =
            document.graph().bond(id).is_some_and(|b| b.order == order && b.display_order == Some(order));
        if !same {
            document.edit_bond(id, |bond| {
                bond.order = order;
                bond.display_order = Some(order);
            });
        }
    }
}
