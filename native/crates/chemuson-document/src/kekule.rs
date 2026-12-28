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
    // Esto se recalcula en cada edición, también en documentos de cientos de
    // anillos, así que se mira primero lo barato: sin enlaces aromáticos no
    // hay nada que repartir, y un sistema que son anillos sueltos de tamaño
    // par siempre se reparte —un ciclo par tiene emparejamiento perfecto—,
    // de modo que ahí no hace falta resolver nada.
    let open: Vec<AtomId> = {
        let mut atoms: Vec<AtomId> = Vec::new();
        for bond in graph.bonds().filter(|b| b.is_aromatic && b.style.affects_valence()) {
            atoms.push(bond.a1_id);
            atoms.push(bond.a2_id);
        }
        if atoms.is_empty() {
            return BTreeSet::new();
        }
        atoms.sort_unstable();
        atoms.dedup();
        atoms.retain(|id| !is_saturated(graph, *id));
        atoms
    };
    if open.is_empty() {
        return BTreeSet::new();
    }
    let place = |id: AtomId| open.binary_search(&id).ok();
    // Las uniones entre átomos abiertos, una lista plana con su índice: una
    // reserva de memoria en lugar de una por átomo.
    let mut degree = vec![0u32; open.len()];
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for bond in graph.bonds().filter(|b| b.is_aromatic && b.style.affects_valence()) {
        if let (Some(a), Some(b)) = (place(bond.a1_id), place(bond.a2_id)) {
            degree[a] += 1;
            degree[b] += 1;
            edges.push((a, b));
        }
    }
    if degree.iter().all(|d| *d == 2) && even_rings(&edges, open.len()) {
        return BTreeSet::new();
    }
    let mut links: Vec<Vec<usize>> = vec![Vec::new(); open.len()];
    for (a, b) in edges {
        links[a].push(b);
        links[b].push(a);
    }
    let mate = Matching::solve(links);
    open.iter().zip(mate).filter(|(_, pair)| pair.is_none()).map(|(id, _)| *id).collect()
}

/// ¿Todos los trozos sueltos tienen un número par de átomos? Con todos los
/// átomos de grado dos, cada trozo es un anillo, y un anillo par se reparte
/// siempre en simples y dobles alternos.
fn even_rings(edges: &[(usize, usize)], atoms: usize) -> bool {
    let mut group: Vec<usize> = (0..atoms).collect();
    fn root(group: &mut [usize], mut id: usize) -> usize {
        while group[id] != id {
            group[id] = group[group[id]];
            id = group[id];
        }
        id
    }
    for (a, b) in edges {
        let (ra, rb) = (root(&mut group, *a), root(&mut group, *b));
        if ra != rb {
            group[ra] = rb;
        }
    }
    let mut size = vec![0usize; atoms];
    for id in 0..atoms {
        let r = root(&mut group, id);
        size[r] += 1;
    }
    size.iter().all(|n| n % 2 == 0)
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
