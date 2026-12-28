//! Lo que el motor de nombres pregunta sobre una molécula.

use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use chemuson_document::{AtomId, MolGraph};

/// El motor no sabe nombrar esta molécula.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unsupported;

pub type Named<T> = Result<T, Unsupported>;
pub type Set = BTreeSet<AtomId>;

pub struct View<'a> {
    pub graph: &'a MolGraph,
    neighbors: HashMap<AtomId, Vec<AtomId>>,
    bonds: HashMap<(AtomId, AtomId), (i32, bool)>,
    /// Algún trozo del nombre no dice exactamente qué hay en la molécula.
    pub vague: Cell<bool>,
    /// Reproduce la versión en Python, también en lo que nombraba mal.
    pub legacy: bool,
    /// Localizadores del progenitor del nombre: el número que cada átomo
    /// tiene *en el nombre*, no en el dibujo. Lo escribe el camino que
    /// acaba dando el nombre, y se vacía antes de cada intento para que no
    /// quede el de uno que falló.
    locants: RefCell<BTreeMap<AtomId, usize>>,
}

pub fn pair(a: AtomId, b: AtomId) -> (AtomId, AtomId) {
    (a.min(b), a.max(b))
}

impl<'a> View<'a> {
    pub fn new(graph: &'a MolGraph, legacy: bool) -> Self {
        let mut neighbors: HashMap<AtomId, Vec<AtomId>> = graph.atoms().map(|a| (a.id, Vec::new())).collect();
        let mut bonds = HashMap::new();
        for bond in graph.bonds().filter(|bond| bond.style.is_structural()) {
            for (a, b) in [(bond.a1_id, bond.a2_id), (bond.a2_id, bond.a1_id)] {
                let list = neighbors.entry(a).or_default();
                if !list.contains(&b) {
                    list.push(b);
                }
            }
            bonds.insert(pair(bond.a1_id, bond.a2_id), (bond.order, bond.is_aromatic));
        }
        neighbors.values_mut().for_each(|list| list.sort_unstable());
        Self { graph, neighbors, bonds, vague: Cell::new(false), legacy, locants: RefCell::default() }
    }

    /// Apunta la numeración del progenitor.
    pub fn number(&self, atoms: impl IntoIterator<Item = (AtomId, usize)>) {
        *self.locants.borrow_mut() = atoms.into_iter().collect();
    }

    /// Olvida la numeración apuntada: se llama antes de cada intento.
    pub fn forget_numbering(&self) {
        self.locants.borrow_mut().clear();
    }

    pub fn numbering(&self) -> BTreeMap<AtomId, usize> {
        self.locants.borrow().clone()
    }

    /// Anota que `name` es genérico y lo devuelve.
    pub fn vaguely<T>(&self, name: T) -> T {
        self.vague.set(true);
        name
    }

    pub fn atoms(&self) -> impl Iterator<Item = AtomId> + '_ {
        self.graph.atoms().map(|atom| atom.id)
    }

    pub fn element(&self, atom: AtomId) -> &str {
        self.graph.atom(atom).map_or("", |atom| atom.element.as_str())
    }

    pub fn is(&self, atom: AtomId, element: &str) -> bool {
        self.element(atom) == element
    }

    pub fn neighbors(&self, atom: AtomId) -> &[AtomId] {
        self.neighbors.get(&atom).map_or(&[], Vec::as_slice)
    }

    /// Vecinos que no son hidrógenos.
    pub fn heavy(&self, atom: AtomId) -> Vec<AtomId> {
        self.neighbors(atom).iter().copied().filter(|n| !self.is(*n, "H")).collect()
    }

    pub fn inside(&self, atom: AtomId, set: &Set) -> Vec<AtomId> {
        self.neighbors(atom).iter().copied().filter(|n| set.contains(n)).collect()
    }

    pub fn order(&self, a: AtomId, b: AtomId) -> i32 {
        self.bonds.get(&pair(a, b)).map_or(1, |bond| bond.0)
    }

    pub fn is_aromatic(&self, a: AtomId, b: AtomId) -> bool {
        self.bonds.get(&pair(a, b)).is_some_and(|bond| bond.1)
    }

    pub fn has_bond(&self, a: AtomId, b: AtomId) -> bool {
        self.bonds.contains_key(&pair(a, b))
    }

    pub fn charge(&self, atom: AtomId) -> i32 {
        self.graph.atom(atom).map_or(0, |atom| atom.charge)
    }

    pub fn isotope(&self, atom: AtomId) -> Option<i32> {
        self.graph.atom(atom).and_then(|atom| atom.isotope).map(|n| n).filter(|n| *n != 0)
    }

    pub fn has_radical(&self, atom: AtomId) -> bool {
        self.graph.atom(atom).is_some_and(|atom| atom.radical_electrons > 0)
    }

    /// Hidrógenos que no están dibujados como átomos.
    pub fn hydrogens(&self, atom: AtomId) -> i32 {
        self.graph.implicit_hydrogens(atom).max(0) + self.graph.assigned_hydrogens(atom).max(0)
    }

    pub fn is_acyclic(&self) -> bool {
        self.graph.ring_bonds().is_empty()
    }

    /// Ciclo mínimo de cada enlace, sin repetir y de menor a mayor.
    pub fn rings(&self) -> Vec<Set> {
        let mut edges: Vec<_> = self.bonds.keys().copied().collect();
        edges.sort_unstable();
        let found: BTreeSet<Set> = edges.into_iter().filter_map(|(a, b)| self.cycle(a, b)).collect();
        let mut rings: Vec<Set> = found.into_iter().collect();
        rings.sort_by_key(BTreeSet::len);
        rings
    }

    fn cycle(&self, start: AtomId, end: AtomId) -> Option<Set> {
        let mut previous = HashMap::from([(start, start)]);
        let mut queue = VecDeque::from([start]);
        while let Some(node) = queue.pop_front() {
            if node == end {
                let mut path = Set::from([end]);
                let mut current = end;
                while current != start {
                    current = previous[&current];
                    path.insert(current);
                }
                return (path.len() >= 3).then_some(path);
            }
            for next in self.neighbors(node) {
                if !previous.contains_key(next) && !(node == start && *next == end) {
                    previous.insert(*next, node);
                    queue.push_back(*next);
                }
            }
        }
        None
    }
}

/// Anillos de la molécula y de qué tipo es cada uno.
pub struct Rings {
    pub all: Vec<Set>,
    kinds: BTreeMap<Set, &'static str>,
    of_atom: HashMap<AtomId, Vec<usize>>,
}

impl Rings {
    pub fn new(view: &View) -> Self {
        let all = view.rings();
        let mut kinds = BTreeMap::new();
        let mut of_atom: HashMap<AtomId, Vec<usize>> = HashMap::new();
        for (index, ring) in all.iter().enumerate() {
            if let Some(kind) = basic_kind(view, ring) {
                kinds.insert(ring.clone(), kind);
            }
            ring.iter().for_each(|atom| of_atom.entry(*atom).or_default().push(index));
        }
        Self { all, kinds, of_atom }
    }

    pub fn kind(&self, ring: &Set) -> Option<&'static str> {
        self.kinds.get(ring).copied()
    }

    pub fn of(&self, atom: AtomId) -> impl Iterator<Item = &Set> {
        self.of_atom.get(&atom).into_iter().flatten().map(|index| &self.all[*index])
    }
}

pub fn is_simple_ring(view: &View, ring: &Set) -> bool {
    ring.len() >= 3 && ring.iter().all(|atom| view.inside(*atom, ring).len() == 2)
}

/// Átomos del anillo en orden, desde el menor hacia su vecino menor.
pub fn ring_order(view: &View, ring: &Set) -> Vec<AtomId> {
    if !is_simple_ring(view, ring) {
        return Vec::new();
    }
    let start = *ring.first().expect("anillo con átomos");
    let mut order = vec![start, view.inside(start, ring)[0]];
    loop {
        let (previous, current) = (order[order.len() - 2], order[order.len() - 1]);
        let around = view.inside(current, ring);
        let next = if around[1] == previous { around[0] } else { around[1] };
        if next == start {
            break;
        }
        order.push(next);
        if order.len() > ring.len() {
            return Vec::new();
        }
    }
    if order.len() == ring.len() {
        order
    } else {
        Vec::new()
    }
}

pub fn is_aromatic(view: &View, ring: &Set) -> bool {
    let bonds: BTreeSet<(AtomId, AtomId)> =
        ring.iter().flat_map(|a| view.inside(*a, ring).into_iter().map(|b| pair(*a, b))).collect();
    if bonds.is_empty() {
        return false;
    }
    if bonds.iter().all(|(a, b)| view.is_aromatic(*a, *b)) {
        return true;
    }
    let mut doubles: HashMap<AtomId, usize> = HashMap::new();
    let mut total = 0;
    for (a, b) in bonds {
        match view.order(a, b) {
            1 => {}
            2 => {
                total += 1;
                *doubles.entry(a).or_default() += 1;
                *doubles.entry(b).or_default() += 1;
            }
            _ => return false,
        }
    }
    let alone = doubles.values().all(|count| *count == 1);
    match ring.len() {
        6 => total == 3 && alone,
        5 => total == 2 && alone,
        _ => false,
    }
}

fn basic_kind(view: &View, ring: &Set) -> Option<&'static str> {
    if ring.len() != 6 || !is_simple_ring(view, ring) || !ring.iter().all(|atom| view.is(*atom, "C")) {
        return None;
    }
    if is_aromatic(view, ring) {
        return Some("benzene");
    }
    let order = ring_order(view, ring);
    let single = (0..6).all(|i| view.order(order[i], order[(i + 1) % 6]) == 1);
    single.then_some("cyclohexane")
}

pub struct Aromatic {
    pub kind: &'static str,
    pub order: Vec<AtomId>,
    pub hetero: Vec<AtomId>,
    pub preferred: Vec<AtomId>,
}

/// Prioridad de un heteroátomo para recibir el número menor.
pub fn hetero_priority(view: &View, atom: AtomId) -> usize {
    let order = if view.legacy { ["O", "N", "S", "P", "Si", "B"] } else { ["O", "S", "N", "P", "Si", "B"] };
    order.iter().position(|element| view.is(atom, element)).unwrap_or(9)
}

pub fn classify_aromatic(view: &View, ring: &Set) -> Option<Aromatic> {
    let order = ring_order(view, ring);
    let size = order.len();
    if !matches!(size, 5 | 6) || !is_aromatic(view, ring) {
        return None;
    }
    let positions: Vec<usize> = (0..size).filter(|i| !view.is(order[*i], "C")).collect();
    let hetero: Vec<AtomId> = positions.iter().map(|i| order[*i]).collect();
    let mut elements: Vec<&str> = hetero.iter().map(|atom| view.element(*atom)).collect();
    elements.sort_unstable();
    let apart = || {
        let delta = positions[1] - positions[0];
        delta.min(size - delta)
    };
    let gaps = || {
        let n = positions.len();
        let mut gaps: Vec<usize> =
            (0..n).map(|i| (positions[(i + 1) % n] + size - positions[i]) % size).collect();
        gaps.sort_unstable();
        gaps
    };
    let kind = match (size, elements.as_slice()) {
        (6, []) => "benzene",
        (6, ["N"]) => "pyridine",
        (6, ["P"]) => "phosphabenzene",
        (6, ["Si"]) => "silabenzene",
        (6, ["B"]) => "borabenzene",
        (6, ["N", "N"]) => ["", "pyridazine", "pyrimidine", "pyrazine"][apart()],
        (6, ["N", "O"]) => view.vaguely("oxazine"),
        (6, ["N", "N", "N"]) if gaps() == [2, 2, 2] => {
            if view.legacy {
                "triazine"
            } else {
                "1,3,5-triazine"
            }
        }
        (5, ["O"]) => "furan",
        (5, ["S"]) => "thiophene",
        (5, ["N"]) if view.hydrogens(hetero[0]) > 0 => "pyrrole",
        (5, ["N", "N"]) if apart() == 1 => "pyrazole",
        (5, ["N", "N"]) => "imidazole",
        (5, ["N", "O"]) if apart() == 1 => "isoxazole",
        (5, ["N", "O"]) => "oxazole",
        (5, ["N", "S"]) if apart() == 1 => "isothiazole",
        (5, ["N", "S"]) => "thiazole",
        (5, ["N", "N", "N"]) => {
            let flagged = (0..size).all(|i| view.is_aromatic(order[i], order[(i + 1) % size]));
            match gaps().as_slice() {
                _ if !flagged && view.legacy => "triazole",
                [1, 1, 3] => "1,2,3-triazole",
                [1, 2, 2] => "1,2,4-triazole",
                _ => "triazole",
            }
        }
        (5, ["N", "N", "N", "N"]) => "tetrazole",
        _ => return None,
    };
    let best = hetero.iter().map(|atom| hetero_priority(view, *atom)).min();
    let mut preferred: Vec<AtomId> =
        hetero.iter().copied().filter(|atom| Some(hetero_priority(view, *atom)) == best).collect();
    if kind.ends_with("triazole") {
        let with_h: Vec<AtomId> = hetero.iter().copied().filter(|atom| view.hydrogens(*atom) > 0).collect();
        if !with_h.is_empty() {
            preferred = with_h;
        }
    }
    Some(Aromatic { kind, order, hetero, preferred })
}
