//! Moléculas que se nombran por su anillo.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use chemuson_document::AtomId;

use super::linear::parent_name;
use super::render::{multiplier, render, Key, Sub};
use super::substituents::{self as subs, joined};
use super::view::{
    classify_aromatic, hetero_priority, is_aromatic, is_simple_ring, pair, ring_order, Aromatic, Named,
    Rings, Set, Unsupported, View,
};
use super::Engine;

type Edge = (AtomId, AtomId);
type Locants = BTreeMap<AtomId, usize>;

/// Qué sustituyentes admite el anillo.
#[derive(Clone, Copy, PartialEq)]
enum Accept {
    /// Halógenos, alquilos y grupos con azufre.
    Basic,
    All,
    /// Todos menos nitro, y nunca sobre un heteroátomo.
    Hetero,
}

struct On<'a> {
    accept: Accept,
    ignored: Set,
    rings: Option<&'a Rings>,
}

impl<'a> On<'a> {
    fn new(accept: Accept, rings: Option<&'a Rings>) -> Self {
        Self { accept, ignored: Set::new(), rings }
    }

    fn ignoring(self, ignored: Set) -> Self {
        Self { ignored, ..self }
    }

    fn substituents(&self, view: &View, order: &[AtomId]) -> Named<Vec<Sub>> {
        let ring: Set = order.iter().copied().collect();
        let mut found = Vec::new();
        for (index, &atom) in order.iter().enumerate() {
            for &next in
                view.neighbors(atom).iter().filter(|n| !self.ignored.contains(n) && !ring.contains(n))
            {
                let name = if view.is(next, "H") {
                    match subs::isotope(view, next) {
                        Some(name) => name,
                        None => continue,
                    }
                } else if self.accept == Accept::Hetero && !view.is(atom, "C") {
                    return Err(Unsupported);
                } else {
                    let name = self.name(view, atom, next, &ring)?;
                    subs::attached(view, atom, next, name)?
                };
                found.push(Sub::new(name, index + 1));
            }
        }
        Ok(found)
    }

    fn name(&self, view: &View, atom: AtomId, next: AtomId, ring: &Set) -> Named<String> {
        let wide = self.accept != Accept::Basic;
        let allowed = |name: Option<String>| name.filter(|_| wide);
        match view.element(next) {
            "C" => {
                let groups =
                    || allowed(subs::cyano(view, next, ring).or_else(|| subs::amide(view, next, ring)));
                match (if wide { groups() } else { None })
                    .or_else(|| subs::halomethyl(view, next, ring))
                    .or_else(|| subs::ring(view, next, ring, self.rings))
                {
                    Some(name) => Ok(name),
                    None => subs::alkyl_name(view, next, ring),
                }
            }
            "O" => {
                let simple = subs::oxyl(view, next, ring).or_else(|| subs::peroxy(view, next, ring));
                if let Some(name) = simple.or_else(|| allowed(subs::ester(view, next, ring))) {
                    return Ok(name);
                }
                if !wide {
                    return Err(Unsupported);
                }
                if let Some(name) = subs::alkoxy(view, next, ring)? {
                    return Ok(name);
                }
                let is_hydroxy =
                    view.order(atom, next) == 1 && view.heavy(next).len() == 1 && view.hydrogens(next) >= 1;
                is_hydroxy.then(|| "hydroxy".into()).ok_or(Unsupported)
            }
            "N" => {
                if let Some(name) = subs::azido(view, next, ring) {
                    return Ok(name);
                }
                if !wide {
                    return Err(Unsupported);
                }
                if let Some(name) = subs::amide(view, next, ring) {
                    return Ok(name);
                }
                if self.accept == Accept::All {
                    if let Some(name) = subs::nitro(view, next, ring)? {
                        return Ok(name);
                    }
                }
                subs::amino(view, next, ring)?.ok_or(Unsupported)
            }
            "S" => subs::sulfur(view, next, ring),
            element => subs::halogen(element).map(str::to_owned).ok_or(Unsupported),
        }
    }

    /// Los sustituyentes con la mejor numeración según `key`.
    fn best(
        &self,
        view: &View,
        order: &[AtomId],
        key: impl Fn(&[AtomId], &[Sub]) -> Key,
    ) -> Named<(Vec<AtomId>, Vec<Sub>)> {
        let mut best: Option<(Key, Vec<AtomId>, Vec<Sub>)> = None;
        for numbering in numberings(order) {
            let found = self.substituents(view, &numbering)?;
            let key = key(&numbering, &found);
            if best.as_ref().is_none_or(|(other, ..)| key < *other) {
                best = Some((key, numbering, found));
            }
        }
        let (order, found) = best.map(|(_, order, found)| (order, found)).ok_or(Unsupported)?;
        // La numeración que gana es la del nombre: se apunta para quien
        // quiera enseñarla, que es la numeración química de D4.
        view.number(order.iter().enumerate().map(|(index, atom)| (*atom, index + 1)));
        Ok((order, found))
    }
}

struct Suffix {
    name: &'static str,
    on_benzene: &'static str,
    /// Átomos que añade al anillo.
    size: usize,
}

/// Grupos que dan sufijo a un anillo, por orden de prioridad.
const SUFFIXES: [Suffix; 8] = [
    Suffix { name: "carboxylic acid", on_benzene: "benzoic acid", size: 3 },
    Suffix { name: "carboxamide", on_benzene: "benzamide", size: 3 },
    Suffix { name: "carbonitrile", on_benzene: "benzonitrile", size: 2 },
    Suffix { name: "carbaldehyde", on_benzene: "benzaldehyde", size: 2 },
    Suffix { name: "one", on_benzene: "", size: 1 },
    Suffix { name: "ol", on_benzene: "phenol", size: 1 },
    Suffix { name: "thiol", on_benzene: "benzenethiol", size: 1 },
    Suffix { name: "amine", on_benzene: "aniline", size: 1 },
];

/// Prioridad y átomos del grupo que cuelga de un átomo del anillo.
fn suffix_group(view: &View, atom: AtomId, next: AtomId) -> Option<(usize, Set)> {
    let around = view.heavy(next);
    let neutral = |id: AtomId| view.charge(id) == 0 && !view.has_radical(id);
    let end = |id: AtomId| view.heavy(id).len() == 1 && neutral(id);
    let hydrogens = |id: AtomId| end(id) && view.hydrogens(id) >= 1;
    let alone = Set::from([next]);
    match (view.element(next), view.order(atom, next)) {
        ("O", 2) if end(next) => Some((4, alone)),
        ("O", 1) if hydrogens(next) => Some((5, alone)),
        ("S", 1) if hydrogens(next) => Some((6, alone)),
        ("N", 1) if hydrogens(next) => Some((7, alone)),
        ("C", 1) if neutral(next) => {
            let double = joined(view, next, &around, "O", 2);
            let (oxygen, nitrogen) =
                (joined(view, next, &around, "O", 1), joined(view, next, &around, "N", 1));
            let (rank, others) =
                match (double.as_slice(), oxygen.as_slice(), nitrogen.as_slice(), around.len()) {
                    ([o], [h], [], 3) if hydrogens(*h) => (0, vec![*o, *h]),
                    ([o], [], [n], 3) if hydrogens(*n) => (1, vec![*o, *n]),
                    ([o], [], [], 2) => (3, vec![*o]),
                    ([], [], [], 2) => match joined(view, next, &around, "N", 3).as_slice() {
                        [n] if end(*n) => (2, vec![*n]),
                        _ => return None,
                    },
                    _ => return None,
                };
            Some((rank, others.into_iter().chain([next]).collect()))
        }
        _ => None,
    }
}

fn numberings(order: &[AtomId]) -> impl Iterator<Item = Vec<AtomId>> + '_ {
    let n = order.len();
    (0..n).flat_map(move |i| {
        let forward = (0..n).map(|j| order[(i + j) % n]).collect();
        let backward = (0..n).map(|j| order[(i + n - j) % n]).collect();
        [forward, backward]
    })
}

/// En los sistemas fusionados sólo se nombran halógenos y alquilos.
fn on_fused(view: &View, ring: &Set, forbidden: &Set) -> Named<Vec<(AtomId, String)>> {
    let mut found = Vec::new();
    for &atom in ring {
        for next in view.heavy(atom).into_iter().filter(|n| !ring.contains(n)) {
            if forbidden.contains(&atom) {
                return Err(Unsupported);
            }
            found.push((atom, simple_name(view, next, ring)?));
        }
    }
    Ok(found)
}

pub fn simple_name(view: &View, next: AtomId, ring: &Set) -> Named<String> {
    match view.element(next) {
        "C" => subs::alkyl_name(view, next, ring),
        element => subs::halogen(element).map(str::to_owned).ok_or(Unsupported),
    }
}

fn placed(found: &[(AtomId, String)], locants: &Locants) -> Named<Vec<Sub>> {
    found
        .iter()
        .map(|(atom, name)| Ok(Sub::new(name.clone(), *locants.get(atom).ok_or(Unsupported)?)))
        .collect()
}

/// Criterios para numerar los heteroátomos: posiciones más bajas en conjunto,
/// después por elemento (O, S, N) y por último el nitrógeno con hidrógeno.
fn hetero_places(view: &View, mut atoms: Vec<(AtomId, usize)>) -> Vec<(usize, usize)> {
    atoms.sort_by_key(|(_, at)| *at);
    let mut key: Vec<(usize, usize)> = atoms.iter().map(|(_, at)| (*at, 0)).collect();
    key.extend(atoms.iter().map(|(atom, at)| (hetero_priority(view, *atom), *at)));
    key.extend(atoms.iter().filter(|(atom, _)| view.hydrogens(*atom) > 0).map(|(_, at)| (*at, 0)));
    key
}

/// Contorno de un sistema fusionado, sin los enlaces compartidos.
fn perimeter(view: &View, ring: &Set, shared: &BTreeSet<Edge>) -> Vec<AtomId> {
    let around: HashMap<AtomId, Vec<AtomId>> = ring
        .iter()
        .map(|a| {
            (*a, view.inside(*a, ring).into_iter().filter(|b| !shared.contains(&pair(*a, *b))).collect())
        })
        .collect();
    if around.values().any(|list| list.len() != 2) {
        return Vec::new();
    }
    let Some(&start) = ring.first() else { return Vec::new() };
    let mut order = vec![start];
    let (mut previous, mut current) = (start, around[&start][0]);
    while current != start {
        order.push(current);
        let list = &around[&current];
        (previous, current) = (current, if list[1] == previous { list[0] } else { list[1] });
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

fn from(order: &[AtomId], start: AtomId) -> Vec<AtomId> {
    let at = order.iter().position(|atom| *atom == start).unwrap_or(0);
    [&order[at..], &order[..at]].concat()
}

/// Numera en orden saltándose los átomos de fusión.
fn numbered(order: &[AtomId], fusion: &Set) -> Locants {
    order.iter().filter(|atom| !fusion.contains(atom)).enumerate().map(|(i, atom)| (*atom, i + 1)).collect()
}

fn naphthalene_locants(order: &[AtomId], fusion: &Set) -> Vec<Locants> {
    let list: Vec<AtomId> = fusion.iter().copied().collect();
    let [one, other] = list.as_slice() else { return Vec::new() };
    let mut maps = Vec::new();
    for (start, far) in [(*one, *other), (*other, *one)] {
        let forward = from(order, start);
        let backward: Vec<AtomId> = forward.iter().rev().copied().collect();
        for sequence in [forward, backward] {
            if sequence.iter().position(|atom| *atom == far) == Some(5) {
                maps.push(numbered(&sequence, fusion));
            }
        }
    }
    maps
}

/// Numeración sistemática del antraceno o del fenantreno a partir de su
/// contorno: los carbonos centrales son el 9 y el 10.
fn tricyclic_locants(order: &[AtomId], fusion: &Set, is_linear: bool) -> Vec<Locants> {
    let n = order.len();
    let mut maps = Vec::new();
    for numbering in numberings(order) {
        // Se empieza en C1, con el átomo de fusión justo detrás.
        let gaps: Vec<usize> = (0..n).filter(|i| fusion.contains(&numbering[*i])).collect();
        let places: &[(usize, usize)] = if is_linear {
            // 1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a
            if gaps != [4, 6, 11, 13] {
                continue;
            }
            &[(0, 1), (1, 2), (2, 3), (3, 4), (5, 10), (7, 5), (8, 6), (9, 7), (10, 8), (12, 9)]
        } else {
            // 1 2 3 4 4a 4b 5 6 7 8 8a 9 10 10a
            if gaps != [4, 5, 10, 13] {
                continue;
            }
            &[(0, 1), (1, 2), (2, 3), (3, 4), (6, 5), (7, 6), (8, 7), (9, 8), (11, 9), (12, 10)]
        };
        maps.push(places.iter().map(|(at, locant)| (numbering[*at], *locant)).collect());
    }
    maps
}

struct Tricyclic {
    is_linear: bool,
    atoms: Set,
    edges: BTreeSet<Edge>,
}

fn ring_edges(view: &View, ring: &Set) -> BTreeSet<Edge> {
    ring.iter().flat_map(|a| view.inside(*a, ring).into_iter().map(|b| pair(*a, b))).collect()
}

fn tricyclic(view: &View, rings: &[Set], legacy: bool) -> Option<Tricyclic> {
    let benzenes: Vec<&Set> =
        rings.iter().filter(|r| classify_aromatic(view, r).is_some_and(|a| a.kind == "benzene")).collect();
    let edges: Vec<BTreeSet<Edge>> = benzenes.iter().map(|ring| ring_edges(view, ring)).collect();
    let shared =
        |i: usize, j: usize| -> BTreeSet<Edge> { edges[i].intersection(&edges[j]).copied().collect() };
    for middle in 0..benzenes.len() {
        let sides: Vec<usize> =
            (0..benzenes.len()).filter(|i| *i != middle && !shared(middle, *i).is_empty()).collect();
        let [one, other] = sides.as_slice() else { continue };
        if !shared(*one, *other).is_empty() {
            continue;
        }
        let atoms: Set = [middle, *one, *other].iter().flat_map(|i| benzenes[*i].iter().copied()).collect();
        let fused: BTreeSet<Edge> = shared(middle, *one).union(&shared(middle, *other)).copied().collect();
        if atoms.len() != 14 || fused.len() != 2 {
            continue;
        }
        // En el antraceno, ningún enlace une dos átomos de fusión distintos.
        let ends: Set = fused.iter().flat_map(|(a, b)| [*a, *b]).collect();
        let touching = ring_edges(view, &ends).len() > 2;
        return Some(Tricyclic { is_linear: legacy || !touching, atoms, edges: fused });
    }
    None
}

struct FusedHetero {
    kind: &'static str,
    atoms: Set,
    fusion: Set,
    hetero: Vec<AtomId>,
}

fn fused_hetero(view: &View, rings: &[Set]) -> Option<FusedHetero> {
    let known: Vec<(&Set, Aromatic)> =
        rings.iter().filter_map(|r| Some((r, classify_aromatic(view, r)?))).collect();
    for (i, (first, a)) in known.iter().enumerate() {
        for (second, b) in &known[i + 1..] {
            let fusion: Set = first.intersection(second).copied().collect();
            let atoms: Set = first.union(second).copied().collect();
            let other = match (a.kind, b.kind) {
                ("benzene", _) => b,
                (_, "benzene") => a,
                _ => continue,
            };
            if fusion.len() != 2 {
                continue;
            }
            let mut hetero: Vec<AtomId> =
                atoms.iter().copied().filter(|atom| matches!(view.element(*atom), "O" | "N" | "S")).collect();
            hetero.sort_by_key(|atom| (hetero_priority(view, *atom), *atom));
            let kind = match (other.kind, atoms.len()) {
                ("pyridine", 10) => {
                    let nitrogen = other.hetero[0];
                    let beside = view.neighbors(nitrogen).iter().any(|n| fusion.contains(n));
                    if beside {
                        "quinoline"
                    } else {
                        "isoquinoline"
                    }
                }
                ("pyrrole", 9) => "indole",
                ("furan", 9) => "benzofuran",
                ("thiophene", 9) => "benzothiophene",
                ("oxazole", 9) => "benzoxazole",
                ("thiazole", 9) => "benzothiazole",
                ("imidazole", 9) => "benzimidazole",
                ("pyrazole", 9) => "indazole",
                ("pyrazine", 10) => "quinoxaline",
                (kind, 9) if kind.ends_with("triazole") && hetero.len() == 3 => "benzotriazole",
                _ => continue,
            };
            return Some(FusedHetero { kind, atoms, fusion, hetero });
        }
    }
    None
}

fn naphthalene(view: &View, rings: &[Set]) -> Option<(Set, Set)> {
    let six: Vec<&Set> = rings.iter().filter(|ring| ring.len() == 6).collect();
    let mut found: Vec<(Vec<AtomId>, Set, Set)> = Vec::new();
    for (i, one) in six.iter().enumerate() {
        for other in &six[i + 1..] {
            let union: Set = one.union(other).copied().collect();
            let shared: Set = one.intersection(other).copied().collect();
            if (is_aromatic(view, one) || is_aromatic(view, other))
                && union.iter().all(|atom| view.is(*atom, "C"))
                && shared.len() == 2
                && union.len() == 10
            {
                found.push((union.iter().copied().collect(), shared, union));
            }
        }
    }
    found.sort();
    found.into_iter().next().map(|(_, shared, union)| (union, shared))
}

struct Bridged {
    is_spiro: bool,
    bridges: Vec<usize>,
    atoms: Set,
}

fn is_saturated(view: &View, atoms: &Set) -> bool {
    ring_edges(view, atoms).into_iter().all(|(a, b)| !view.is_aromatic(a, b) && view.order(a, b) == 1)
}

fn spiro_or_bicyclo(view: &View, rings: &[Set]) -> Option<Bridged> {
    let atoms: Set = rings.iter().flatten().copied().collect();
    if !atoms.iter().all(|atom| view.is(*atom, "C")) || !is_saturated(view, &atoms) {
        return None;
    }
    if let [one, other] = rings {
        if one.intersection(other).count() == 1 {
            let mut bridges = vec![one.len() - 1, other.len() - 1];
            bridges.sort_unstable();
            return Some(Bridged { is_spiro: true, bridges, atoms });
        }
    }
    let heads: Vec<AtomId> =
        atoms.iter().copied().filter(|atom| view.inside(*atom, &atoms).len() >= 3).collect();
    for (i, &a) in heads.iter().enumerate() {
        for &b in &heads[i + 1..] {
            let paths = simple_paths(view, a, b, &atoms);
            for (x, one) in paths.iter().enumerate() {
                for (y, two) in paths.iter().enumerate().skip(x + 1) {
                    for three in &paths[y + 1..] {
                        let mut inner: Vec<AtomId> = [one, two, three]
                            .iter()
                            .flat_map(|path| path[1..path.len() - 1].iter().copied())
                            .collect();
                        let total = inner.len();
                        inner.sort_unstable();
                        inner.dedup();
                        if inner.len() == total && total + 2 == atoms.len() {
                            let mut bridges = vec![one.len() - 2, two.len() - 2, three.len() - 2];
                            bridges.sort_unstable_by(|a, b| b.cmp(a));
                            return Some(Bridged { is_spiro: false, bridges, atoms });
                        }
                    }
                }
            }
        }
    }
    None
}

fn simple_paths(view: &View, start: AtomId, end: AtomId, allowed: &Set) -> Vec<Vec<AtomId>> {
    let mut stack = vec![vec![start]];
    let mut paths = Vec::new();
    while let Some(path) = stack.pop() {
        if paths.len() >= 80 {
            break;
        }
        for next in view.inside(path[path.len() - 1], allowed) {
            if path.contains(&next) {
                continue;
            }
            let longer: Vec<AtomId> = path.iter().copied().chain([next]).collect();
            if next == end {
                paths.push(longer);
            } else {
                stack.push(longer);
            }
        }
    }
    paths.sort_by_key(Vec::len);
    paths
}

impl Engine<'_> {
    pub fn cyclic(&self, some: &[Set], rings: &Rings) -> Named<String> {
        let view = self.view;
        if let [ring] = some {
            if !is_simple_ring(view, ring) {
                return Err(Unsupported);
            }
            let order = ring_order(view, ring);
            return match classify_aromatic(view, ring) {
                Some(info) if info.kind == "benzene" => self.benzene(&order, rings),
                Some(info) => self.heteroaromatic(&info, rings),
                None => {
                    if order.len() == 6 {
                        if let Some(name) = self.benzene_dione(&order, rings)? {
                            return Ok(name);
                        }
                    }
                    self.cycloalkane(&order, rings)
                }
            };
        }
        // Nada de lo que sigue tiene más de cuatro anillos, y buscarlo en un sistema grande no acabaría.
        if some.len() > 4 {
            return Err(Unsupported);
        }
        if let Some(found) = spiro_or_bicyclo(view, some) {
            let parent = parent_name(found.atoms.len(), &[], None, false)?;
            if found.atoms.iter().any(|a| view.heavy(*a).iter().any(|n| !found.atoms.contains(n))) {
                view.vaguely(()); // El nombre no menciona los sustituyentes.
            }
            let bridges: Vec<String> = found.bridges.iter().map(usize::to_string).collect();
            let kind = if found.is_spiro { "spiro" } else { "bicyclo" };
            return Ok(format!("{kind}[{}]{parent}", bridges.join(".")));
        }
        if let Some(found) = fused_hetero(view, some) {
            return self.fused_hetero(&found);
        }
        if let Some(name) = self.pyrene()? {
            return Ok(name);
        }
        if let Some(found) = tricyclic(view, some, self.view.legacy) {
            return self.tricyclic(&found);
        }
        if let Some((atoms, fusion)) = naphthalene(view, some) {
            return self.naphthalene(&atoms, &fusion);
        }
        Err(Unsupported)
    }

    fn cycloalkane(&self, order: &[AtomId], rings: &Rings) -> Named<String> {
        let view = self.view;
        let n = order.len();
        let doubles = |numbering: &[AtomId]| -> Vec<usize> {
            (0..n).filter(|i| view.order(numbering[*i], numbering[(i + 1) % n]) == 2).map(|i| i + 1).collect()
        };
        let known = (0..n).all(|i| matches!(view.order(order[i], order[(i + 1) % n]), 1 | 2));
        if !known || !(3..=8).contains(&n) || !order.iter().all(|atom| view.is(*atom, "C")) {
            return Err(Unsupported);
        }
        let parent = format!("cyclo{}", subs::alkane(n).ok_or(Unsupported)?);
        let on = On::new(Accept::Basic, Some(rings));
        if doubles(order).is_empty() {
            let (_, found) = on.best(view, order, |_, found| Key::by_locants(view, found))?;
            return render(view, &found, (&parent, n), false, &[]);
        }
        let (order, found) =
            on.best(view, order, |order, found| Key::new(view, doubles(order), Vec::new(), found))?;
        let places = doubles(&order);
        let prefix = if places.len() == 1 { "" } else { multiplier(places.len())? };
        let places: Vec<String> = places.iter().map(usize::to_string).collect();
        let parent = format!("{}-{}-{prefix}ene", parent.trim_end_matches("ane"), places.join(","));
        // Con insaturación, la posición 1 no puede omitirse.
        render(view, &found, (&parent, n), !self.view.legacy, &[])
    }

    fn benzene(&self, order: &[AtomId], rings: &Rings) -> Named<String> {
        let view = self.view;
        if let Some(name) = self.benzene_dione(order, rings)? {
            return Ok(name);
        }
        let ring: Set = order.iter().copied().collect();
        let mut groups = Vec::new();
        for &atom in order {
            for next in view.heavy(atom).into_iter().filter(|n| !ring.contains(n)) {
                groups.extend(subs::sulfonic(view, next, &ring).filter(|group| group.parent == atom));
            }
        }
        if groups.len() > 1 {
            return Err(Unsupported);
        }
        let on = On::new(Accept::All, Some(rings));
        let Some(group) = groups.pop() else {
            let (_, found) = on.best(view, order, |_, found| Key::by_locants(view, found))?;
            return render(view, &found, ("benzene", 6), false, &[]);
        };
        let anchor = group.parent;
        let on = on.ignoring(group.atoms);
        let parent = if group.is_acid { "benzenesulfonic acid" } else { "benzenesulfonate" };
        let (_, found) = on.best(view, order, |order, found| {
            if self.view.legacy {
                return Key::by_locants(view, found);
            }
            // El grupo que da el sufijo ocupa siempre la posición 1.
            Key::new(view, vec![usize::from(order[0] != anchor)], Vec::new(), found)
        })?;
        render(view, &found, (parent, 10), !found.is_empty(), &[])
    }

    /// Un solo anillo cuyo grupo principal da el sufijo: `phenol`,
    /// `cyclohexan-1-ol`, `pyridine-3-carboxylic acid`…
    pub fn ring_with_suffix(&self, ring: &Set, rings: &Rings) -> Named<Option<String>> {
        let view = self.view;
        let order = ring_order(view, ring);
        let n = order.len();
        let mut groups: Vec<(usize, AtomId, Set)> = Vec::new();
        for &atom in &order {
            for next in view.heavy(atom).into_iter().filter(|n| !ring.contains(n)) {
                if let Some((rank, atoms)) = suffix_group(view, atom, next) {
                    groups.push((rank, atom, atoms));
                }
            }
        }
        let Some(rank) = groups.iter().map(|(rank, ..)| *rank).min() else { return Ok(None) };
        let (named, _): (Vec<_>, Vec<_>) = groups.into_iter().partition(|(other, ..)| *other == rank);
        let anchors: Vec<AtomId> = named.iter().map(|(_, atom, _)| *atom).collect();
        let suffix = &SUFFIXES[rank];
        let info = classify_aromatic(view, ring);
        let benzene = info.as_ref().is_some_and(|info| info.kind == "benzene");
        let hetero = info.as_ref().filter(|info| info.kind != "benzene");
        if info.is_none() && (!(3..=8).contains(&n) || !order.iter().all(|atom| view.is(*atom, "C"))) {
            return Ok(None);
        }
        let doubles = |order: &[AtomId]| -> Vec<usize> {
            let is_double = |i: &usize| view.order(order[*i], order[(i + 1) % n]) == 2;
            if info.is_some() {
                Vec::new()
            } else {
                (0..n).filter(is_double).map(|i| i + 1).collect()
            }
        };
        if info.is_none() && !(0..n).all(|i| matches!(view.order(order[i], order[(i + 1) % n]), 1 | 2)) {
            return Err(Unsupported);
        }
        let places = |order: &[AtomId]| -> Vec<usize> {
            (0..n).filter(|i| anchors.contains(&order[*i])).map(|i| i + 1).collect()
        };
        let ignored: Set = named.iter().flat_map(|(_, _, atoms)| atoms.iter().copied()).collect();
        let on = On::new(Accept::All, Some(rings)).ignoring(ignored);
        let mut best: Option<(Vec<(usize, usize)>, Key, Vec<AtomId>, Vec<Sub>)> = None;
        for numbering in numberings(&order) {
            let found = on.substituents(view, &numbering)?;
            let at = hetero.map_or(Vec::new(), |info| {
                let is_hetero = |i: &usize| info.hetero.contains(&numbering[*i]);
                hetero_places(view, (0..n).filter(is_hetero).map(|i| (numbering[i], i + 1)).collect())
            });
            let key = Key::new(view, places(&numbering), doubles(&numbering), &found);
            if best.as_ref().is_none_or(|(a, b, ..)| (&at, &key) < (a, b)) {
                best = Some((at, key, numbering, found));
            }
        }
        let (_, _, order, found) = best.ok_or(Unsupported)?;
        if hetero.is_some_and(|info| found.iter().any(|sub| info.hetero.contains(&order[sub.locant - 1]))) {
            return Err(Unsupported);
        }
        let at = places(&order);
        let count = if at.len() > 1 { multiplier(at.len())? } else { "" };
        let locants: Vec<String> = at.iter().map(usize::to_string).collect();
        let size = n + at.len() * suffix.size;
        if at.len() == 1 && benzene {
            return render(view, &found, (suffix.on_benzene, size), true, &[]).map(Some);
        }
        let base = match &info {
            Some(info) => info.kind.to_owned(),
            None => {
                let alkane = format!("cyclo{}", subs::alkane(n).ok_or(Unsupported)?);
                let double: Vec<String> = doubles(&order).iter().map(usize::to_string).collect();
                match double.len() {
                    0 => alkane,
                    many => {
                        let (vowel, prefix) = if many == 1 { ("", "") } else { ("a", multiplier(many)?) };
                        format!("{}{vowel}-{}-{prefix}ene", alkane.trim_end_matches("ane"), double.join(","))
                    }
                }
            }
        };
        let vowel = count.is_empty() && suffix.name.starts_with(['a', 'o']);
        let base = if vowel { base.trim_end_matches('e') } else { &base };
        // Entre el anillo y lo que le sigue hay guion si acaba en número.
        let parent = format!("{base}-{}-{count}{}", locants.join(","), suffix.name);
        render(view, &found, (&parent, size), true, &[]).map(Some)
    }

    /// Átomos con carbonilo hacia fuera del anillo y sus oxígenos.
    fn carbonyls(&self, order: &[AtomId]) -> (Vec<AtomId>, Set) {
        let ring: Set = order.iter().copied().collect();
        let mut atoms = Vec::new();
        let mut oxygens = Set::new();
        for &atom in order {
            let outside: Vec<AtomId> =
                self.view.neighbors(atom).iter().copied().filter(|n| !ring.contains(n)).collect();
            if let [oxygen] = joined(self.view, atom, &outside, "O", 2).as_slice() {
                atoms.push(atom);
                oxygens.insert(*oxygen);
            }
        }
        (atoms, oxygens)
    }

    fn benzene_dione(&self, order: &[AtomId], rings: &Rings) -> Named<Option<String>> {
        let (atoms, oxygens) = self.carbonyls(order);
        if atoms.len() != 2 {
            return Ok(None);
        }
        if !self.view.legacy {
            // Es una quinona sólo si el resto del anillo está insaturado.
            let n = order.len();
            let doubles = (0..n).filter(|i| self.view.order(order[*i], order[(i + 1) % n]) == 2).count();
            if doubles != 2 || !order.iter().all(|atom| self.view.is(*atom, "C")) {
                return Err(Unsupported);
            }
        }
        let places = |order: &[AtomId]| -> Vec<usize> {
            (0..order.len()).filter(|i| atoms.contains(&order[*i])).map(|i| i + 1).collect()
        };
        let on = On::new(Accept::All, Some(rings)).ignoring(oxygens);
        let (order, found) =
            on.best(self.view, order, |order, found| Key::new(self.view, places(order), Vec::new(), found))?;
        let at = places(&order);
        let parent = format!("benzene-{},{}-dione", at[0], at[1]);
        render(self.view, &found, (&parent, 8), !found.is_empty(), &[]).map(Some)
    }

    fn heteroaromatic(&self, info: &Aromatic, rings: &Rings) -> Named<String> {
        let view = self.view;
        let on = On::new(Accept::Hetero, Some(rings));
        let mut best: Option<(Vec<(usize, usize)>, Key, Vec<Sub>, Vec<AtomId>)> = None;
        let starts = if view.legacy { &info.preferred } else { &info.hetero };
        for numbering in numberings(&info.order).filter(|order| starts.contains(&order[0])) {
            let found = on.substituents(view, &numbering)?;
            let hetero: Vec<usize> =
                (0..numbering.len()).filter(|i| info.hetero.contains(&numbering[*i])).collect();
            let places = if view.legacy {
                hetero.iter().map(|i| (hetero_priority(view, numbering[*i]), i + 1)).collect()
            } else {
                hetero_places(view, hetero.iter().map(|i| (numbering[*i], i + 1)).collect())
            };
            let key = Key::new(view, hetero.iter().map(|i| i + 1).collect(), Vec::new(), &found);
            if best.as_ref().is_none_or(|(a, b, ..)| (&places, &key) < (a, b)) {
                best = Some((places, key, found, numbering));
            }
        }
        let (_, _, found, order) = best.ok_or(Unsupported)?;
        // El heteroátomo manda en la numeración del heterociclo: en la
        // piridina el nitrógeno es el uno.
        view.number(order.iter().enumerate().map(|(index, atom)| (*atom, index + 1)));
        let several = info.hetero.len() > 1 && !self.view.legacy;
        render(view, &found, (info.kind, info.order.len()), several, &[])
    }

    fn naphthalene(&self, atoms: &Set, fusion: &Set) -> Named<String> {
        let view = self.view;
        let edges: BTreeSet<Edge> = ring_edges(view, fusion);
        let order = perimeter(view, atoms, &edges);
        if order.is_empty() {
            return Err(Unsupported);
        }
        let maps = naphthalene_locants(&order, fusion);
        let (carbonyls, oxygens) = self.carbonyls(&order);
        let is_dione =
            carbonyls.len() == 2 && maps.iter().any(|map| carbonyls.iter().all(|a| map.contains_key(a)));
        let ring: Set = atoms.clone();
        let mut found = Vec::new();
        for &atom in &ring {
            for next in view.heavy(atom).into_iter().filter(|n| !ring.contains(n)) {
                if is_dione && oxygens.contains(&next) {
                    continue;
                }
                if fusion.contains(&atom) {
                    return Err(Unsupported);
                }
                found.push((atom, simple_name(view, next, &ring)?));
            }
        }
        if !self.view.legacy {
            // Tetralina, decalina y parecidos no son naftaleno.
            let edges = ring_edges(view, &ring);
            let (flagged, plain): (Vec<Edge>, Vec<Edge>) =
                edges.into_iter().partition(|(a, b)| view.is_aromatic(*a, *b));
            let doubles = plain.into_iter().filter(|(a, b)| view.order(*a, *b) == 2).count();
            let complete = match (flagged.len(), is_dione) {
                (0, false) => doubles == 5,
                (0, true) => doubles == 4,
                (6, true) => doubles == 1,
                (11, false) => true,
                _ => false,
            };
            if !complete {
                return Err(Unsupported);
            }
        }
        let mut best: Option<(Key, String)> = None;
        for map in maps {
            let places: Vec<usize> = carbonyls.iter().filter_map(|atom| map.get(atom).copied()).collect();
            if is_dione && places.len() != 2 {
                continue;
            }
            let named = placed(&found, &map)?;
            let (key, name) = if is_dione {
                let mut places = places;
                places.sort_unstable();
                let parent = format!("naphthalene-{},{}-dione", places[0], places[1]);
                (
                    Key::new(view, places, Vec::new(), &named),
                    render(view, &named, (&parent, 12), !named.is_empty(), &[])?,
                )
            } else {
                (Key::by_locants(view, &named), render(view, &named, ("naphthalene", 10), true, &[])?)
            };
            if best.as_ref().is_none_or(|(other, _)| key < *other) {
                best = Some((key, name));
            }
        }
        Ok(best.map_or_else(|| "naphthalene".into(), |(_, name)| name))
    }

    fn tricyclic(&self, found: &Tricyclic) -> Named<String> {
        let view = self.view;
        let fusion: Set = found.edges.iter().flat_map(|(a, b)| [*a, *b]).collect();
        let order = perimeter(view, &found.atoms, &found.edges);
        if order.is_empty() {
            return Err(Unsupported);
        }
        let named = on_fused(view, &found.atoms, &fusion)?;
        let maps = if self.view.legacy {
            let forward = from(&order, *fusion.first().ok_or(Unsupported)?);
            let backward: Vec<AtomId> = forward.iter().rev().copied().collect();
            vec![numbered(&forward, &fusion), numbered(&backward, &fusion)]
        } else {
            tricyclic_locants(&order, &fusion, found.is_linear)
        };
        self.fused(&named, &maps, (if found.is_linear { "anthracene" } else { "phenanthrene" }, 14))
    }

    fn fused(&self, found: &[(AtomId, String)], maps: &[Locants], parent: (&str, usize)) -> Named<String> {
        let view = self.view;
        let mut best: Option<(Key, Vec<Sub>)> = None;
        for map in maps {
            let subs = placed(found, map)?;
            let key = Key::by_locants(view, &subs);
            if best.as_ref().is_none_or(|(other, _)| key < *other) {
                best = Some((key, subs));
            }
        }
        render(self.view, &best.map(|(_, subs)| subs).unwrap_or_default(), parent, true, &[])
    }

    fn fused_hetero(&self, info: &FusedHetero) -> Named<String> {
        let view = self.view;
        let order = perimeter(view, &info.atoms, &ring_edges(view, &info.fusion));
        if order.is_empty() || info.hetero.iter().any(|atom| info.fusion.contains(atom)) {
            return Err(Unsupported);
        }
        let forbidden: Set = info.fusion.iter().chain(&info.hetero).copied().collect();
        let found = on_fused(view, &info.atoms, &forbidden)?;
        let starts: Vec<AtomId> = if self.view.legacy {
            vec![info.hetero[0]]
        } else {
            // El 1 (o el C1 de la isoquinolina) va junto a un átomo de fusión.
            order
                .iter()
                .copied()
                .filter(|atom| !info.fusion.contains(atom))
                .filter(|atom| view.neighbors(*atom).iter().any(|n| info.fusion.contains(n)))
                .collect()
        };
        let mut best: Option<(Vec<(usize, usize)>, Key, Vec<Sub>)> = None;
        for start in starts {
            let forward = from(&order, start);
            let mut backward = vec![start];
            backward.extend(forward[1..].iter().rev());
            for sequence in [forward, backward] {
                if !self.view.legacy && info.fusion.contains(&sequence[1]) {
                    continue;
                }
                let map = numbered(&sequence, &info.fusion);
                let places = if view.legacy {
                    info.hetero.iter().map(|atom| (map[atom], 0)).collect()
                } else {
                    hetero_places(view, info.hetero.iter().map(|atom| (*atom, map[atom])).collect())
                };
                let subs = placed(&found, &map)?;
                let key = Key::by_locants(view, &subs);
                if best.as_ref().is_none_or(|(a, b, _)| (&places, &key) < (a, b)) {
                    best = Some((places, key, subs));
                }
            }
        }
        render(view, &best.ok_or(Unsupported)?.2, (info.kind, info.atoms.len()), true, &[])
    }
}
