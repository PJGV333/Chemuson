//! Nombres de lo que cuelga de la cadena o el anillo principal.

use std::collections::BTreeMap;

use chemuson_document::AtomId;

use super::view::{is_aromatic, Named, Rings, Set, Unsupported, View};

const ALKYL: [&str; 20] = [
    "methyl",
    "ethyl",
    "propyl",
    "butyl",
    "pentyl",
    "hexyl",
    "heptyl",
    "octyl",
    "nonyl",
    "decyl",
    "undecyl",
    "dodecyl",
    "tridecyl",
    "tetradecyl",
    "pentadecyl",
    "hexadecyl",
    "heptadecyl",
    "octadecyl",
    "nonadecyl",
    "eicosyl",
];

pub fn alkyl(length: usize) -> Option<&'static str> {
    ALKYL.get(length.checked_sub(1)?).copied()
}

/// `propyl` → `propane`.
pub fn alkane(length: usize) -> Option<String> {
    alkyl(length).map(|name| format!("{}ane", &name[..name.len() - 2]))
}

pub fn halogen(element: &str) -> Option<&'static str> {
    Some(match element {
        "F" => "fluoro",
        "Cl" => "chloro",
        "Br" => "bromo",
        "I" => "iodo",
        _ => return None,
    })
}

fn with(set: &Set, extra: impl IntoIterator<Item = AtomId>) -> Set {
    set.iter().copied().chain(extra).collect()
}

fn only<T: Copy>(list: &[T]) -> Option<T> {
    match list {
        [one] => Some(*one),
        _ => None,
    }
}

type Branch = BTreeMap<AtomId, Set>;

fn collect_branch(view: &View, start: AtomId, parent_set: &Set) -> Named<Branch> {
    if parent_set.contains(&start) {
        return Err(Unsupported);
    }
    let mut branch = Branch::new();
    let mut from = BTreeMap::from([(start, None)]);
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        if !view.is(node, "C") {
            return Err(Unsupported);
        }
        branch.entry(node).or_default();
        if branch.len() > 8 {
            return Err(Unsupported);
        }
        // Una rama que vuelve a la estructura principal no es un sustituyente.
        if !view.legacy && view.inside(node, parent_set).len() > usize::from(node == start) {
            return Err(Unsupported);
        }
        for next in view.heavy(node).into_iter().filter(|n| !parent_set.contains(n)) {
            if !view.is(next, "C") || view.order(node, next) != 1 {
                return Err(Unsupported);
            }
            branch.entry(node).or_default().insert(next);
            match from.get(&next) {
                None => {
                    from.insert(next, Some(node));
                    stack.push(next);
                }
                Some(_) if from[&node] != Some(next) => return Err(Unsupported),
                Some(_) => {}
            }
        }
    }
    Ok(branch)
}

/// Corrige el nombre de un sustituyente según cómo esté unido: un =CH2 es
/// `methylidene`, no `methyl`, y un ≡CH es `methylidyne`. Nombrarlo como
/// alquilo describía otra molécula, y sin avisar. En modo antiguo se conserva
/// el nombre que daba la versión en Python.
pub fn attached(view: &View, atom: AtomId, next: AtomId, name: String) -> Named<String> {
    let order = view.order(atom, next);
    if view.legacy || !view.is(next, "C") || order < 2 {
        return Ok(name);
    }
    match (name.strip_suffix("yl"), order) {
        (Some(stem), 2) => Ok(format!("{stem}ylidene")),
        (Some(stem), 3) => Ok(format!("{stem}ylidyne")),
        _ => Err(Unsupported),
    }
}

pub fn alkyl_name(view: &View, start: AtomId, parent_set: &Set) -> Named<String> {
    let branch = collect_branch(view, start, parent_set)?;
    if let Some(name) = branched(start, &branch) {
        return Ok(name);
    }
    if branch.values().all(|around| around.len() <= 2) {
        return alkyl(branch.len()).map(str::to_owned).ok_or(Unsupported);
    }
    Err(Unsupported)
}

fn branched(root: AtomId, branch: &Branch) -> Option<String> {
    let total = branch.len();
    let degree = |atom: &AtomId| branch[atom].len();
    let around = &branch[&root];
    let leaves = around.iter().filter(|n| degree(n) == 1).count();
    let chain: Vec<AtomId> = around.iter().copied().filter(|n| degree(n) == 2).collect();
    let prefixed = |prefix: &str| alkyl(total).map(|base| format!("{prefix}-{base}"));
    if total == 3 && around.len() == 2 && leaves == 2 {
        return Some("isopropyl".into());
    }
    if (4..=8).contains(&total) && around.len() == 2 && leaves == 1 {
        if let Some(next) = only(&chain) {
            if linear_length(branch, next, root).is_some_and(|n| n + 2 == total) {
                return prefixed("sec");
            }
        }
    }
    if total == 4 && around.len() == 3 && leaves == 3 {
        return Some("tert-butyl".into());
    }
    if (4..=8).contains(&total) && around.len() == 3 && leaves == 2 {
        if let Some(next) = only(&chain) {
            if linear_length(branch, next, root).is_some_and(|n| n + 3 == total) {
                return prefixed("tert");
            }
        }
    }
    if around.len() != 1 {
        return None;
    }
    let next = *around.first()?;
    if total == 5 && degree(&next) == 4 {
        return Some("neopentyl".into());
    }
    if (4..=8).contains(&total) && is_iso(root, branch) {
        return if total == 5 {
            Some("isoamyl".into())
        } else {
            alkyl(total).map(|base| format!("iso{base}"))
        };
    }
    None
}

fn linear_length(branch: &Branch, start: AtomId, previous: AtomId) -> Option<usize> {
    let (mut length, mut previous, mut current) = (1, previous, start);
    loop {
        let next: Vec<AtomId> = branch[&current].iter().copied().filter(|n| *n != previous).collect();
        match next.as_slice() {
            [] => return (branch[&current].len() == 1).then_some(length),
            [one] if branch[&current].len() <= 2 => (previous, current) = (current, *one),
            _ => return None,
        }
        length += 1;
    }
}

fn is_iso(root: AtomId, branch: &Branch) -> bool {
    let forks: Vec<AtomId> =
        branch.iter().filter(|(_, around)| around.len() == 3).map(|(id, _)| *id).collect();
    let Some(fork) = only(&forks) else { return false };
    let (mut current, mut previous) = (root, None);
    let mut visited = Set::from([root]);
    while current != fork {
        let next: Vec<AtomId> = branch[&current].iter().copied().filter(|n| Some(*n) != previous).collect();
        let Some(one) = only(&next) else { return false };
        (previous, current) = (Some(current), one);
        if !visited.insert(current) {
            return false;
        }
    }
    let exits: Vec<AtomId> = branch[&fork].iter().copied().filter(|n| Some(*n) != previous).collect();
    exits.len() == 2 && exits.iter().all(|n| branch[n].len() == 1)
}

/// Longitud de una cadena de carbonos sin ramas ni insaturaciones.
pub fn linear_alkyl(view: &View, start: AtomId, blocked: &Set) -> Named<usize> {
    if blocked.contains(&start) {
        return Err(Unsupported);
    }
    let mut visited = Set::new();
    let (mut current, mut previous) = (start, None);
    loop {
        if !visited.insert(current) || !view.is(current, "C") {
            return Err(Unsupported);
        }
        if !view.legacy && view.inside(current, blocked).len() > usize::from(current == start) {
            return Err(Unsupported);
        }
        let mut next = Vec::new();
        for n in view.heavy(current).into_iter().filter(|n| !blocked.contains(n) && Some(*n) != previous) {
            if !view.is(n, "C") || view.order(current, n) != 1 {
                return Err(Unsupported);
            }
            next.push(n);
        }
        match next.as_slice() {
            [] => return Ok(visited.len()),
            [one] => (previous, current) = (Some(current), *one),
            _ => return Err(Unsupported),
        }
    }
}

fn in_parent(around: &[AtomId], parent: &Set) -> Vec<AtomId> {
    around.iter().copied().filter(|n| parent.contains(n)).collect()
}

fn outside(around: &[AtomId], parent: &Set) -> Vec<AtomId> {
    around.iter().copied().filter(|n| !parent.contains(n)).collect()
}

/// Vecinos de `atom` del elemento dado y unidos con ese orden.
pub fn joined(view: &View, atom: AtomId, among: &[AtomId], element: &str, order: i32) -> Vec<AtomId> {
    among.iter().copied().filter(|n| view.is(*n, element) && view.order(atom, *n) == order).collect()
}

pub fn ring(view: &View, start: AtomId, parent: &Set, rings: Option<&Rings>) -> Option<String> {
    let rings = rings?;
    for ring in rings.of(start).filter(|ring| ring.is_disjoint(parent)) {
        match rings.kind(ring) {
            Some("benzene") => return Some("phenyl".into()),
            Some("cyclohexane") => return Some("cyclohexyl".into()),
            _ => {}
        }
    }
    if !view.is(start, "C") || rings.of(start).next().is_some() {
        return None;
    }
    let around = view.heavy(start);
    if around.len() != 2 || in_parent(&around, parent).is_empty() {
        return None;
    }
    let far = *outside(&around, parent).first()?;
    let phenyl = rings.of(far).any(|ring| ring.is_disjoint(parent) && rings.kind(ring) == Some("benzene"));
    (phenyl && view.order(start, far) == 1).then(|| "benzyl".into())
}

pub fn halomethyl(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = outside(view.neighbors(start), parent);
    let halogens: Vec<&str> = around.iter().filter_map(|n| halogen(view.element(*n))).collect();
    let name = only(&halogens)?;
    if around.iter().any(|n| view.is(*n, "C")) {
        return None;
    }
    let plain = around.iter().all(|n| view.is(*n, "H") || halogen(view.element(*n)).is_some());
    let text = format!("{name}methyl");
    Some(if plain { text } else { view.vaguely(text) })
}

pub fn alkoxy(view: &View, start: AtomId, parent: &Set) -> Named<Option<String>> {
    let around = view.heavy(start);
    if around.len() != 2 {
        return Ok(None);
    }
    let (Some(near), Some(far)) =
        (in_parent(&around, parent).first().copied(), outside(&around, parent).first().copied())
    else {
        return Ok(None);
    };
    if view.order(start, near) != 1 || view.order(start, far) != 1 {
        return Err(Unsupported);
    }
    let length = linear_alkyl(view, far, &with(parent, [start]))?;
    let name = alkyl(length).filter(|_| length <= 10).ok_or(Unsupported)?;
    Ok(Some(format!("{}oxy", &name[..name.len() - 2])))
}

pub fn nitro(view: &View, start: AtomId, parent: &Set) -> Named<Option<String>> {
    let around = view.heavy(start);
    if view.hydrogens(start) != 0 || around.len() != 3 || in_parent(&around, parent).is_empty() {
        return Ok(None);
    }
    let oxygens: Vec<AtomId> = around.into_iter().filter(|n| view.is(*n, "O")).collect();
    if oxygens.len() != 2 {
        return Ok(None);
    }
    if oxygens.iter().any(|o| !matches!(view.order(start, *o), 1 | 2)) {
        return Err(Unsupported);
    }
    // Dos oxígenos con más vecinos o hidrógenos no son un nitro.
    if oxygens.iter().any(|o| view.heavy(*o).len() != 1 || view.hydrogens(*o) != 0) {
        view.vaguely(());
    }
    Ok(Some("nitro".into()))
}

pub fn amino(view: &View, start: AtomId, parent: &Set) -> Named<Option<String>> {
    let around = view.heavy(start);
    let Some(near) = only(&around).filter(|n| parent.contains(n)) else { return Ok(None) };
    if view.hydrogens(start) < 1 {
        return Ok(None);
    }
    if view.order(start, near) != 1 {
        return Err(Unsupported);
    }
    if view.charge(start) != 0 {
        view.vaguely(());
    }
    Ok(Some("amino".into()))
}

/// Acilo unido por oxígeno: `acetoxy`, `benzoyloxy`…
pub fn ester(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    if around.len() != 2 {
        return None;
    }
    let near = *in_parent(&around, parent).first()?;
    let carbonyl = *outside(&around, parent).first()?;
    if !view.is(carbonyl, "C") || view.order(start, near) != 1 || view.order(start, carbonyl) != 1 {
        return None;
    }
    let beyond: Vec<AtomId> = view.neighbors(carbonyl).iter().copied().filter(|n| *n != start).collect();
    let doubles = joined(view, carbonyl, &outside(&beyond, parent), "O", 2);
    let oxygen = only(&doubles)?;
    let acyl: Vec<AtomId> = beyond.into_iter().filter(|n| *n != oxygen && !view.is(*n, "H")).collect();
    let anchor = match acyl.as_slice() {
        [] => return Some("formyloxy".into()),
        [one] if view.is(*one, "C") => *one,
        _ => return None,
    };
    if is_benzene_atom(view, anchor) {
        let plain = view
            .rings()
            .iter()
            .filter(|r| r.contains(&anchor))
            .all(|r| r.iter().all(|atom| *atom == anchor || view.heavy(*atom).len() == 2));
        return Some(if plain { "benzoyloxy".into() } else { view.vaguely("benzoyloxy".into()) });
    }
    let length = linear_alkyl(view, anchor, &with(parent, [start, carbonyl, oxygen])).ok()?;
    Some(match length {
        1 => "acetoxy".into(),
        2 => "propionyloxy".into(),
        3 => "butyryloxy".into(),
        4 => "valeryloxy".into(),
        _ => format!("{}oyloxy", alkane(length + 1)?.trim_end_matches('e')),
    })
}

fn is_benzene_atom(view: &View, atom: AtomId) -> bool {
    view.rings().iter().any(|ring| {
        ring.contains(&atom)
            && ring.len() == 6
            && ring.iter().all(|n| view.is(*n, "C"))
            && is_aromatic(view, ring)
    })
}

pub fn amide(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    if in_parent(&around, parent).is_empty() {
        return None;
    }
    if view.is(start, "C") {
        only(&joined(view, start, &around, "O", 2))?;
        let nitrogen = only(&joined(view, start, &around, "N", 1))?;
        if view.hydrogens(nitrogen) < 1 {
            return None;
        }
        let extras: Vec<AtomId> = view.heavy(nitrogen).into_iter().filter(|n| *n != start).collect();
        return match extras.as_slice() {
            [] => Some(view.vaguely("amido".into())),
            [one] if view.is(*one, "C") => Some(view.vaguely("acylamido".into())),
            _ => None,
        };
    }
    if view.is(start, "N") && around.len() >= 2 {
        let carbonyl = |carbon: &AtomId| joined(view, *carbon, view.neighbors(*carbon), "O", 2).len() == 1;
        if joined(view, start, &around, "C", 1).iter().any(carbonyl) {
            return Some(view.vaguely("acylamido".into()));
        }
    }
    None
}

pub fn cyano(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    if around.len() != 2 || in_parent(&around, parent).is_empty() {
        return None;
    }
    let nitrogen = *joined(view, start, &outside(&around, parent), "N", 3).first()?;
    (view.heavy(nitrogen) == [start]).then(|| "cyano".into())
}

pub fn isotope(view: &View, atom: AtomId) -> Option<String> {
    let mass = view.isotope(atom)?;
    Some(match (view.element(atom), mass) {
        ("H", 2) => "deuterio".into(),
        ("H", 3) => "tritio".into(),
        (element, _) => format!("({mass}{element})"),
    })
}

pub fn oxyl(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    (view.has_radical(start) && only(&around).is_some_and(|n| parent.contains(&n))).then(|| "oxyl".into())
}

pub fn azido(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    only(&in_parent(&around, parent))?;
    let nitrogens: Vec<AtomId> = outside(&around, parent).into_iter().filter(|n| view.is(*n, "N")).collect();
    let second = only(&nitrogens)?;
    let tail: Vec<AtomId> =
        view.heavy(second).into_iter().filter(|n| *n != start && view.is(*n, "N")).collect();
    let third = only(&tail)?;
    if view.heavy(third) != [second] {
        return None;
    }
    let orders = [view.order(start, second), view.order(second, third)];
    orders.iter().all(|order| matches!(order, 1 | 2)).then(|| "azido".into())
}

pub fn peroxy(view: &View, start: AtomId, parent: &Set) -> Option<String> {
    let around = view.heavy(start);
    only(&in_parent(&around, parent))?;
    let oxygens: Vec<AtomId> = outside(&around, parent).into_iter().filter(|n| view.is(*n, "O")).collect();
    let second = only(&oxygens)?;
    (view.order(start, second) == 1).then(|| view.vaguely("peroxy".into()))
}

/// Azufre unido a la estructura principal: tiol, sulfonamida, sulfona…
pub fn sulfur(view: &View, start: AtomId, parent: &Set) -> Named<String> {
    let around = view.heavy(start);
    let near = in_parent(&around, parent);
    let Some(anchor) = only(&near) else { return Err(Unsupported) };
    if around.len() == 1 && view.order(start, anchor) == 1 && view.hydrogens(start) >= 1 {
        return Ok("mercapto".into());
    }
    let all_doubles = joined(view, start, &around, "O", 2);
    let nitrogens = joined(view, start, &around, "N", 1);
    if all_doubles.len() == 2 && nitrogens.len() == 1 {
        return Ok(view.vaguely("sulfonamido".into()));
    }
    let doubles = joined(view, start, &outside(&around, parent), "O", 2);
    let base = match doubles.len() {
        1 => "sulfinyl",
        2 => "sulfonyl",
        _ if around.len() == 2 => return Ok(view.vaguely("thio".into())),
        _ => return Err(Unsupported),
    };
    let rest: Vec<AtomId> = around.iter().copied().filter(|n| *n != anchor && !doubles.contains(n)).collect();
    if let Some(carbon) = only(&rest).filter(|n| view.is(*n, "C")) {
        let blocked = with(parent, doubles.iter().copied().chain([start]));
        if let Some(name) = linear_alkyl(view, carbon, &blocked).ok().filter(|n| *n <= 6).and_then(alkyl) {
            return Ok(format!("{name}{base}"));
        }
    }
    Ok(view.vaguely(base.into()))
}

pub struct Sulfonic {
    pub parent: AtomId,
    pub is_acid: bool,
    /// El azufre y sus oxígenos.
    pub atoms: Set,
}

pub fn sulfonic(view: &View, sulfur: AtomId, parent: &Set) -> Option<Sulfonic> {
    if !view.is(sulfur, "S") {
        return None;
    }
    let around = view.heavy(sulfur);
    let near = only(&in_parent(&around, parent))?;
    let doubles = joined(view, sulfur, &around, "O", 2);
    let oxygen = only(&joined(view, sulfur, &around, "O", 1))?;
    if doubles.len() != 2 {
        return None;
    }
    let is_acid = view.hydrogens(oxygen) >= 1;
    if !is_acid && view.charge(oxygen) > -1 {
        return None;
    }
    Some(Sulfonic { parent: near, is_acid, atoms: doubles.into_iter().chain([oxygen, sulfur]).collect() })
}
