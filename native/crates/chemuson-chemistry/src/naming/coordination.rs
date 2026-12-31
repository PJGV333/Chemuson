//! Complejos sencillos de un solo metal.

use std::collections::BTreeMap;

use chemuson_document::AtomId;

use super::substituents::halogen;
use super::view::{Set, View};

struct Ligand {
    name: &'static str,
    charge: i32,
    atoms: Set,
    anchor: AtomId,
}

fn metal_name(element: &str) -> Option<&'static str> {
    Some(match element {
        "Fe" => "iron",
        "Ni" => "nickel",
        "Co" => "cobalt",
        "Cu" => "copper",
        "Zn" => "zinc",
        "Pt" => "platinum",
        "Pd" => "palladium",
        "Ag" => "silver",
        "Au" => "gold",
        _ => return None,
    })
}

pub fn name(view: &View) -> Option<String> {
    let metals: Vec<AtomId> = view.atoms().filter(|a| metal_name(view.element(*a)).is_some()).collect();
    let [metal] = metals.as_slice() else { return None };
    let metal = *metal;
    let mut ligands = cyclopentadienyls(view, metal);
    let mut used: Set = ligands.iter().flat_map(|ligand| ligand.atoms.iter().copied()).collect();
    for next in view.heavy(metal) {
        let atoms = without_metal(view, next, metal);
        if !atoms.is_disjoint(&used) {
            continue;
        }
        used.extend(&atoms);
        ligands.push(classify(view, metal, next, atoms)?);
    }
    // Un ciclopentadienilo con algo puesto no es un ciclopentadienilo.
    let counted: usize = ligands.iter().map(|ligand| ligand.atoms.len()).sum();
    if ligands.is_empty()
        || (!view.legacy && counted + 1 != view.atoms().filter(|atom| !view.is(*atom, "H")).count())
    {
        return None;
    }
    let mut groups: BTreeMap<&str, Vec<AtomId>> = BTreeMap::new();
    for ligand in &ligands {
        groups.entry(ligand.name).or_default().push(ligand.anchor);
    }
    let mut text = String::new();
    for (name, anchors) in &groups {
        let is_complex = name.contains('η');
        let count = anchors.len();
        let word = match (count, is_complex) {
            (1, _) => "",
            (2..=6, false) => ["di", "tri", "tetra", "penta", "hexa"][count - 2],
            (2..=6, true) => ["bis", "tris", "tetrakis", "pentakis", "hexakis"][count - 2],
            _ => return None,
        };
        text += &if is_complex && count > 1 { format!("{word}({name})") } else { format!("{word}{name}") };
    }
    let mut prefix = "";
    if ligands.len() == 4 {
        // La primera pareja según el orden en que aparecen los ligandos.
        let twin = ligands.iter().find(|ligand| groups[ligand.name].len() == 2);
        if let Some(pair) = twin.map(|ligand| &groups[ligand.name]) {
            prefix = if angle(view, metal, pair[0], pair[1]) >= 150.0 { "trans-" } else { "cis-" };
        }
    }
    let state = view.charge(metal) - ligands.iter().map(|ligand| ligand.charge).sum::<i32>();
    Some(format!("{prefix}{text}{}({})", metal_name(view.element(metal))?, roman(state)))
}

fn without_metal(view: &View, start: AtomId, metal: AtomId) -> Set {
    let mut visited = Set::new();
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        if atom != metal && visited.insert(atom) {
            stack.extend(view.heavy(atom));
        }
    }
    visited
}

fn classify(view: &View, metal: AtomId, anchor: AtomId, atoms: Set) -> Option<Ligand> {
    let others: Vec<AtomId> = atoms.iter().copied().filter(|atom| *atom != anchor).collect();
    let (name, charge) = match (view.element(anchor), others.as_slice()) {
        (element, []) => match (halogen(element), element) {
            (Some(name), _) => (name, -1),
            (_, "N") if view.heavy(anchor) == [metal] && view.hydrogens(anchor) >= 3 => ("ammine", 0),
            (_, "O") if view.heavy(anchor) == [metal] && view.hydrogens(anchor) >= 2 => ("aqua", 0),
            _ => return None,
        },
        ("C", [other]) => match (view.element(*other), view.order(anchor, *other)) {
            ("O", 2 | 3) => ("carbonyl", 0),
            ("N", 3) => ("cyano", -1),
            _ => return None,
        },
        _ => return None,
    };
    Some(Ligand { name, charge, atoms, anchor })
}

fn cyclopentadienyls(view: &View, metal: AtomId) -> Vec<Ligand> {
    let carbons: Set = view.neighbors(metal).iter().copied().filter(|n| view.is(*n, "C")).collect();
    let around = |atom: AtomId| -> Vec<AtomId> {
        view.inside(atom, &carbons).into_iter().filter(|n| view.is_aromatic(atom, *n)).collect()
    };
    let mut seen = Set::new();
    let mut found = Vec::new();
    for &atom in &carbons {
        let mut ring = Set::new();
        let mut stack = vec![atom];
        while let Some(current) = stack.pop() {
            if seen.insert(current) {
                ring.insert(current);
                stack.extend(around(current));
            }
        }
        if ring.len() == 5 && ring.iter().all(|a| around(*a).len() == 2) {
            found.push(Ligand { name: "η5-cyclopentadienyl", charge: -1, atoms: ring, anchor: atom });
        }
    }
    found
}

fn angle(view: &View, center: AtomId, a: AtomId, b: AtomId) -> f64 {
    let place = |id| view.graph.atom(id).map_or((0.0, 0.0), |atom| (atom.x, atom.y));
    let (o, p, q) = (place(center), place(a), place(b));
    let (u, v) = ((p.0 - o.0, p.1 - o.1), (q.0 - o.0, q.1 - o.1));
    let size = u.0.hypot(u.1) * v.0.hypot(v.1);
    if size <= 1e-9 {
        return 0.0;
    }
    ((u.0 * v.0 + u.1 * v.1) / size).clamp(-1.0, 1.0).acos().to_degrees()
}

fn roman(value: i32) -> String {
    const TABLE: [(i32, &str); 5] = [(10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")];
    if value == 0 {
        return "0".into();
    }
    let mut left = value.abs();
    let mut text = String::from(if value < 0 { "-" } else { "" });
    for (size, letters) in TABLE {
        while left >= size {
            text += letters;
            left -= size;
        }
    }
    text
}
