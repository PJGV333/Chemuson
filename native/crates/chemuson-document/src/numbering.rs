//! Números de átomos y de estructuras, calculados a partir del dibujo.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::graph::{Atom, AtomId, Bond, MolGraph};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Numbering {
    #[default]
    Off,
    Atoms,
    Structures,
    Both,
}

impl Numbering {
    pub fn is_off(&self) -> bool {
        *self == Numbering::Off
    }

    pub fn atoms(self) -> bool {
        matches!(self, Numbering::Atoms | Numbering::Both)
    }

    pub fn structures(self) -> bool {
        matches!(self, Numbering::Structures | Numbering::Both)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Numbers {
    pub atoms: BTreeMap<AtomId, usize>,
    /// Número de cada estructura en todos sus átomos.
    pub structures: BTreeMap<AtomId, usize>,
}

/// Lo que se sabe de un número que puso el motor de nombres y no quien dibuja.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mark {
    /// A qué profundidad del nombre: 0 es el progenitor, 1 lo que cuelga de él…
    pub level: u8,
    /// La molécula de la que era, según [`imprint`]. Si la de ahora es otra, el número ya no vale.
    pub of: u64,
}

/// El color de un nivel. El primero es el del progenitor y no se repite: pasado el último se vuelve al
/// segundo, para que nada que cuelgue se confunda con él.
pub fn level_color(colors: &[String], level: usize) -> Option<&str> {
    let at = match colors.len() {
        0 => return None,
        1 => 0,
        count if level < count => level,
        count => 1 + (level - 1) % (count - 1),
    };
    Some(&colors[at])
}

fn mix(seed: u64, value: u64) -> u64 {
    // splitmix64: lo mismo en cualquier máquina y versión, porque se guarda en el archivo.
    let mut z = (seed ^ value).wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn word(text: &str) -> u64 {
    text.bytes().fold(7, |seed, byte| mix(seed, u64::from(byte)))
}

/// Un enlace visto desde uno de sus átomos: la cuña no es la misma por la punta que por el otro lado.
fn seen_from(bond: &Bond, atom: AtomId) -> u64 {
    let drawn = mix(word(&format!("{:?}", bond.style)), word(&format!("{:?}", bond.stereo)));
    let plain = bond.style == Default::default() && bond.stereo == Default::default();
    mix(drawn, bond.order as u64 * 4 + u64::from(!plain && bond.a1_id == atom))
}

/// Una cifra de la molécula de cada átomo: cambia al cambiar un elemento, una carga, un enlace, una cuña
/// o el lado de un doble enlace, y no al moverla, girarla, copiarla o guardarla.
pub fn imprint(graph: &MolGraph) -> BTreeMap<AtomId, u64> {
    let mut out = BTreeMap::new();
    for component in graph.components() {
        let atoms: Vec<AtomId> = component.iter().copied().collect();
        let mut kind: BTreeMap<AtomId, u64> = BTreeMap::new();
        for atom in atoms.iter().filter_map(|id| graph.atom(*id)) {
            let mut seed = word(&atom.element);
            for value in [atom.charge, atom.isotope.unwrap_or(-1), atom.radical_electrons] {
                seed = mix(seed, value as u64);
            }
            kind.insert(atom.id, mix(seed, atom.explicit_h.unwrap_or(-1) as u64));
        }
        // Cada vuelta mira un enlace más lejos; con las de media molécula cada átomo la ha visto entera.
        for _ in 0..(atoms.len() / 2 + 1).min(24) {
            let next = atoms.iter().map(|id| {
                let around =
                    graph.neighbors(*id).map(|(bond, other)| mix(seen_from(bond, *id), kind[&other.id]));
                (*id, mix(kind[id], around.fold(0, u64::wrapping_add)))
            });
            kind = next.collect();
        }
        let mut whole = kind.values().copied().fold(atoms.len() as u64, u64::wrapping_add);
        for bond in graph.bonds().filter(|bond| bond.order == 2 && component.contains(&bond.a1_id)) {
            whole = whole.wrapping_add(sides(graph, bond, &kind));
        }
        out.extend(atoms.into_iter().map(|id| (id, whole)));
    }
    out
}

/// Qué vecinos de un doble enlace quedan al mismo lado.
fn sides(graph: &MolGraph, bond: &Bond, kind: &BTreeMap<AtomId, u64>) -> u64 {
    let (Some(a), Some(b)) = (graph.atom(bond.a1_id), graph.atom(bond.a2_id)) else { return 0 };
    // Uno en línea con el doble enlace, como en un aleno, no está a ningún lado.
    let long = (b.x - a.x).hypot(b.y - a.y);
    let side = |from: &Atom, x: f64, y: f64| {
        let across = (b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x);
        (across.abs() > 0.05 * long * (x - from.x).hypot(y - from.y)).then_some(across > 0.0)
    };
    let around = |from: AtomId, other: AtomId| {
        graph.neighbors(from).filter(move |(_, one)| one.id != other).map(|(_, one)| (one.id, one.x, one.y))
    };
    let mut sum = 0_u64;
    for (one, x, y) in around(a.id, b.id) {
        for (two, u, v) in around(b.id, a.id) {
            if side(a, x, y).is_some() && side(a, x, y) == side(b, u, v) {
                sum = sum.wrapping_add(mix(kind[&one].wrapping_add(kind[&two]), 2));
            }
        }
    }
    sum
}

/// Átomos de izquierda a derecha y de abajo arriba dentro de cada molécula, y
/// moléculas con el mismo criterio según su centro.
pub fn numbers(graph: &MolGraph) -> Numbers {
    let mut seen = BTreeSet::new();
    let mut molecules: Vec<(f64, f64, AtomId, Vec<AtomId>)> = Vec::new();
    let mut result = Numbers::default();
    for atom in graph.atoms() {
        if seen.contains(&atom.id) {
            continue;
        }
        let component = graph.component(atom.id);
        seen.extend(component.iter().copied());
        let mut atoms: Vec<_> = component.iter().filter_map(|id| graph.atom(*id)).collect();
        let count = atoms.len() as f64;
        let x = atoms.iter().map(|a| a.x).sum::<f64>() / count;
        let y = atoms.iter().map(|a| a.y).sum::<f64>() / count;
        atoms.sort_by(|a, b| a.x.total_cmp(&b.x).then(b.y.total_cmp(&a.y)).then(a.id.cmp(&b.id)));
        result.atoms.extend(atoms.iter().enumerate().map(|(i, a)| (a.id, i + 1)));
        molecules.push((x, y, atom.id, atoms.iter().map(|a| a.id).collect()));
    }
    molecules.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.total_cmp(&a.1)).then(a.2.cmp(&b.2)));
    for (index, (_, _, _, atoms)) in molecules.into_iter().enumerate() {
        result.structures.extend(atoms.into_iter().map(|id| (id, index + 1)));
    }
    result
}
