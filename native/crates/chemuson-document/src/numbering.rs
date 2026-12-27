//! Números de átomos y de estructuras, calculados a partir del dibujo.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::graph::{AtomId, MolGraph};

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
