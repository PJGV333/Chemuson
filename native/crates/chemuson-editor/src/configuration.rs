//! Huella geométrica de la estereoquímica dibujada. No asigna descriptores:
//! sirve para comprobar que una transformación no cambia la configuración.

use std::collections::BTreeMap;

use chemuson_document::stereo::is_directional;
use chemuson_document::{AtomId, BondId, BondStereo, BondStyle, MolGraph};

use crate::angles;
use crate::placement::position;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Configuration {
    centers: BTreeMap<AtomId, i8>,
    doubles: BTreeMap<BondId, i8>,
}

fn sign(value: f64) -> i8 {
    if value.abs() < 1e-6 {
        0
    } else if value > 0.0 {
        1
    } else {
        -1
    }
}

fn center(graph: &MolGraph, id: AtomId) -> Option<i8> {
    let origin = position(graph, id)?;
    let mut arms: Vec<(AtomId, [f64; 3])> = Vec::new();
    for bond in graph.bonds_of(id).filter(|b| b.style.is_structural()) {
        let p = position(graph, bond.other(id))?;
        let length = origin.distance(p).max(1e-9);
        let up = match (bond.style, bond.stereo) {
            _ if bond.a1_id != id => 0.0,
            (BondStyle::Wedge, _) | (_, BondStereo::Up) => 1.0,
            (BondStyle::Hashed, _) | (_, BondStereo::Down) => -1.0,
            _ => 0.0,
        };
        arms.push((bond.other(id), [(p.x - origin.x) / length, (origin.y - p.y) / length, up]));
    }
    if !(3..=4).contains(&arms.len()) || arms.iter().all(|arm| arm.1[2] == 0.0) {
        return None;
    }
    arms.sort_by_key(|arm| arm.0);
    let v: Vec<[f64; 3]> = arms.iter().map(|arm| arm.1).collect();
    let base = if v.len() == 4 { v[3] } else { [0.0; 3] };
    let d = |i: usize, k: usize| v[i][k] - base[k];
    let det = d(0, 0) * (d(1, 1) * d(2, 2) - d(1, 2) * d(2, 1))
        - d(0, 1) * (d(1, 0) * d(2, 2) - d(1, 2) * d(2, 0))
        + d(0, 2) * (d(1, 0) * d(2, 1) - d(1, 1) * d(2, 0));
    Some(sign(det))
}

fn double(graph: &MolGraph, id: BondId) -> Option<i8> {
    let bond = graph.bond(id)?;
    if bond.order != 2 || bond.is_aromatic || bond.stereo == BondStereo::Either {
        return None;
    }
    let (a, b) = (position(graph, bond.a1_id)?, position(graph, bond.a2_id)?);
    let side = |end: AtomId, other: AtomId| {
        let first = graph.bonds_of(end).map(|x| x.other(end)).filter(|x| *x != other).min()?;
        let p = position(graph, first)?;
        (angles::point_to_segment(p, a, b) > 1e-6).then(|| angles::side(a, b, p) as i8)
    };
    Some(side(bond.a1_id, bond.a2_id)? * side(bond.a2_id, bond.a1_id)?)
}

impl Configuration {
    pub fn of(graph: &MolGraph) -> Configuration {
        let mut centers = BTreeMap::new();
        for bond in graph.bonds().filter(|b| is_directional(b)) {
            if let Some(value) = center(graph, bond.a1_id) {
                centers.insert(bond.a1_id, value);
            }
        }
        let doubles = graph.bonds().filter_map(|b| Some((b.id, double(graph, b.id)?))).collect();
        Configuration { centers, doubles }
    }
}
