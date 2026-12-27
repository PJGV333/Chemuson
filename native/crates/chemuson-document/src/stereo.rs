//! Decisiones estereoquímicas pendientes y su traslado al copiar.
//!
//! Sólo intervienen el grafo y las listas guardadas; las comprobaciones que
//! necesitan RDKit viven en el crate de química.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{json, Value};

use crate::document::StereoState;
use crate::graph::{AtomId, Bond, BondStereo, BondStyle, MolGraph};

/// Cuña o rayado: su extremo estrecho (`a1`) define un centro.
pub fn is_directional(bond: &Bond) -> bool {
    matches!(bond.style, BondStyle::Wedge | BondStyle::Hashed)
        || matches!(bond.stereo, BondStereo::Up | BondStereo::Down)
}

pub fn atoms_with_own_wedge(graph: &MolGraph) -> BTreeSet<AtomId> {
    graph.bonds().filter(|bond| is_directional(bond)).map(|bond| bond.a1_id).collect()
}

fn ids(value: &Value, key: &str) -> Option<BTreeSet<AtomId>> {
    Some(value.get(key)?.as_array()?.iter().filter_map(Value::as_i64).collect())
}

pub fn review_atoms(review: &Value) -> BTreeSet<AtomId> {
    ids(review, "component").unwrap_or_default()
}

pub fn review_centers(review: &Value) -> Option<BTreeSet<AtomId>> {
    ids(review, "wedge_atoms")
}

pub fn convention_review(component: &BTreeSet<AtomId>, centers: &BTreeSet<AtomId>) -> Value {
    json!({
        "kind": "legacy_convention",
        "id": format!("component:{}", component.first().copied().unwrap_or(0)),
        "component": component,
        "reason": "missing_stereo_convention",
        "wedge_atoms": centers,
    })
}

/// Moléculas con cuñas de un archivo que no indica su convención: el dibujo
/// pudo guardarse reflejado y sólo el usuario sabe cuál es el correcto.
pub fn legacy_reviews(graph: &MolGraph) -> Vec<Value> {
    let owners = atoms_with_own_wedge(graph);
    graph
        .components()
        .iter()
        .filter(|component| !component.is_disjoint(&owners))
        .map(|component| convention_review(component, &(&owners & component)))
        .collect()
}

/// Átomos a los que se refiere una contradicción guardada.
pub fn entry_atoms(graph: &MolGraph, entry: &Value) -> BTreeSet<AtomId> {
    let existing = |set: BTreeSet<AtomId>| set.into_iter().filter(|id| graph.atom(*id).is_some()).collect();
    let id = entry.get("id").and_then(Value::as_i64);
    match entry.get("kind").and_then(Value::as_str) {
        Some("derivation_error") => match ids(entry, "atoms") {
            Some(atoms) => existing(atoms),
            None => graph.atoms().map(|atom| atom.id).collect(),
        },
        Some("ez") => id
            .and_then(|id| graph.bond(id))
            .map(|bond| BTreeSet::from([bond.a1_id, bond.a2_id]))
            .unwrap_or_default(),
        _ => existing(id.into_iter().collect()),
    }
}

/// Mantiene cada decisión pendiente asociada a su molécula tras una edición:
/// se parte con ella, crece con lo que se le une y desaparece con sus centros.
pub fn reconcile_reviews(graph: &MolGraph, reviews: &[Value]) -> Vec<Value> {
    let owners = atoms_with_own_wedge(graph);
    let everywhere: BTreeSet<AtomId> = reviews.iter().flat_map(review_atoms).collect();
    let mut assigned: BTreeSet<AtomId> = BTreeSet::new();
    let mut result: Vec<Value> = Vec::new();
    for review in reviews {
        let listed: BTreeSet<AtomId> = review_atoms(review)
            .into_iter()
            .filter(|id| graph.atom(*id).is_some() && !assigned.contains(id))
            .collect();
        let centers: BTreeSet<AtomId> = match review_centers(review) {
            Some(saved) => &saved & &listed,
            None => {
                let own = &owners & &listed;
                if own.is_empty() {
                    listed.clone()
                } else {
                    own
                }
            }
        };
        let mut rest = listed.clone();
        while let Some(seed) = rest.first().copied() {
            let connected = graph.component(seed);
            let mut part = &connected & &listed;
            rest = &rest - &connected;
            let outside = &connected - &listed;
            if !outside.is_empty() && outside.is_disjoint(&everywhere) && !has_defined_stereo(graph, &outside)
            {
                part.extend(&outside);
            }
            let part_centers = &(&centers | &owners) & &part;
            if part_centers.is_empty() {
                continue;
            }
            assigned.extend(&part);
            let mut updated = convention_review(&part, &part_centers);
            if part == review_atoms(review) {
                let mut merged = review.clone();
                if let (Some(merged), Some(new)) = (merged.as_object_mut(), updated.as_object_mut()) {
                    merged.append(new);
                }
                updated = merged;
            }
            result.push(updated);
        }
    }
    result.sort_by_key(|review| review_atoms(review).first().copied());
    result
}

fn has_defined_stereo(graph: &MolGraph, atoms: &BTreeSet<AtomId>) -> bool {
    atoms.iter().any(|id| {
        graph.atom(*id).is_some_and(|atom| atom.stereo_cip.is_some())
            || graph.bonds_of(*id).any(is_directional)
    })
}

/// Parte de las decisiones pendientes que viaja con una copia, expresada con
/// los identificadores nuevos.
pub(crate) fn pending_for_copy(
    source: &MolGraph,
    copy: &MolGraph,
    state: &StereoState,
    map: &BTreeMap<AtomId, AtomId>,
) -> (Vec<Value>, Vec<Value>) {
    let copied_owners = atoms_with_own_wedge(copy);
    let translate = |set: &BTreeSet<AtomId>| -> BTreeSet<AtomId> {
        set.iter().filter_map(|id| map.get(id).copied()).collect()
    };
    let without_wedge = &translate(&atoms_with_own_wedge(source)) - &copied_owners;
    let mut reviews = Vec::new();
    for review in &state.pending_reviews {
        let component = translate(&review_atoms(review));
        let centers = &translate(&review_centers(review).unwrap_or_default()) & &component;
        let centers = &(&centers - &without_wedge) | &(&copied_owners & &component);
        if !centers.is_empty() {
            reviews.push(convention_review(&component, &centers));
        }
    }
    let mut entries = Vec::new();
    for entry in &state.contradictions {
        let before = entry_atoms(source, entry);
        let after = translate(&before);
        let kind = entry.get("kind").and_then(Value::as_str);
        let mut copied = entry.clone();
        if kind == Some("derivation_error") {
            if after.is_empty() {
                continue;
            }
            copied["atoms"] = after.iter().copied().collect::<Vec<_>>().into();
        } else {
            if after.is_empty() || after.len() != before.len() {
                continue;
            }
            let id = if kind == Some("ez") {
                let mut pair = after.iter();
                match pair.next().zip(pair.next()).and_then(|(a, b)| copy.bond_between(*a, *b)) {
                    Some(bond) => bond.id,
                    None => continue,
                }
            } else {
                *after.first().expect("no está vacío")
            };
            copied["id"] = id.into();
        }
        entries.push(copied);
    }
    (reviews, entries)
}
