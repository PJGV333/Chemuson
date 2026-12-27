//! Pireno, con la numeración de una plantilla.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_document::AtomId;

use super::cyclic::simple_name;
use super::render::{render, Sub};
use super::special::Template;
use super::view::{is_aromatic, Named, Set, Unsupported, View};
use super::Engine;

const IUPAC: &str = include_str!("../../assets/naming/pyrene_iupac2004.mol");

fn aromatic_systems(view: &View) -> Vec<Set> {
    let mut systems: Vec<Set> = Vec::new();
    for ring in view.rings().into_iter().filter(|ring| is_aromatic(view, ring)) {
        let (joined, mut rest): (Vec<Set>, Vec<Set>) = systems
            .into_iter()
            .partition(|system| ring.iter().any(|a| view.neighbors(*a).iter().any(|n| system.contains(n))));
        rest.push(joined.into_iter().flatten().chain(ring).collect());
        systems = rest;
    }
    systems.sort();
    systems
}

/// Correspondencias entre el pireno y dieciséis carbonos aromáticos.
fn mappings(view: &View, template: &Template, system: &Set) -> Vec<Vec<AtomId>> {
    fn extend(
        view: &View,
        around: &[BTreeSet<usize>],
        system: &Set,
        chosen: &mut Vec<AtomId>,
        order: &[usize],
        found: &mut Vec<Vec<AtomId>>,
    ) {
        let at = chosen.len();
        let Some(&t) = order.get(at) else {
            let mut mapping = vec![0; order.len()];
            order.iter().zip(chosen.iter()).for_each(|(t, atom)| mapping[*t] = *atom);
            return found.push(mapping);
        };
        for &atom in system {
            let fits = !chosen.contains(&atom)
                && view.inside(atom, system).len() == around[t].len()
                && (0..at).all(|i| around[t].contains(&order[i]) == view.has_bond(atom, chosen[i]));
            if fits {
                chosen.push(atom);
                extend(view, around, system, chosen, order, found);
                chosen.pop();
            }
        }
    }
    let n = template.atoms.len();
    let around: Vec<BTreeSet<usize>> = (0..n)
        .map(|t| (0..n).filter(|o| template.bonds.contains_key(&(t.min(*o), t.max(*o)))).collect())
        .collect();
    // En anchura, para que cada átomo toque alguno ya colocado.
    let mut order = vec![0];
    let mut at = 0;
    while let Some(&t) = order.get(at) {
        let next: Vec<usize> = around[t].iter().copied().filter(|n| !order.contains(n)).collect();
        order.extend(next);
        at += 1;
    }
    let mut found = Vec::new();
    extend(view, &around, system, &mut Vec::new(), &order, &mut found);
    found
}

impl Engine<'_> {
    pub fn pyrene(&self) -> Named<Option<String>> {
        let view = self.view;
        let template = Template::read(IUPAC);
        for system in aromatic_systems(view) {
            if system.len() != template.atoms.len() || !system.iter().all(|atom| view.is(*atom, "C")) {
                continue;
            }
            let places = |mapping: &Vec<AtomId>| {
                let mut places: Vec<usize> = Vec::new();
                for (t, atom) in mapping.iter().enumerate().filter(|(t, _)| template.locants[*t] > 0) {
                    let outside = view.heavy(*atom).iter().filter(|n| !system.contains(n)).count();
                    places.extend(std::iter::repeat_n(template.locants[t], outside));
                }
                places.sort_unstable();
                (places.is_empty(), places)
            };
            let best = mappings(view, &template, &system).into_iter().min_by_key(|m| (places(m), m.clone()));
            let Some(mapping) = best else { continue };
            let locants: BTreeMap<AtomId, usize> =
                mapping.iter().zip(&template.locants).map(|(atom, locant)| (*atom, *locant)).collect();
            let mut found = Vec::new();
            for &atom in &system {
                for next in view.heavy(atom).into_iter().filter(|n| !system.contains(n)) {
                    if locants[&atom] == 0 {
                        return Err(Unsupported);
                    }
                    found.push(Sub::new(simple_name(view, next, &system)?, locants[&atom]));
                }
            }
            return render(view, &found, ("pyrene", 16), true, &[]).map(Some);
        }
        Ok(None)
    }
}
