//! Pulido geométrico de Clean 2D (`clean2d/v2.py`, `optimize_clean2d_positions`).
//!
//! Traducción paso a paso de la referencia Python: mismas constantes, mismo
//! orden de recorrido y mismos desempates. Las reglas que deciden qué dibujo se
//! acepta siguen en Python.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};

use crate::rounding::{hypot, Sum};
use crate::Point;

#[derive(Debug, Clone, Copy, Default)]
pub struct Atom {
    pub id: i64,
    pub position: Point,
    pub is_carbon: bool,
    pub is_hydrogen: bool,
    pub is_aromatic: bool,
}

/// Enlace como índices de sus átomos.
#[derive(Debug, Clone, Copy)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub order: i64,
    pub is_aromatic: bool,
}

#[derive(Debug, Clone, Copy)]
pub struct Parameters {
    pub iterations: usize,
    pub target_length: f64,
    pub length_weight: f64,
    pub angle_weight: f64,
    pub collision_weight: f64,
    pub label_bond_weight: f64,
    pub damping: f64,
    pub max_step: f64,
    pub max_component_scale: f64,
    /// Suma como CPython 3.12 o posterior.
    pub compensated_sum: bool,
}

struct Molecule<'a> {
    atoms: &'a [Atom],
    bonds: &'a [Bond],
    /// Vecinos en el orden de los enlaces.
    neighbors: Vec<Vec<usize>>,
    /// Átomos con enlaces, en el orden en que aparecen.
    centers: Vec<usize>,
    /// Índices en orden creciente de `id`.
    by_id: Vec<usize>,
    components: &'a [Vec<usize>],
    component_of: Vec<usize>,
    has_triple: Vec<bool>,
    has_double: Vec<bool>,
    target: f64,
    compensated: bool,
}

/// `components` son las piezas conexas; su orden interno decide el redondeo.
pub fn optimize(
    atoms: &[Atom],
    bonds: &[Bond],
    components: &[Vec<usize>],
    parameters: &Parameters,
) -> Vec<Point> {
    let mut positions: Vec<Point> = atoms.iter().map(|atom| atom.position).collect();
    if bonds.is_empty() {
        return positions;
    }
    let average = average_length(&positions, bonds.iter(), parameters.compensated_sum);
    let requested = [parameters.target_length, average, 42.0];
    let target = requested.into_iter().find(|value| *value != 0.0).unwrap_or(42.0).max(8.0);
    let molecule = Molecule::new(atoms, bonds, components, target, parameters.compensated_sum);
    let before = center(positions.iter(), parameters.compensated_sum);

    molecule.normalize_lengths(&mut positions, parameters.max_component_scale.max(1.0));
    molecule.rebuild_chains(&mut positions);
    molecule.nudge_degenerate_angles(&mut positions);
    let bonded: HashSet<(usize, usize)> =
        bonds.iter().map(|bond| (bond.a.min(bond.b), bond.a.max(bond.b))).collect();
    for _ in 0..parameters.iterations.max(1) {
        let previous = positions.clone();
        let mut forces = vec![(0.0, 0.0); positions.len()];
        molecule.add_length_forces(&mut forces, &positions, parameters.length_weight);
        molecule.add_angle_forces(&mut forces, &positions, parameters.angle_weight);
        apply_forces(&mut positions, &forces, parameters.damping, parameters.max_step);
        molecule.separate_atoms(&mut positions, &bonded, parameters);
        molecule.separate_labels(&mut positions, parameters);
        let moved = previous
            .iter()
            .zip(&positions)
            .map(|(old, new)| hypot(new.0 - old.0, new.1 - old.1))
            .fold(0.0, f64::max);
        if moved < 0.01 {
            break;
        }
    }

    let after = center(positions.iter(), parameters.compensated_sum);
    let shift = (before.0 - after.0, before.1 - after.1);
    positions.iter().map(|&(x, y)| (x + shift.0, y + shift.1)).collect()
}

impl<'a> Molecule<'a> {
    fn new(
        atoms: &'a [Atom],
        bonds: &'a [Bond],
        components: &'a [Vec<usize>],
        target: f64,
        compensated: bool,
    ) -> Self {
        let mut neighbors = vec![Vec::new(); atoms.len()];
        let mut centers = Vec::new();
        let mut has_triple = vec![false; atoms.len()];
        let mut has_double = vec![false; atoms.len()];
        for bond in bonds {
            for (one, other) in [(bond.a, bond.b), (bond.b, bond.a)] {
                if neighbors[one].is_empty() {
                    centers.push(one);
                }
                neighbors[one].push(other);
                has_triple[one] |= bond.order >= 3;
                has_double[one] |= bond.order == 2 || bond.is_aromatic;
            }
        }
        let mut by_id: Vec<usize> = (0..atoms.len()).collect();
        by_id.sort_unstable_by_key(|&index| atoms[index].id);
        let mut component_of = vec![usize::MAX; atoms.len()];
        for (index, component) in components.iter().enumerate() {
            component.iter().for_each(|&atom| component_of[atom] = index);
        }
        Self {
            atoms,
            bonds,
            neighbors,
            centers,
            by_id,
            components,
            component_of,
            has_triple,
            has_double,
            target,
            compensated,
        }
    }

    fn desired_length(&self, bond: &Bond) -> f64 {
        let factor = match bond {
            Bond { is_aromatic: true, .. } => 0.98,
            Bond { order: 3.., .. } => 0.92,
            Bond { order: 2, .. } => 0.96,
            _ => return self.target,
        };
        self.target * factor
    }

    fn preferred_angle(&self, atom: usize) -> f64 {
        if self.has_triple[atom] {
            180f64.to_radians()
        } else if self.has_double[atom] || self.atoms[atom].is_aromatic {
            120f64.to_radians()
        } else {
            109.5f64.to_radians()
        }
    }

    fn angle_tolerance(&self, atom: usize) -> f64 {
        if self.has_triple[atom] {
            6f64.to_radians()
        } else if self.has_double[atom] || self.atoms[atom].is_aromatic {
            8f64.to_radians()
        } else {
            15f64.to_radians()
        }
    }

    fn bonds_of<'b>(&'b self, component: &'b [usize]) -> impl Iterator<Item = &'b Bond> + 'b {
        // Un enlace une dos átomos de la misma componente: basta con mirar uno.
        let index = component.first().map(|&atom| self.component_of[atom]);
        self.bonds.iter().filter(move |bond| Some(self.component_of[bond.a]) == index)
    }

    fn normalize_lengths(&self, positions: &mut [Point], max_scale: f64) {
        for component in self.components {
            let current = average_length(positions, self.bonds_of(component), self.compensated);
            if current <= 1e-6 {
                continue;
            }
            let scale = (self.target / current).min(max_scale).max(1.0 / max_scale);
            if (scale - 1.0).abs() <= 1e-6 {
                continue;
            }
            let (cx, cy) = center(component.iter().map(|&atom| &positions[atom]), self.compensated);
            for &atom in component {
                let (x, y) = positions[atom];
                positions[atom] = (cx + (x - cx) * scale, cy + (y - cy) * scale);
            }
        }
    }

    /// Vuelve a trazar las cadenas sin anillos cuya forma está muy deformada.
    fn rebuild_chains(&self, positions: &mut [Point]) {
        for component in self.components {
            if component.len() < 2 || self.has_cycle(component) || !self.needs_rebuild(positions, component) {
                continue;
            }
            let before = center(component.iter().map(|&atom| &positions[atom]), self.compensated);
            let layout = self.layout_chain(positions, component);
            let after = center(layout.iter().map(|(_, point)| point), self.compensated);
            for (atom, (x, y)) in layout {
                positions[atom] = (x + (before.0 - after.0), y + (before.1 - after.1));
            }
        }
    }

    fn has_cycle(&self, component: &[usize]) -> bool {
        let mut seen = HashSet::new();
        let mut stack = vec![(component[0], usize::MAX)];
        while let Some((atom, parent)) = stack.pop() {
            if !seen.insert(atom) {
                continue;
            }
            for &other in &self.neighbors[atom] {
                if other == parent {
                    continue;
                }
                if seen.contains(&other) {
                    return true;
                }
                stack.push((other, atom));
            }
        }
        false
    }

    fn needs_rebuild(&self, positions: &[Point], component: &[usize]) -> bool {
        let stretched = self.bonds_of(component).any(|bond| {
            let desired = self.desired_length(bond);
            let current = distance(positions[bond.a], positions[bond.b]);
            desired > 1e-6 && (current < desired * 0.70 || current > desired * 1.30)
        });
        stretched
            || component.iter().any(|&atom| {
                let [left, right] = self.neighbors[atom][..] else { return false };
                if self.preferred_angle(atom) >= 165f64.to_radians() {
                    return false;
                }
                is_degenerate(positions, atom, left, right, 12f64.to_radians())
            })
    }

    fn non_hydrogen_degree(&self, atom: usize) -> usize {
        self.neighbors[atom].iter().filter(|&&other| !self.atoms[other].is_hydrogen).count()
    }

    fn layout_chain(&self, positions: &[Point], component: &[usize]) -> Vec<(usize, Point)> {
        let root = self.chain_root(positions, component);
        let mut placed = HashMap::from([(root, positions[root])]);
        let mut result = vec![(root, positions[root])];
        let mut parents: HashMap<usize, usize> = HashMap::new();
        let mut next = 0;
        while next < result.len() {
            let atom = result[next].0;
            next += 1;
            let (px, py) = placed[&atom];
            let mut used = Vec::new();
            if let Some((gx, gy)) = parents.get(&atom).and_then(|parent| placed.get(parent)) {
                used.push((gy - py).atan2(gx - px));
            }
            let mut children: Vec<usize> =
                self.neighbors[atom].iter().copied().filter(|other| !placed.contains_key(other)).collect();
            children.sort_by_key(|&child| {
                let degree = -(self.non_hydrogen_degree(child) as i64);
                (self.atoms[child].is_hydrogen, degree, self.atoms[child].id)
            });
            for child in children {
                let (ox, oy) = positions[child];
                let old = (oy - positions[atom].1).atan2(ox - positions[atom].0);
                let angle = self.chain_angle(atom, &used, old);
                let bond = self
                    .bonds
                    .iter()
                    .rev()
                    .find(|bond| (bond.a, bond.b) == (atom, child) || (bond.a, bond.b) == (child, atom));
                let length = bond.map_or(self.target, |bond| self.desired_length(bond));
                let point = (px + angle.cos() * length, py + angle.sin() * length);
                if placed.insert(child, point).is_none() {
                    result.push((child, point));
                }
                used.push(angle);
                parents.insert(child, atom);
            }
        }
        result
    }

    fn chain_root(&self, positions: &[Point], component: &[usize]) -> usize {
        let heavy: Vec<usize> =
            component.iter().copied().filter(|&atom| !self.atoms[atom].is_hydrogen).collect();
        let mut candidates = if heavy.is_empty() { component.to_vec() } else { heavy };
        let ends: Vec<usize> =
            candidates.iter().copied().filter(|&atom| self.non_hydrogen_degree(atom) <= 1).collect();
        if !ends.is_empty() {
            candidates = ends;
        }
        let key = |atom: usize| (positions[atom].0, positions[atom].1, self.atoms[atom].id);
        candidates
            .into_iter()
            .reduce(|best, atom| if key(atom) < key(best) { atom } else { best })
            .unwrap_or(component[0])
    }

    fn chain_angle(&self, atom: usize, used: &[f64], old: f64) -> f64 {
        if used.is_empty() {
            return old;
        }
        let target = self.preferred_angle(atom);
        let raw: Vec<f64> = if target >= 165f64.to_radians() {
            used.iter().map(|angle| angle + PI).collect()
        } else {
            used.iter().flat_map(|angle| [angle + target, angle - target]).collect()
        };
        let is_free = |angle: &f64| used.iter().all(|u| angle_delta(angle - u).abs() >= 24f64.to_radians());
        let free: Vec<f64> = raw.iter().copied().filter(is_free).collect();
        let cost = |angle: f64| angle_delta(angle - old).abs();
        let options = if free.is_empty() { raw } else { free };
        options
            .into_iter()
            .reduce(|best, angle| if cost(angle) < cost(best) { angle } else { best })
            .unwrap_or(old)
    }

    fn nudge_degenerate_angles(&self, positions: &mut [Point]) {
        for &atom in &self.by_id {
            let [mut left, mut right] = self.neighbors[atom][..] else { continue };
            if self.atoms[left].id > self.atoms[right].id {
                std::mem::swap(&mut left, &mut right);
            }
            if self.preferred_angle(atom) >= 165f64.to_radians()
                || !is_degenerate(positions, atom, left, right, 8f64.to_radians())
            {
                continue;
            }
            let mut axis = (positions[right].0 - positions[left].0, positions[right].1 - positions[left].1);
            let mut norm = hypot(axis.0, axis.1);
            if norm <= 1e-6 {
                axis = fallback_direction(self.atoms[left].id, self.atoms[right].id);
                norm = 1.0;
            }
            let sign = if self.atoms[atom].id % 2 != 0 { -1.0 } else { 1.0 };
            let step = (self.target * 0.16).min(self.target - 1.0).max(1.0);
            let (cx, cy) = positions[atom];
            positions[atom] = (cx + (-axis.1 / norm) * step * sign, cy + (axis.0 / norm) * step * sign);
        }
    }

    fn add_length_forces(&self, forces: &mut [Point], positions: &[Point], weight: f64) {
        for bond in self.bonds {
            let dx = positions[bond.b].0 - positions[bond.a].0;
            let dy = positions[bond.b].1 - positions[bond.a].1;
            let length = hypot(dx, dy);
            let length = if length == 0.0 { 1e-6 } else { length };
            let pull = (length - self.desired_length(bond)) * weight;
            let (fx, fy) = (dx / length * pull, dy / length * pull);
            add(&mut forces[bond.a], fx, fy);
            add(&mut forces[bond.b], -fx, -fy);
        }
    }

    fn add_angle_forces(&self, forces: &mut [Point], positions: &[Point], weight: f64) {
        for &atom in &self.centers {
            let neighbors = &self.neighbors[atom];
            let (cx, cy) = positions[atom];
            let target = self.preferred_angle(atom);
            let tolerance = self.angle_tolerance(atom);
            for (index, &left) in neighbors.iter().enumerate() {
                for &right in &neighbors[index + 1..] {
                    let (lx, ly) = positions[left];
                    let (rx, ry) = positions[right];
                    let turn = angle_delta((ry - cy).atan2(rx - cx) - (ly - cy).atan2(lx - cx));
                    let excess = turn.abs() - target;
                    if turn.abs() < 1e-5 || excess.abs() <= tolerance {
                        continue;
                    }
                    let direction = if turn >= 0.0 { 1.0 } else { -1.0 };
                    let torque = (excess * weight).clamp(-0.12, 0.12) * direction;
                    add(&mut forces[left], -(ly - cy) * -torque, (lx - cx) * -torque);
                    add(&mut forces[right], -(ry - cy) * torque, (rx - cx) * torque);
                }
            }
        }
    }

    fn separate_atoms(
        &self,
        positions: &mut [Point],
        bonded: &HashSet<(usize, usize)>,
        parameters: &Parameters,
    ) {
        let threshold = self.target * 0.55;
        for (index, &a) in self.by_id.iter().enumerate() {
            // La referencia mide todo el recorrido desde la posición inicial de `a`.
            let (ax, ay) = positions[a];
            for &b in &self.by_id[index + 1..] {
                let (bx, by) = positions[b];
                let (mut dx, mut dy) = (bx - ax, by - ay);
                if dx.abs() >= threshold || dy.abs() >= threshold {
                    continue;
                }
                let mut length = hypot(dx, dy);
                if length >= threshold || bonded.contains(&(a.min(b), a.max(b))) {
                    continue;
                }
                if length <= 1e-6 {
                    (dx, dy) = fallback_direction(self.atoms[a].id, self.atoms[b].id);
                    length = 1.0;
                }
                let push =
                    ((threshold - length) * parameters.collision_weight.max(0.0)).min(parameters.max_step);
                let (fx, fy) = (dx / length * push * 0.5, dy / length * push * 0.5);
                positions[a] = (ax - fx, ay - fy);
                positions[b] = (bx + fx, by + fy);
            }
        }
    }

    fn separate_labels(&self, positions: &mut [Point], parameters: &Parameters) {
        let threshold = self.target * 0.32;
        for &atom in self.by_id.iter().filter(|&&atom| !self.atoms[atom].is_carbon) {
            let (ax, ay) = positions[atom];
            for bond in self.bonds {
                if bond.a == atom || bond.b == atom {
                    continue;
                }
                let (start, end) = (positions[bond.a], positions[bond.b]);
                let (gap, closest) = point_segment_distance((ax, ay), start, end);
                if gap >= threshold {
                    continue;
                }
                let (mut dx, mut dy) = (ax - closest.0, ay - closest.1);
                let mut norm = hypot(dx, dy);
                if norm <= 1e-6 {
                    let (sx, sy) = (end.0 - start.0, end.1 - start.1);
                    let length = hypot(sx, sy);
                    let length = if length == 0.0 { 1.0 } else { length };
                    (dx, dy, norm) = (-sy / length, sx / length, 1.0);
                }
                let push =
                    ((threshold - gap) * parameters.label_bond_weight.max(0.0)).min(parameters.max_step);
                positions[atom] = (ax + dx / norm * push, ay + dy / norm * push);
            }
        }
    }
}

fn apply_forces(positions: &mut [Point], forces: &[Point], damping: f64, max_step: f64) {
    let damping = damping.clamp(0.0, 1.0);
    let max_step = max_step.max(0.1);
    for (position, force) in positions.iter_mut().zip(forces) {
        let (mut dx, mut dy) = (force.0 * damping, force.1 * damping);
        let length = hypot(dx, dy);
        if length <= 1e-9 {
            continue;
        }
        if length > max_step {
            let scale = max_step / length;
            dx *= scale;
            dy *= scale;
        }
        add(position, dx, dy);
    }
}

/// Distancia de un punto a un segmento y punto más cercano de este.
pub fn point_segment_distance(point: Point, start: Point, end: Point) -> (f64, Point) {
    let (dx, dy) = (end.0 - start.0, end.1 - start.1);
    let squared = dx * dx + dy * dy;
    if squared <= 1e-12 {
        return (distance(start, point), start);
    }
    let t = ((point.0 - start.0) * dx + (point.1 - start.1) * dy) / squared;
    let t = t.clamp(0.0, 1.0);
    let closest = (start.0 + t * dx, start.1 + t * dy);
    (distance(closest, point), closest)
}

fn is_degenerate(positions: &[Point], atom: usize, left: usize, right: usize, limit: f64) -> bool {
    let (cx, cy) = positions[atom];
    let angle = |other: usize| (positions[other].1 - cy).atan2(positions[other].0 - cx);
    let current = angle_delta(angle(right) - angle(left)).abs();
    current <= limit || (PI - current).abs() <= limit
}

/// Dirección estable para separar dos átomos que ocupan el mismo punto.
fn fallback_direction(a: i64, b: i64) -> Point {
    let seed = (a.wrapping_mul(1_103_515_245) ^ b.wrapping_mul(12_345)) & 0xFFFF;
    let angle = seed as f64 / 65535.0 * TAU;
    (angle.cos(), angle.sin())
}

fn angle_delta(mut value: f64) -> f64 {
    while value <= -PI {
        value += TAU;
    }
    while value > PI {
        value -= TAU;
    }
    value
}

fn distance(a: Point, b: Point) -> f64 {
    hypot(b.0 - a.0, b.1 - a.1)
}

fn add(target: &mut Point, x: f64, y: f64) {
    target.0 += x;
    target.1 += y;
}

fn average_length<'a>(positions: &[Point], bonds: impl Iterator<Item = &'a Bond>, compensated: bool) -> f64 {
    let (mut total, mut count) = (Sum::new(compensated), 0usize);
    for bond in bonds {
        total.add(distance(positions[bond.a], positions[bond.b]));
        count += 1;
    }
    if count == 0 {
        0.0
    } else {
        total.value() / count as f64
    }
}

fn center<'a>(points: impl Iterator<Item = &'a Point>, compensated: bool) -> Point {
    let (mut x, mut y, mut count) = (Sum::new(compensated), Sum::new(compensated), 0usize);
    for point in points {
        x.add(point.0);
        y.add(point.1);
        count += 1;
    }
    if count == 0 {
        (0.0, 0.0)
    } else {
        (x.value() / count as f64, y.value() / count as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUICK: Parameters = Parameters {
        iterations: 18,
        target_length: 40.0,
        length_weight: 0.34,
        angle_weight: 0.018,
        collision_weight: 0.18,
        label_bond_weight: 0.10,
        damping: 0.82,
        max_step: 10.0,
        max_component_scale: 3.0,
        compensated_sum: true,
    };

    fn chain(points: &[Point]) -> (Vec<Atom>, Vec<Bond>, [Vec<usize>; 1]) {
        let atoms = points
            .iter()
            .enumerate()
            .map(|(i, &position)| Atom { id: i as i64 + 1, position, is_carbon: true, ..Atom::default() })
            .collect();
        let bonds = (1..points.len()).map(|b| Bond { a: b - 1, b, order: 1, is_aromatic: false }).collect();
        (atoms, bonds, [(0..points.len()).collect()])
    }

    #[test]
    fn nothing_to_do_without_bonds() {
        let (atoms, _, all) = chain(&[(3., 4.)]);
        assert_eq!(optimize(&atoms, &[], &all, &QUICK), [(3., 4.)]);
        assert!(optimize(&[], &[], &[], &QUICK).is_empty());
    }

    #[test]
    fn bonds_approach_the_target_length_and_the_center_stays() {
        let (atoms, bonds, all) = chain(&[(0., 0.), (90., 5.), (100., 80.), (180., 90.)]);
        let result = optimize(&atoms, &bonds, &all, &QUICK);
        for bond in &bonds {
            assert!((distance(result[bond.a], result[bond.b]) - 40.0).abs() < 2.0);
        }
        let (before, after) = (center(atoms.iter().map(|a| &a.position), true), center(result.iter(), true));
        assert!(distance(before, after) < 1e-9);
    }

    #[test]
    fn coincident_atoms_separate_and_stay_finite() {
        let (atoms, bonds, all) = chain(&[(0., 0.); 5]);
        let result = optimize(&atoms, &bonds, &all, &QUICK);
        assert!(result.iter().all(|point| point.0.is_finite() && point.1.is_finite()));
        assert_eq!(result, optimize(&atoms, &bonds, &all, &QUICK));
    }

    #[test]
    fn translation_moves_the_result_with_the_input() {
        let shape = [(0., 0.), (30., 12.), (70., 0.), (95., 40.), (140., 44.)];
        let (atoms, bonds, all) = chain(&shape);
        let moved: Vec<Atom> = atoms
            .iter()
            .map(|a| Atom { position: (a.position.0 + 512., a.position.1 - 256.), ..*a })
            .collect();
        for (a, b) in
            optimize(&atoms, &bonds, &all, &QUICK).iter().zip(optimize(&moved, &bonds, &all, &QUICK))
        {
            assert!(distance((a.0 + 512., a.1 - 256.), b) < 1e-6);
        }
    }

    #[test]
    fn distance_to_a_segment() {
        assert_eq!(point_segment_distance((2., 3.), (0., 0.), (4., 0.)), (3., (2., 0.)));
        assert_eq!(point_segment_distance((7., 4.), (0., 0.), (4., 0.)), (5., (4., 0.)));
        assert_eq!(point_segment_distance((3., 4.), (0., 0.), (0., 0.)), (5., (0., 0.)));
    }
}
