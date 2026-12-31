//! Clean 2D: propone dibujos de una molécula y elige el mejor.
//!
//! RDKit y CoordGen dan varias representaciones con ángulos y anillos
//! regulares; una de ellas imita la disposición actual, y también compite el
//! propio dibujo retocado. Cada propuesta se gira para parecerse al original, se
//! puntúa y se comprueba: si su SMILES, sus R/S o sus E/Z no son los del dibujo
//! de partida, se descarta.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::{PI, TAU};
use std::time::Duration;

use chemuson_document::perception::{self, engine::stereo::Centre};
use chemuson_document::stereo::is_directional;
use chemuson_document::{AtomId, BondId, BondStereo, BondStyle, MolGraph};
use chemuson_geometry::grid::{Box2, Grid};
use chemuson_geometry::{polish, segments_cross, CrossingRule};

use crate::client::{Cancel, Fault, Service};
use crate::prepare::payload;
use crate::stereo;

type Point = (f64, f64);
type Positions = BTreeMap<AtomId, Point>;

const LIMIT: Duration = Duration::from_secs(30);

/// Un dibujo nuevo de una molécula.
#[derive(Clone, Debug)]
pub struct Layout {
    pub name: String,
    pub positions: Positions,
    /// Enlaces cuyo trazo cambia: átomo del que sale la cuña y su sentido.
    pub wedges: BTreeMap<BondId, Option<(AtomId, BondStereo)>>,
    /// Defectos del dibujo; 0 es perfecto.
    pub quality: f64,
    /// Distancia media al dibujo original, en enlaces.
    pub change: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Aim {
    /// El mejor dibujo, parecido al actual si es posible.
    Clean,
    /// Iguala longitudes y ángulos sin cambiar la disposición.
    Tidy,
    /// Otras formas de dibujarla, sin importar cómo está ahora.
    Another,
}

/// Una proyección —Haworth, silla, Fischer— dejaría de serlo al redibujarla.
///
/// La de Haworth y la silla se reconocen por el borde grueso del anillo, que
/// es perspectiva dibujada. La de Fischer no lleva ninguna marca: es la cruz
/// lo que la delata, y por eso se mide.
pub fn is_projection(graph: &MolGraph, molecule: &BTreeSet<AtomId>) -> bool {
    let rings = graph.ring_bonds();
    let thickened = graph
        .bonds()
        .filter(|b| molecule.contains(&b.a1_id) && rings.contains(&b.id))
        .any(|b| b.style == BondStyle::Bold);
    thickened || is_fischer(graph, molecule)
}

/// Un centro de Fischer: cuatro enlaces en cruz, dos verticales y dos
/// horizontales. En ese convenio los horizontales apuntan hacia quien mira,
/// así que la cruz no es una casualidad del reparto: es la declaración.
fn is_fischer_center(graph: &MolGraph, atom: AtomId) -> bool {
    let Some(center) = graph.atom(atom) else { return false };
    let mut vertical = 0;
    let mut horizontal = 0;
    let mut count = 0;
    for (_, other) in graph.neighbors(atom) {
        count += 1;
        let (dx, dy) = (other.x - center.x, other.y - center.y);
        let length = dx.hypot(dy);
        if length < 1e-6 {
            return false;
        }
        // Diez grados de margen: lo dibujado a mano no sale exacto.
        let straight = 0.985;
        if (dy / length).abs() > straight {
            vertical += 1;
        } else if (dx / length).abs() > straight {
            horizontal += 1;
        }
    }
    count == 4 && vertical == 2 && horizontal == 2
}

/// Dos centros en cruz unidos por la cadena vertical. Uno solo podría salir
/// por casualidad; dos seguidos, no.
fn is_fischer(graph: &MolGraph, molecule: &BTreeSet<AtomId>) -> bool {
    let centers: BTreeSet<AtomId> =
        molecule.iter().copied().filter(|atom| is_fischer_center(graph, *atom)).collect();
    centers.iter().any(|atom| graph.neighbors(*atom).any(|(_, other)| centers.contains(&other.id)))
        && crate::projection::draws_hydrogens(graph, centers.iter().copied())
}

/// Copia de una molécula sin etiquetas guardadas: manda lo dibujado.
fn drawing_of(graph: &MolGraph, molecule: &BTreeSet<AtomId>) -> MolGraph {
    let mut part = MolGraph::new();
    for atom in graph.atoms().filter(|atom| molecule.contains(&atom.id)) {
        let mut atom = atom.clone();
        atom.stereo_cip = None;
        part.put_atom(atom);
    }
    for bond in graph.bonds().filter(|b| molecule.contains(&b.a1_id) && molecule.contains(&b.a2_id)) {
        let mut bond = bond.clone();
        bond.stereo_ez = None;
        bond.ez_from_drawing = bond.order == 2 && bond.stereo != BondStereo::Either;
        part.put_bond(bond);
    }
    part
}

fn center(points: impl Iterator<Item = Point>) -> Point {
    let (mut sum, mut n) = ((0.0, 0.0), 0.0);
    for (x, y) in points {
        sum = (sum.0 + x, sum.1 + y);
        n += 1.0;
    }
    if n > 0.0 {
        (sum.0 / n, sum.1 / n)
    } else {
        sum
    }
}

struct Sketch<'a> {
    graph: &'a MolGraph,
    /// Enlaces estructurales como parejas de átomos.
    bonds: Vec<(AtomId, AtomId)>,
    neighbors: HashMap<AtomId, Vec<AtomId>>,
    /// Ángulo ideal de cada terna consecutiva, en radianes.
    ideal: Vec<([AtomId; 3], f64, f64)>,
    /// Espacio que ocupa la etiqueta de cada átomo, en enlaces.
    label: HashMap<AtomId, f64>,
    length: f64,
}

impl<'a> Sketch<'a> {
    fn new(graph: &'a MolGraph, length: f64) -> Self {
        let mut neighbors: HashMap<AtomId, Vec<AtomId>> = HashMap::new();
        let mut bonds = Vec::new();
        for bond in crate::prepare::unique_bonds(graph) {
            bonds.push((bond.a1_id, bond.a2_id));
            neighbors.entry(bond.a1_id).or_default().push(bond.a2_id);
            neighbors.entry(bond.a2_id).or_default().push(bond.a1_id);
        }
        let label = graph
            .atoms()
            .filter(|atom| atom.element != "C" || atom.is_explicit)
            .map(|atom| (atom.id, 0.12 * atom.element.chars().count().max(1) as f64))
            .collect();
        let mut sketch = Sketch { graph, bonds, neighbors, ideal: Vec::new(), label, length };
        sketch.ideal = sketch.ideal_angles();
        sketch
    }

    /// Tamaño del menor anillo que contiene dos enlaces consecutivos.
    fn ring_through(&self, a: AtomId, b: AtomId, c: AtomId) -> Option<usize> {
        let mut distance = HashMap::from([(a, 0usize)]);
        let mut queue = std::collections::VecDeque::from([a]);
        while let Some(at) = queue.pop_front() {
            let next = distance[&at] + 1;
            if next > 8 {
                return None;
            }
            for other in &self.neighbors[&at] {
                if *other == b || distance.contains_key(other) {
                    continue;
                }
                if *other == c {
                    return Some(next + 2);
                }
                distance.insert(*other, next);
                queue.push_back(*other);
            }
        }
        None
    }

    fn ideal_angles(&self) -> Vec<([AtomId; 3], f64, f64)> {
        let mut all = Vec::new();
        for (center, around) in &self.neighbors {
            let bonds = self.graph.bonds_of(*center).filter(|b| b.style.is_structural());
            let (mut doubles, mut triple) = (0, false);
            for bond in bonds {
                doubles += i32::from(bond.order == 2);
                triple |= bond.order == 3;
            }
            for (i, a) in around.iter().enumerate() {
                for c in &around[i + 1..] {
                    let triad = [*a, *center, *c];
                    if let Some(size) = self.ring_through(*a, *center, *c) {
                        all.push((triad, PI * (size as f64 - 2.0) / size as f64, 1.0));
                    } else if around.len() == 2 {
                        let ideal = if triple || doubles == 2 { PI } else { PI * 2.0 / 3.0 };
                        all.push((triad, ideal, 1.0));
                    } else if around.len() == 3 {
                        all.push((triad, PI * 2.0 / 3.0, 0.4));
                    }
                }
            }
        }
        all.sort_by_key(|(triad, ..)| *triad);
        all
    }

    fn quality(&self, at: &Positions) -> f64 {
        let l = self.length;
        let far = |a: Point, b: Point| (a.0 - b.0).hypot(a.1 - b.1) / l;
        let mut total = 0.0;
        for (a, b) in &self.bonds {
            total += 3.0 * (far(at[a], at[b]) - 1.0).abs().powi(2).min(1.0);
        }
        for ([a, center, c], ideal, weight) in &self.ideal {
            let (p, o, q) = (at[a], at[center], at[c]);
            let angle = ((p.1 - o.1).atan2(p.0 - o.0) - (q.1 - o.1).atan2(q.0 - o.0)).abs();
            let angle = angle.min(TAU - angle);
            total += weight * ((angle - ideal).abs() / (PI / 6.0)).powi(2).min(4.0) * 0.5;
        }
        // Los tres recorridos que siguen comparaban cada cosa con todas las
        // demás: con 900 átomos eso es más de dos millones de parejas. La
        // rejilla descarta las que están lejos, que son las que sumaban cero,
        // así que la cuenta sale idéntica; sólo que antes. El orden de las
        // sumas se conserva, para que no cambie ni el último bit.
        let boxes: Vec<Box2> = self
            .bonds
            .iter()
            .map(|(a, b)| {
                let (p, q) = (at[a], at[b]);
                (p.0.min(q.0), p.1.min(q.1), p.0.max(q.0), p.1.max(q.1))
            })
            .collect();
        let mut bonds_near = Grid::new(l);
        for (i, area) in boxes.iter().enumerate() {
            bonds_near.add(i, *area);
        }
        let mut found = Vec::new();
        for (i, (a, b)) in self.bonds.iter().enumerate() {
            bonds_near.near(boxes[i], &mut found);
            for j in found.iter().copied().filter(|j| *j > i) {
                let (c, d) = &self.bonds[j];
                if a != c
                    && a != d
                    && b != c
                    && b != d
                    && segments_cross(at[a], at[b], at[c], at[d], CrossingRule::StrictSides)
                {
                    total += 6.0;
                }
            }
        }
        let ids: Vec<(AtomId, Point, f64)> =
            at.iter().map(|(id, p)| (*id, *p, self.label.get(id).copied().unwrap_or(0.0))).collect();
        let mut atoms_near = Grid::new(l);
        for (i, (_, p, _)) in ids.iter().enumerate() {
            atoms_near.add(i, (p.0, p.1, p.0, p.1));
        }
        for (i, (a, p, wide)) in ids.iter().enumerate() {
            // La misma ventana que descartaba el recorrido completo.
            atoms_near.near((p.0 - 2.0 * l, p.1 - l, p.0 + 2.0 * l, p.1 + l), &mut found);
            for j in found.iter().copied().filter(|j| *j > i) {
                let (b, q, other) = &ids[j];
                if (p.0 - q.0).abs() > 2.0 * l
                    || (p.1 - q.1).abs() > l
                    || self.neighbors.get(a).is_some_and(|n| n.contains(b))
                {
                    continue;
                }
                let room = 0.62 + (wide + other) * 0.6;
                total += 8.0 * (room - far(*p, *q)).max(0.0) / room;
            }
            // Más allá de este radio el término vale exactamente cero.
            let radius = l * (0.3 + wide * 0.4).max(0.0);
            bonds_near.near((p.0 - radius, p.1 - radius, p.0 + radius, p.1 + radius), &mut found);
            for j in found.iter().copied() {
                let (b, c) = &self.bonds[j];
                if a == b || a == c {
                    continue;
                }
                let (near, _) = polish::point_segment_distance(*p, at[b], at[c]);
                total += 5.0 * (0.3 + wide * 0.4 - near / l).max(0.0);
            }
        }
        total
    }

    /// Ajusta escala, giro, posición y mano para parecerse a `original`.
    fn settle(&self, raw: &Positions, original: &Positions) -> (Positions, f64) {
        let lengths: f64 =
            self.bonds.iter().map(|(a, b)| (raw[a].0 - raw[b].0).hypot(raw[a].1 - raw[b].1)).sum::<f64>();
        let scale = if lengths > 0.0 { self.length * self.bonds.len() as f64 / lengths } else { 1.0 };
        let (from, to) = (center(raw.values().copied()), center(original.values().copied()));
        let pairs: Vec<(Point, Point)> = raw
            .iter()
            .map(|(id, p)| {
                let q = original[id];
                (((p.0 - from.0) * scale, (p.1 - from.1) * scale), (q.0 - to.0, q.1 - to.1))
            })
            .collect();
        let (mut dot, mut cross) = (0.0, 0.0);
        for (p, q) in &pairs {
            dot += p.0 * q.0 + p.1 * q.1;
            cross += p.0 * q.1 - p.1 * q.0;
        }
        let best = if dot.hypot(cross) > 1e-6 { cross.atan2(dot) } else { 0.0 };
        let angle = self.snapped(&pairs, raw, best);
        let (sin, cos) = angle.sin_cos();
        let placed: Positions = raw
            .keys()
            .zip(&pairs)
            .map(|(id, (p, _))| (*id, (p.0 * cos - p.1 * sin + to.0, p.0 * sin + p.1 * cos + to.1)))
            .collect();
        let square: f64 = placed
            .iter()
            .map(|(id, p)| (p.0 - original[id].0).powi(2) + (p.1 - original[id].1).powi(2))
            .sum();
        let change = (square / placed.len().max(1) as f64).sqrt() / self.length;
        (placed, change)
    }

    /// El giro más próximo a `wanted` con el que los enlaces quedan en
    /// múltiplos de 30°.
    fn snapped(&self, pairs: &[(Point, Point)], raw: &Positions, wanted: f64) -> f64 {
        let index: HashMap<AtomId, usize> = raw.keys().enumerate().map(|(i, id)| (*id, i)).collect();
        // Media circular de las direcciones módulo 30°.
        let (mut x, mut y) = (0.0, 0.0);
        for (a, b) in &self.bonds {
            let (p, q) = (pairs[index[a]].0, pairs[index[b]].0);
            let phase = (q.1 - p.1).atan2(q.0 - p.0) * 12.0;
            (x, y) = (x + phase.cos(), y + phase.sin());
        }
        if x.hypot(y) < 0.3 * self.bonds.len() as f64 {
            return wanted;
        }
        let offset = -y.atan2(x) / 12.0;
        offset + ((wanted - offset) / (PI / 6.0)).round() * (PI / 6.0)
    }
}

fn tidy(sketch: &Sketch, original: &Positions) -> Positions {
    let ids: Vec<AtomId> = original.keys().copied().collect();
    let index: HashMap<AtomId, usize> = ids.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let atoms: Vec<polish::Atom> = sketch
        .graph
        .atoms()
        .map(|atom| polish::Atom {
            id: atom.id,
            position: (atom.x, atom.y),
            is_carbon: atom.element == "C",
            is_hydrogen: atom.element == "H",
            is_aromatic: sketch.graph.bonds_of(atom.id).any(|bond| bond.is_aromatic),
        })
        .collect();
    let bonds: Vec<polish::Bond> = crate::prepare::unique_bonds(sketch.graph)
        .iter()
        .map(|bond| polish::Bond {
            a: index[&bond.a1_id],
            b: index[&bond.a2_id],
            order: i64::from(bond.order),
            is_aromatic: bond.is_aromatic,
        })
        .collect();
    let parameters = polish::Parameters {
        iterations: 72,
        target_length: sketch.length,
        length_weight: 0.42,
        angle_weight: 0.030,
        collision_weight: 0.28,
        label_bond_weight: 0.18,
        damping: 0.78,
        max_step: 7.0,
        max_component_scale: 4.0,
        compensated_sum: true,
    };
    let result = polish::optimize(&atoms, &bonds, &[(0..atoms.len()).collect()], &parameters);
    ids.into_iter().zip(result).collect()
}

/// Aplica un dibujo a una copia del grafo.
pub fn apply(graph: &MolGraph, layout: &Layout) -> MolGraph {
    let mut result = graph.clone();
    for (id, (x, y)) in &layout.positions {
        if let Some(atom) = graph.atom(*id) {
            let mut atom = atom.clone();
            (atom.x, atom.y) = (*x, *y);
            result.put_atom(atom);
        }
    }
    for (id, wedge) in &layout.wedges {
        if let Some(bond) = graph.bond(*id) {
            let mut bond = bond.clone();
            set_wedge(&mut bond, *wedge);
            result.put_bond(bond);
        }
    }
    result
}

/// Cambia el trazo de un enlace; con `None` queda liso.
pub fn set_wedge(bond: &mut chemuson_document::Bond, wedge: Option<(AtomId, BondStereo)>) {
    match wedge {
        None => (bond.style, bond.stereo) = (BondStyle::Plain, BondStereo::None),
        Some((from, direction)) => {
            if bond.a1_id != from {
                std::mem::swap(&mut bond.a1_id, &mut bond.a2_id);
            }
            let style = if direction == BondStereo::Up { BondStyle::Wedge } else { BondStyle::Hashed };
            (bond.style, bond.stereo) = (style, direction);
        }
    }
}

/// Propuestas para una molécula, de mejor a peor, todas con su identidad.
pub fn layouts(
    service: &Service,
    graph: &MolGraph,
    molecule: &BTreeSet<AtomId>,
    bond_length: f64,
    aim: Aim,
    cancel: &Cancel,
) -> Result<Vec<Layout>, Fault> {
    let part = drawing_of(graph, molecule);
    let sketch = Sketch::new(&part, bond_length);
    if sketch.bonds.is_empty() {
        return Ok(Vec::new());
    }
    let original: Positions = part.atoms().map(|atom| (atom.id, (atom.x, atom.y))).collect();
    let before = stereo::derive(service, &part, cancel)?;
    let mut all = Vec::new();
    let mut add = |name: &str, raw: &Positions, wedges: BTreeMap<BondId, Option<(AtomId, BondStereo)>>| {
        let (positions, change) = sketch.settle(raw, &original);
        let quality = sketch.quality(&positions);
        all.push(Layout { name: name.to_owned(), positions, wedges, quality, change });
    };
    add("retocada", &tidy(&sketch, &original), BTreeMap::new());
    if !is_projection(graph, molecule) {
        let answer = service.request_with(&payload(&part, "graph_redraw"), LIMIT, cancel, |_| {})?;
        for candidate in answer["candidates"].as_array().into_iter().flatten() {
            let name = candidate["name"].as_str().unwrap_or_default();
            let position = |id: &AtomId| {
                let p = &candidate["positions"][id.to_string()];
                Some((*id, (p[0].as_f64()?, -p[1].as_f64()?)))
            };
            let Some(raw) = original.keys().map(position).collect::<Option<Positions>>() else { continue };
            for mirrored in [false, true] {
                let raw: Positions =
                    raw.iter().map(|(id, p)| (*id, (if mirrored { -p.0 } else { p.0 }, p.1))).collect();
                let mut wedges: BTreeMap<BondId, Option<(AtomId, BondStereo)>> =
                    part.bonds().filter(|bond| is_directional(bond)).map(|bond| (bond.id, None)).collect();
                for wedge in candidate["wedges"].as_array().into_iter().flatten() {
                    let (Some(from), Some(to)) = (wedge[0].as_i64(), wedge[1].as_i64()) else { continue };
                    // Reflejar el papel cambia la mano; invertir las cuñas la repone.
                    let up = (wedge[2] == "up") != mirrored;
                    let direction = if up { BondStereo::Up } else { BondStereo::Down };
                    if let Some(bond) = part.bonds_of(from).find(|b| b.a1_id == to || b.a2_id == to) {
                        wedges.insert(bond.id, Some((from, direction)));
                    }
                }
                add(name, &raw, wedges);
            }
        }
    }
    // Se comprueban por orden y sólo hasta tener suficientes.
    all.sort_by(|a, b| aim.rank(a).total_cmp(&aim.rank(b)));
    let mut good: Vec<Layout> = Vec::new();
    let senses = centres(&part);
    let stacked = crate::prepare::stacks(&part);
    for mut layout in all {
        if good.len() >= if aim == Aim::Tidy { 1 } else { 6 } {
            break;
        }
        let repeated = |other: &Layout| {
            let close = |(id, p): (&AtomId, &Point)| {
                let q = other.positions[id];
                (p.0 - q.0).hypot(p.1 - q.1) < 0.2 * bond_length
            };
            layout.positions.iter().all(close)
        };
        if good.iter().any(repeated) {
            continue;
        }
        // RDKit no sabe nada de los ejes: se los reponemos, o el dibujo no vale.
        let Some(wedges) = crate::chains::restore(&part, &apply(&part, &layout)) else { continue };
        layout.wedges.extend(wedges);
        // Dos átomos en el mismo punto se entienden como uno solo dibujado dos veces.
        if !stacked && crate::prepare::stacks(&apply(&part, &layout)) {
            continue;
        }
        layout.wedges.extend(crate::wedges::readable(&apply(&part, &layout)));
        // Y nuestro lector tiene que decir lo mismo que decía, no sólo RDKit.
        if !same_centres(&senses, &centres(&apply(&part, &layout))) {
            continue;
        }
        let after = stereo::derive(service, &apply(&part, &layout), cancel)?;
        if same_identity(&before, &after) {
            good.push(layout);
        }
    }
    Ok(good)
}

impl Aim {
    /// Un dibujo parecido al actual gana a otro algo más regular.
    fn rank(self, layout: &Layout) -> f64 {
        match self {
            Aim::Clean => layout.quality + 0.9 * layout.change.min(4.0),
            Aim::Tidy => 0.25 * layout.quality + 12.0 * layout.change,
            Aim::Another => layout.quality,
        }
    }
}

/// La configuración de cada centro que el dibujo declara, sin letras.
fn centres(graph: &MolGraph) -> BTreeMap<AtomId, Centre> {
    let m = perception::structural(graph);
    let all = perception::layout(graph, &m).centres.into_iter().enumerate();
    all.filter_map(|(atom, centre)| Some((m.atom_id(atom), centre.ok()?))).collect()
}

/// Si lo que estaba declarado sigue igual. Lo que no se leía puede empezar a leerse.
fn same_centres(before: &BTreeMap<AtomId, Centre>, after: &BTreeMap<AtomId, Centre>) -> bool {
    before.iter().all(|(atom, centre)| after.get(atom) == Some(centre))
}

fn same_identity(before: &stereo::Drawn, after: &stereo::Drawn) -> bool {
    let smiles = |drawn: &stereo::Drawn| {
        let mut all: Vec<String> = drawn.fragments.iter().map(|(_, smiles)| smiles.clone()).collect();
        all.sort();
        all
    };
    before.cip == after.cip && before.ez == after.ez && smiles(before) == smiles(after)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chemuson_document::{Atom, Bond};

    /// La cuenta de calidad, comparando cada cosa con todas las demás: lo que
    /// hacía antes de la rejilla. Está aquí para comprobar que la rejilla no
    /// cambia el resultado, ni en el último bit.
    fn brute_quality(sketch: &Sketch, at: &Positions) -> f64 {
        let l = sketch.length;
        let far = |a: Point, b: Point| (a.0 - b.0).hypot(a.1 - b.1) / l;
        let mut total = 0.0;
        for (a, b) in &sketch.bonds {
            total += 3.0 * (far(at[a], at[b]) - 1.0).abs().powi(2).min(1.0);
        }
        for ([a, center, c], ideal, weight) in &sketch.ideal {
            let (p, o, q) = (at[a], at[center], at[c]);
            let angle = ((p.1 - o.1).atan2(p.0 - o.0) - (q.1 - o.1).atan2(q.0 - o.0)).abs();
            let angle = angle.min(TAU - angle);
            total += weight * ((angle - ideal).abs() / (PI / 6.0)).powi(2).min(4.0) * 0.5;
        }
        for (i, (a, b)) in sketch.bonds.iter().enumerate() {
            for (c, d) in &sketch.bonds[i + 1..] {
                if a != c
                    && a != d
                    && b != c
                    && b != d
                    && segments_cross(at[a], at[b], at[c], at[d], CrossingRule::StrictSides)
                {
                    total += 6.0;
                }
            }
        }
        let ids: Vec<(AtomId, Point, f64)> =
            at.iter().map(|(id, p)| (*id, *p, sketch.label.get(id).copied().unwrap_or(0.0))).collect();
        for (i, (a, p, wide)) in ids.iter().enumerate() {
            for (b, q, other) in &ids[i + 1..] {
                if (p.0 - q.0).abs() > 2.0 * l
                    || (p.1 - q.1).abs() > l
                    || sketch.neighbors.get(a).is_some_and(|n| n.contains(b))
                {
                    continue;
                }
                let room = 0.62 + (wide + other) * 0.6;
                total += 8.0 * (room - far(*p, *q)).max(0.0) / room;
            }
            for (b, c) in &sketch.bonds {
                if a == b || a == c {
                    continue;
                }
                let (near, _) = polish::point_segment_distance(*p, at[b], at[c]);
                total += 5.0 * (0.3 + wide * 0.4 - near / l).max(0.0);
            }
        }
        total
    }

    /// Un dibujo con de todo: anillos, cadenas, rótulos largos, átomos
    /// encimados, enlaces que se cruzan y trozos sueltos muy lejos.
    fn tangle(seed: u64) -> MolGraph {
        let mut graph = MolGraph::new();
        let mut next = seed;
        let mut random = move || {
            next = next.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((next >> 33) as f64 / (1u64 << 31) as f64) - 1.0
        };
        let mut previous = Vec::new();
        for i in 0..60 {
            let element = ["C", "C", "C", "O", "N", "Cl", "CH3"][i % 7];
            let (x, y) = (random() * 220.0, random() * 160.0);
            previous.push(graph.put_atom(Atom::new(element, x, y)));
        }
        for i in 0..previous.len() {
            for step in [1, 7, 23] {
                if i + step < previous.len() && (i + step) % 3 == 0 {
                    let mut bond = Bond::new(previous[i], previous[i + step]);
                    bond.order = if i % 5 == 0 { 2 } else { 1 };
                    graph.put_bond(bond);
                }
            }
        }
        graph
    }

    #[test]
    fn the_grid_does_not_change_the_quality_of_a_drawing() {
        for seed in 1..=12 {
            let graph = tangle(seed);
            let sketch = Sketch::new(&graph, 40.0);
            let at: Positions = graph.atoms().map(|atom| (atom.id, (atom.x, atom.y))).collect();
            assert_eq!(
                sketch.quality(&at).to_bits(),
                brute_quality(&sketch, &at).to_bits(),
                "la rejilla cambió la cuenta con la semilla {seed}"
            );
        }
    }

    /// Y con todo pegado en un punto, que es donde una rejilla se rompe.
    #[test]
    fn the_quality_survives_everything_in_the_same_place() {
        let mut graph = MolGraph::new();
        let ids: Vec<_> = (0..40).map(|_| graph.put_atom(Atom::new("O", 0.0, 0.0))).collect();
        for pair in ids.windows(2) {
            graph.put_bond(Bond::new(pair[0], pair[1]));
        }
        let sketch = Sketch::new(&graph, 40.0);
        let at: Positions = graph.atoms().map(|atom| (atom.id, (atom.x, atom.y))).collect();
        assert_eq!(sketch.quality(&at).to_bits(), brute_quality(&sketch, &at).to_bits());
    }
}
