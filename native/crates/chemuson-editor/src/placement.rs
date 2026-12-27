//! Elección de la posición de átomos nuevos: ángulos químicos y colisiones.

use chemuson_document::{AtomId, Bond, BondStyle, Document, MolGraph, Point};
use chemuson_render::label::{nitrogen_context, Nitrogen};

use crate::angles::{self, distance, endpoint, segment_distance, segments_cross};
use crate::tool::DrawOptions;

pub const ATOM_RADIUS: f64 = 16.0;
const OCCUPIED: f64 = 20.0;
const OCCUPIED_CROWDED: f64 = 8.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Geometry {
    Linear,
    Planar,
    Tetrahedral,
}

pub fn position(graph: &MolGraph, id: AtomId) -> Option<Point> {
    graph.atom(id).map(|atom| Point::new(atom.x, atom.y))
}

fn shapes(bond: &&Bond) -> bool {
    bond.style.is_structural()
}

/// Ángulos ya ocupados alrededor de un átomo, sin contar `except`.
pub fn occupied(graph: &MolGraph, id: AtomId, except: Option<AtomId>) -> Vec<f64> {
    let Some(origin) = position(graph, id) else {
        return Vec::new();
    };
    graph
        .bonds_of(id)
        .filter(shapes)
        .map(|bond| bond.other(id))
        .filter(|other| Some(*other) != except)
        .filter_map(|other| position(graph, other))
        .map(|p| angles::direction(origin, p))
        .collect()
}

pub fn geometry(graph: &MolGraph, id: AtomId, order: i32, aromatic: bool) -> Geometry {
    let (mut triple, mut double) = (order >= 3, order == 2 || aromatic);
    let mut doubles = i32::from(order == 2);
    for bond in graph.bonds_of(id).filter(shapes) {
        triple |= bond.order >= 3;
        double |= bond.order == 2 || bond.is_aromatic;
        doubles += i32::from(bond.order == 2 && !bond.is_aromatic);
    }
    let cumulated = doubles >= 2 && graph.atom(id).is_some_and(|atom| matches!(&*atom.element, "C" | "N"));
    if triple || cumulated {
        Geometry::Linear
    } else if double
        || (graph.atom(id).is_some_and(|a| a.element == "N")
            && nitrogen_context(graph, id) == Nitrogen::Planar)
    {
        Geometry::Planar
    } else {
        Geometry::Tetrahedral
    }
}

fn candidates(geometry: Geometry, existing: &[f64], mouse: f64) -> Vec<f64> {
    let around = |step: f64, base: f64| {
        let count = (360.0 / step).round() as i32;
        angles::unique((0..count).map(|i| base + step * f64::from(i)))
    };
    match (geometry, existing) {
        (Geometry::Tetrahedral, []) => around(60.0, angles::snap(mouse, 60.0)),
        (Geometry::Tetrahedral, _) => {
            angles::unique(existing.iter().flat_map(|a| [a + angles::ZIGZAG, a - angles::ZIGZAG]))
        }
        (Geometry::Planar, _) => {
            around(120.0, existing.first().copied().unwrap_or_else(|| angles::snap(mouse, 120.0)))
        }
        (Geometry::Linear, _) => {
            around(180.0, existing.first().copied().unwrap_or_else(|| angles::snap(mouse, 180.0)))
        }
    }
}

/// Direcciones libres y químicamente razonables para un enlace nuevo.
pub fn free_directions(
    existing: &[f64],
    geometry: Geometry,
    mouse: f64,
    options: &DrawOptions,
    grid: bool,
) -> Vec<f64> {
    let crowded = geometry == Geometry::Tetrahedral && existing.len() >= 3;
    let mut found = if crowded { angles::gaps(existing) } else { candidates(geometry, existing, mouse) };
    if !crowded && options.fixed_angles && grid {
        // Sólo se ajusta a la rejilla lo que ya está casi en ella: un
        // esqueleto girado conserva su propia orientación.
        found = found
            .into_iter()
            .map(|a| {
                let snapped = angles::snap(a, options.angle_step);
                if distance(snapped, a) < 3.0 {
                    snapped
                } else {
                    a
                }
            })
            .collect();
    }
    let tolerance = if crowded { OCCUPIED_CROWDED } else { OCCUPIED };
    found.retain(|a| existing.iter().all(|other| distance(*a, *other) > tolerance));
    if found.is_empty() {
        found = angles::gaps(existing);
    }
    if found.is_empty() {
        found = candidates(geometry, &[], mouse);
    }
    found
}

/// Penalización por cruzar o pisar lo que ya está dibujado.
pub fn clash(document: &Document, anchor: Option<AtomId>, from: Point, to: Point) -> f64 {
    let graph = document.graph();
    let unit = document.settings().bond_length;
    let (near_atom, near_bond) = (unit * 0.65, unit * 0.2);
    let target = nearest_atom(document, to, ATOM_RADIUS.min(unit * 0.4), None);
    let ignored = |id: AtomId| Some(id) == anchor || Some(id) == target;
    let mut score = 0.0;
    for atom in graph.atoms().filter(|a| !ignored(a.id)) {
        let d = to.distance(Point::new(atom.x, atom.y));
        if d < near_atom {
            score += 100.0 + (near_atom - d) * 5.0;
        }
    }
    for bond in graph.bonds().filter(|b| !ignored(b.a1_id) && !ignored(b.a2_id)) {
        let (Some(a), Some(b)) = (position(graph, bond.a1_id), position(graph, bond.a2_id)) else {
            continue;
        };
        if segments_cross(from, to, a, b) {
            score += 100.0;
        }
        let d = segment_distance(from, to, a, b);
        if d < near_bond {
            score += 100.0 + (near_bond - d) * 5.0;
        }
    }
    score
}

/// Mejor dirección cerca de la que indica el puntero.
#[allow(clippy::too_many_arguments)]
pub fn pick_direction(
    document: &Document,
    anchor: Option<AtomId>,
    from: Point,
    mouse: f64,
    order: i32,
    aromatic: bool,
    options: &DrawOptions,
    grid: bool,
) -> f64 {
    let graph = document.graph();
    let existing = anchor.map(|id| occupied(graph, id, None)).unwrap_or_default();
    let shape = match anchor {
        Some(id) => geometry(graph, id, order, aromatic),
        None if order >= 3 => Geometry::Linear,
        None if order == 2 || aromatic => Geometry::Planar,
        None => Geometry::Tetrahedral,
    };
    let length = document.settings().bond_length;
    free_directions(&existing, shape, mouse, options, grid)
        .into_iter()
        .map(|angle| {
            (distance(angle, mouse) + clash(document, anchor, from, endpoint(from, angle, length)), angle)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map_or(mouse, |(_, angle)| angle)
}

/// Dirección que toma un enlace cuando se hace clic sin arrastrar.
pub fn default_direction(
    document: &Document,
    anchor: AtomId,
    order: i32,
    aromatic: bool,
    options: &DrawOptions,
    last: Option<(f64, f64)>,
) -> f64 {
    let graph = document.graph();
    let Some(from) = position(graph, anchor) else {
        return 0.0;
    };
    let existing = occupied(graph, anchor, None);
    let step = match geometry(graph, anchor, order, aromatic) {
        Geometry::Linear => 180.0,
        _ => 120.0,
    };
    let wanted = match (&*existing, last) {
        // Sin vecinos, el primer enlace sale en la dirección habitual de un esqueleto.
        ([], _) => 30.0,
        // Una cadena que se alarga clic a clic sigue en zigzag.
        ([only], Some((angle, turn))) if step < 180.0 && distance(*only + 180.0, angle) <= OCCUPIED => {
            angle + turn * 60.0
        }
        ([only], _) if step < 180.0 => {
            let (up, down) = (only + step, only - step);
            // Se prefiere la opción que continúa el zigzag del vecino.
            let previous = graph
                .neighbors(anchor)
                .next()
                .map(|(_, atom)| atom.id)
                .and_then(|n| Some((position(graph, n)?, occupied(graph, n, Some(anchor)))));
            match previous {
                Some((origin, others)) if !others.is_empty() => {
                    let reach = |angle: f64| {
                        let tip = endpoint(from, angle, 1.0);
                        others
                            .iter()
                            .map(|o| tip.distance(endpoint(origin, *o, 1.0)))
                            .fold(f64::INFINITY, f64::min)
                    };
                    if reach(up) >= reach(down) {
                        up
                    } else {
                        down
                    }
                }
                _ => up,
            }
        }
        ([only], _) => only + 180.0,
        _ => angles::widest_gap(&existing),
    };
    pick_direction(document, Some(anchor), from, wanted.rem_euclid(360.0), order, aromatic, options, false)
}

pub fn nearest_atom(document: &Document, p: Point, radius: f64, except: Option<AtomId>) -> Option<AtomId> {
    document
        .graph()
        .atoms()
        .filter(|atom| Some(atom.id) != except)
        .map(|atom| (p.distance(Point::new(atom.x, atom.y)), atom.id))
        .filter(|(d, _)| *d <= radius)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, id)| id)
}

/// Átomo dador de un enlace coordinativo: nunca el centro si el otro no lo es.
pub fn donor(graph: &MolGraph, a: AtomId, b: AtomId, preferred: Option<AtomId>) -> AtomId {
    if let Some(id) = preferred.filter(|id| *id == a || *id == b) {
        return id;
    }
    let center = |id| graph.atom(id).is_some_and(|atom| atom.is_coordination_center);
    if center(a) && !center(b) {
        b
    } else {
        a
    }
}

pub fn is_dative(style: BondStyle) -> bool {
    style == BondStyle::Coordination
}
