//! La estereoquímica que declara una proyección dibujada.
//!
//! Una proyección de Haworth o de Fischer no lleva cuñas: dice la
//! configuración con su convenio de dibujo. En la de Haworth el anillo se ve
//! de canto —el borde grueso es el de delante— y cada sustituyente sale
//! recto hacia arriba o hacia abajo de ese plano; en la de Fischer los
//! enlaces horizontales de cada cruce apuntan hacia quien mira.
//!
//! Sin traducir ese convenio, el motor químico recibe un dibujo plano y sin
//! cuñas, y entonces la α-D-glucosa y la β-D-glucosa son para él la misma
//! molécula: glucosa sin estereoquímica. Aquí se levanta el dibujo al
//! espacio —una profundidad por átomo— para que la configuración se lea de
//! la geometría. **El dibujo no se toca**: esto es sólo lo que se le manda
//! al motor.
use std::collections::{BTreeMap, BTreeSet, HashSet, VecDeque};

use chemuson_document::{AtomId, BondStyle, MolGraph};

/// Lugar en el espacio de un átomo, en las coordenadas del documento.
pub type Spot = (f64, f64, f64);

/// Hasta cuántos grados de la vertical sigue siendo «arriba o abajo». Los
/// sustituyentes de una Haworth salen rectos, pero uno puede inclinarse para
/// no pisar un vértice: el que más, veintinueve grados.
const UPRIGHT: f64 = 40.0;
/// Y cuánto puede apartarse de la horizontal un brazo de una cruz de Fischer.
const FLAT: f64 = 10.0;

/// Lo que hay que mandarle al motor cuando el dibujo trae proyecciones.
///
/// Devuelve sólo los átomos de una proyección reconocida; los demás van como
/// están, planos. Vacío significa que no hay nada que levantar.
pub fn spatial(graph: &MolGraph) -> BTreeMap<AtomId, Spot> {
    let mut out = BTreeMap::new();
    for ring in haworth_rings(graph) {
        lift_haworth(graph, &ring, &mut out);
    }
    lift_fischer(graph, &mut out);
    out
}

/// Los anillos dibujados en perspectiva a la manera de Haworth: ciclo de
/// cinco o seis con al menos un borde grueso, con sustituyentes, y todos
/// ellos rectos hacia arriba o hacia abajo.
fn haworth_rings(graph: &MolGraph) -> Vec<Vec<AtomId>> {
    let in_ring = graph.ring_bonds();
    if !graph.bonds().any(|bond| bond.style == BondStyle::Bold && in_ring.contains(&bond.id)) {
        return Vec::new();
    }
    let mut rings = Vec::new();
    let mut seen: BTreeSet<AtomId> = BTreeSet::new();
    for bond in graph.bonds().filter(|b| b.style == BondStyle::Bold && in_ring.contains(&b.id)) {
        if seen.contains(&bond.a1_id) {
            continue;
        }
        let Some(ring) = ring_through(graph, &in_ring, bond.a1_id) else { continue };
        seen.extend(ring.iter().copied());
        if (ring.len() == 5 || ring.len() == 6) && upright_groups(graph, &ring) {
            rings.push(ring);
        }
    }
    rings
}

/// El ciclo de enlaces de anillo que pasa por un átomo, recorrido en orden.
fn ring_through(
    graph: &MolGraph,
    in_ring: &HashSet<chemuson_document::BondId>,
    start: AtomId,
) -> Option<Vec<AtomId>> {
    let step = |from: AtomId, previous: Option<AtomId>| -> Option<AtomId> {
        graph
            .bonds_of(from)
            .filter(|bond| in_ring.contains(&bond.id))
            .map(|bond| if bond.a1_id == from { bond.a2_id } else { bond.a1_id })
            .find(|next| Some(*next) != previous)
    };
    let mut ring = vec![start];
    let mut previous = None;
    let mut current = start;
    loop {
        let next = step(current, previous)?;
        if next == start {
            return Some(ring);
        }
        if ring.len() > 8 || ring.contains(&next) {
            return None;
        }
        ring.push(next);
        previous = Some(current);
        current = next;
    }
}

/// ¿Todos los sustituyentes del anillo salen rectos hacia arriba o hacia
/// abajo? Es lo que distingue una Haworth de una silla, donde la mitad de
/// los grupos van casi horizontales —los ecuatoriales—.
fn upright_groups(graph: &MolGraph, ring: &[AtomId]) -> bool {
    let mut count = 0;
    for id in ring {
        let Some(center) = graph.atom(*id) else { return false };
        for (_, other) in graph.neighbors(*id) {
            if ring.contains(&other.id) {
                continue;
            }
            count += 1;
            let (dx, dy) = (other.x - center.x, other.y - center.y);
            let length = dx.hypot(dy);
            if length < 1e-6 || (dx / length).abs() > UPRIGHT.to_radians().sin() {
                return false;
            }
        }
    }
    count > 0
}

/// Levanta un anillo de Haworth: el anillo pasa a ser plano y horizontal, su
/// altura dibujada se convierte en profundidad —lo de abajo viene hacia
/// quien mira, que es lo que dice el borde grueso— y cada sustituyente
/// conserva de qué cara está.
fn lift_haworth(graph: &MolGraph, ring: &[AtomId], out: &mut BTreeMap<AtomId, Spot>) {
    let middle =
        ring.iter().filter_map(|id| graph.atom(*id)).map(|atom| atom.y).sum::<f64>() / ring.len() as f64;
    for id in ring {
        let Some(atom) = graph.atom(*id) else { continue };
        out.insert(*id, (atom.x, middle, atom.y - middle));
    }
    // Y lo que cuelga de cada carbono, con su cara y a su profundidad.
    for id in ring {
        let Some(center) = graph.atom(*id) else { continue };
        let depth = center.y - middle;
        let mut queue: VecDeque<(AtomId, AtomId)> = VecDeque::new();
        for (_, other) in graph.neighbors(*id) {
            if !ring.contains(&other.id) {
                queue.push_back((other.id, *id));
            }
        }
        while let Some((current, parent)) = queue.pop_front() {
            if out.contains_key(&current) {
                continue;
            }
            let (Some(atom), Some(before)) = (graph.atom(current), graph.atom(parent)) else {
                continue;
            };
            let height = out.get(&parent).map(|spot| spot.1).unwrap_or(middle);
            out.insert(current, (atom.x, height + (atom.y - before.y), depth));
            for (_, other) in graph.neighbors(current) {
                if other.id != parent && !ring.contains(&other.id) {
                    queue.push_back((other.id, current));
                }
            }
        }
    }
}

/// En una cruz de Fischer los brazos horizontales vienen hacia quien mira y
/// la cadena vertical se va al fondo. Aquí se adelantan los horizontales de
/// cada cruce; el resto del dibujo se queda donde está.
fn lift_fischer(graph: &MolGraph, out: &mut BTreeMap<AtomId, Spot>) {
    let crosses: Vec<AtomId> = graph.atoms().map(|atom| atom.id).filter(|id| is_cross(graph, *id)).collect();
    // Una cruz suelta no es una proyección: cuatro enlaces en ángulo recto
    // salen en cualquier dibujo hecho sobre una cuadrícula. Lo que delata a
    // una de Fischer es la cadena, dos cruces o más encadenadas en vertical.
    let centers: Vec<AtomId> = crosses
        .iter()
        .copied()
        .filter(|id| {
            let Some(center) = graph.atom(*id) else { return false };
            graph.neighbors(*id).any(|(_, other)| {
                let (dx, dy) = (other.x - center.x, other.y - center.y);
                let length = dx.hypot(dy);
                length > 1e-6 && (dx / length).abs() < FLAT.to_radians().sin() && crosses.contains(&other.id)
            })
        })
        .collect();
    if centers.len() < 2 {
        return;
    }
    for id in &centers {
        let Some(center) = graph.atom(*id) else { continue };
        out.entry(*id).or_insert((center.x, center.y, 0.0));
        for (_, other) in graph.neighbors(*id) {
            if centers.contains(&other.id) {
                continue;
            }
            let (dx, dy) = (other.x - center.x, other.y - center.y);
            let length = dx.hypot(dy);
            if length < 1e-6 || (dy / length).abs() > FLAT.to_radians().sin() {
                continue;
            }
            out.insert(other.id, (other.x, other.y, length));
            // Lo que siga colgando de ese brazo se adelanta con él.
            for (_, far) in graph.neighbors(other.id) {
                if far.id != *id && !centers.contains(&far.id) {
                    out.entry(far.id).or_insert((far.x, far.y, length));
                }
            }
        }
    }
}

/// Un cruce de Fischer: cuatro enlaces, dos verticales y dos horizontales.
fn is_cross(graph: &MolGraph, id: AtomId) -> bool {
    let Some(center) = graph.atom(id) else { return false };
    let (mut flat, mut tall, mut count) = (0, 0, 0);
    for (_, other) in graph.neighbors(id) {
        count += 1;
        let (dx, dy) = (other.x - center.x, other.y - center.y);
        let length = dx.hypot(dy);
        if length < 1e-6 {
            return false;
        }
        if (dy / length).abs() < FLAT.to_radians().sin() {
            flat += 1;
        } else if (dx / length).abs() < FLAT.to_radians().sin() {
            tall += 1;
        }
    }
    count == 4 && flat == 2 && tall == 2
}
