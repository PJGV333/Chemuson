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

/// Hasta cuántos grados de **la perpendicular al anillo** sigue siendo
/// «arriba o abajo». Los sustituyentes de una Haworth salen rectos, pero uno
/// puede inclinarse para no pisar un vértice: el que más, veintinueve
/// grados.
///
/// Lo que se mide no es el ángulo con la vertical de la hoja: es el ángulo
/// con los ejes **del propio dibujo**. Girar la hoja no cambia una
/// molécula, y antes sí la cambiaba: una Haworth girada cuarenta y cinco
/// grados dejaba de reconocerse y perdía su estereoquímica.
const UPRIGHT: f64 = 40.0;
/// Y cuánto puede apartarse un brazo de una cruz de Fischer de la
/// perpendicular a su cadena.
const FLAT: f64 = 10.0;

/// Cuánto tiene que estar aplastado un anillo para pasar por una Haworth:
/// su anchura, al menos esta vez su altura. Un hexágono regular da 0,87 de
/// punta y 1,15 de lado, así que ninguno de los dos cuela; las plantillas de
/// ChemUSON dan 3,33 la piranosa y 1,85 la furanosa.
///
/// Esto es lo que impide que un anillo cualquiera con un enlace grueso y
/// unos sustituyentes verticales se lea como una proyección y acabe
/// declarando una estereoquímica que nadie dijo.
const SQUASHED: f64 = 1.3;

/// Un vector del plano del dibujo.
type Vec2 = (f64, f64);

fn minus(a: Vec2, b: Vec2) -> Vec2 {
    (a.0 - b.0, a.1 - b.1)
}

fn dot(a: Vec2, b: Vec2) -> f64 {
    a.0 * b.0 + a.1 * b.1
}

fn unit(v: Vec2) -> Option<Vec2> {
    let length = v.0.hypot(v.1);
    (length > 1e-9).then(|| (v.0 / length, v.1 / length))
}

/// El eje de la hoja girado un cuarto de vuelta. La mano que se elige aquí
/// es la que hace que un dibujo reflejado dé el enantiómero, que es lo que
/// tiene que pasar: reflejar no es girar.
fn turned(v: Vec2) -> Vec2 {
    (v.1, -v.0)
}

/// Los ejes propios de una Haworth: hacia dónde está el borde de delante
/// —el grueso— y el eje largo del anillo, perpendicular a él.
struct Frame {
    center: Vec2,
    /// Del centro del anillo hacia el borde grueso: hacia quien mira.
    front: Vec2,
    /// A lo largo del anillo.
    along: Vec2,
}

/// Lo que hay que mandarle al motor cuando el dibujo trae proyecciones.
///
/// Devuelve sólo los átomos de una proyección reconocida; los demás van como
/// están, planos. Vacío significa que no hay nada que levantar.
pub fn spatial(graph: &MolGraph) -> BTreeMap<AtomId, Spot> {
    let mut out = BTreeMap::new();
    for (ring, frame) in haworth_rings(graph) {
        lift_haworth(graph, &ring, &frame, &mut out);
    }
    lift_fischer(graph, &mut out);
    out
}

/// Los anillos dibujados en perspectiva a la manera de Haworth: ciclo de
/// cinco o seis con al menos un borde grueso, con sustituyentes, y todos
/// ellos rectos hacia arriba o hacia abajo.
fn haworth_rings(graph: &MolGraph) -> Vec<(Vec<AtomId>, Frame)> {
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
        if ring.len() != 5 && ring.len() != 6 {
            continue;
        }
        let Some(frame) = frame_of(graph, &ring, &in_ring) else { continue };
        if upright_groups(graph, &ring, &frame) {
            rings.push((ring, frame));
        }
    }
    rings
}

/// Los ejes del anillo, sacados del propio dibujo: el centro, hacia dónde
/// cae el borde grueso y el eje largo. Devuelve nada si el anillo no está
/// aplastado —entonces no es una Haworth, es un anillo corriente— o si no
/// se puede orientar.
fn frame_of(
    graph: &MolGraph,
    ring: &[AtomId],
    in_ring: &HashSet<chemuson_document::BondId>,
) -> Option<Frame> {
    let places: Vec<Vec2> = ring.iter().filter_map(|id| graph.atom(*id)).map(|a| (a.x, a.y)).collect();
    if places.len() != ring.len() {
        return None;
    }
    let n = places.len() as f64;
    let center = (places.iter().map(|p| p.0).sum::<f64>() / n, places.iter().map(|p| p.1).sum::<f64>() / n);
    // El borde de delante es el grueso: hacia allí mira quien lee el dibujo.
    let mut edge = (0.0, 0.0);
    let mut edges = 0.0;
    for bond in graph.bonds() {
        if bond.style != BondStyle::Bold || !in_ring.contains(&bond.id) {
            continue;
        }
        if !ring.contains(&bond.a1_id) || !ring.contains(&bond.a2_id) {
            continue;
        }
        let (Some(a), Some(b)) = (graph.atom(bond.a1_id), graph.atom(bond.a2_id)) else { continue };
        edge = (edge.0 + (a.x + b.x) / 2.0, edge.1 + (a.y + b.y) / 2.0);
        edges += 1.0;
    }
    if edges == 0.0 {
        return None;
    }
    // El eje largo sale de la forma del anillo, no de dónde caiga el borde
    // grueso: en una Haworth de seis el borde de delante son tres enlaces, y
    // su centro no apunta derecho hacia quien mira. El grueso decide
    // solamente el **sentido**: hacia él está la cara de delante.
    let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
    for p in &places {
        let d = minus(*p, center);
        xx += d.0 * d.0;
        yy += d.1 * d.1;
        xy += d.0 * d.1;
    }
    let angle = 0.5 * (2.0 * xy).atan2(xx - yy);
    let long = (angle.cos(), angle.sin());
    let mut front = turned(long);
    let toward = minus((edge.0 / edges, edge.1 / edges), center);
    if dot(toward, front) < 0.0 {
        front = (-front.0, -front.1);
    }
    // La pareja (frente, largo) conserva siempre la misma mano: por eso un
    // dibujo girado da la misma molécula y uno reflejado da el enantiómero.
    let along = turned(front);
    // Un anillo de Haworth se dibuja aplastado: largo a lo ancho y estrecho
    // de alto. Si no lo está, es un anillo corriente con un enlace grueso.
    let spread = |axis: Vec2| -> f64 {
        let values: Vec<f64> = places.iter().map(|p| dot(minus(*p, center), axis)).collect();
        values.iter().copied().fold(f64::MIN, f64::max) - values.iter().copied().fold(f64::MAX, f64::min)
    };
    let (wide, tall) = (spread(along), spread(front));
    if tall <= 1e-9 || wide / tall < SQUASHED {
        return None;
    }
    Some(Frame { center, front, along })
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
fn upright_groups(graph: &MolGraph, ring: &[AtomId], frame: &Frame) -> bool {
    let mut count = 0;
    for id in ring {
        let Some(center) = graph.atom(*id) else { return false };
        for (_, other) in graph.neighbors(*id) {
            if ring.contains(&other.id) {
                continue;
            }
            count += 1;
            let Some(way) = unit(minus((other.x, other.y), (center.x, center.y))) else { return false };
            // Medido contra el eje largo del anillo, no contra la hoja.
            if dot(way, frame.along).abs() > UPRIGHT.to_radians().sin() {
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
fn lift_haworth(graph: &MolGraph, ring: &[AtomId], frame: &Frame, out: &mut BTreeMap<AtomId, Spot>) {
    // Las coordenadas se escriben en los ejes del anillo: así girar el
    // dibujo no cambia nada de lo que se manda, que es justo lo que tiene
    // que pasar. Reflejarlo, en cambio, sí lo cambia: sale el enantiómero.
    let place = |p: Vec2| -> Vec2 {
        let d = minus(p, frame.center);
        (dot(d, frame.along), dot(d, frame.front))
    };
    for id in ring {
        let Some(atom) = graph.atom(*id) else { continue };
        let (across, depth) = place((atom.x, atom.y));
        // El anillo queda plano, a la altura media, y su altura dibujada
        // pasa a ser profundidad.
        out.insert(*id, (across, 0.0, depth));
    }
    for id in ring {
        let Some(center) = graph.atom(*id) else { continue };
        let (_, depth) = place((center.x, center.y));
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
            let step = minus((atom.x, atom.y), (before.x, before.y));
            let (across, up) = (dot(step, frame.along), dot(step, frame.front));
            let (x, y) = out.get(&parent).map(|spot| (spot.0, spot.1)).unwrap_or((0.0, 0.0));
            // El desplazamiento perpendicular al anillo es de verdad
            // arriba o abajo; el paralelo, lo que se aparta a un lado.
            out.insert(current, (x + across, y + up, depth));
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
    // una de Fischer es la cadena: dos cruces o más encadenadas. La cadena
    // da además el eje, de modo que girar el dibujo no cambia la lectura.
    let chain: Vec<(AtomId, Vec2)> = crosses
        .iter()
        .copied()
        .filter_map(|id| {
            let center = graph.atom(id)?;
            let at = (center.x, center.y);
            let way = graph
                .neighbors(id)
                .filter(|(_, other)| crosses.contains(&other.id))
                .filter_map(|(_, other)| unit(minus((other.x, other.y), at)))
                .next()?;
            Some((id, way))
        })
        .collect();
    if chain.len() < 2 || !draws_hydrogens(graph, chain.iter().map(|(id, _)| *id)) {
        return;
    }
    for (id, along) in &chain {
        let Some(center) = graph.atom(*id) else { continue };
        let at = (center.x, center.y);
        out.entry(*id).or_insert((center.x, center.y, 0.0));
        for (_, other) in graph.neighbors(*id) {
            if chain.iter().any(|(other_id, _)| *other_id == other.id) {
                continue;
            }
            let step = minus((other.x, other.y), at);
            let length = step.0.hypot(step.1);
            let Some(way) = unit(step) else { continue };
            // Brazo es el que sale perpendicular a la cadena, se dibuje
            // ésta donde se dibuje.
            if dot(way, *along).abs() > FLAT.to_radians().sin() {
                continue;
            }
            out.insert(other.id, (other.x, other.y, length));
            // Lo que siga colgando de ese brazo se adelanta con él.
            for (_, far) in graph.neighbors(other.id) {
                if far.id != *id && !chain.iter().any(|(other_id, _)| *other_id == far.id) {
                    out.entry(far.id).or_insert((far.x, far.y, length));
                }
            }
        }
    }
}

/// Si alguna de las cruces lleva un hidrógeno dibujado. Es lo que separa una Fischer de dos
/// carbonos cuaternarios vecinos: cualquier programa dibuja éstos en cruz, y leerlos como
/// proyección les inventaría una configuración que nadie ha declarado. Un CH, en cambio, sólo
/// llega a tener cuatro enlaces dibujados si alguien quiso dibujar su hidrógeno. Uno: un CD₃ con sus
/// tres deuterios también sale en cruz, y no es un centro. Y sin marcar: un deuterio se dibuja siempre.
pub fn draws_hydrogens(graph: &MolGraph, crosses: impl IntoIterator<Item = AtomId>) -> bool {
    crosses.into_iter().any(|id| {
        graph.neighbors(id).filter(|(_, other)| other.element == "H" && other.isotope.is_none()).count() == 1
    })
}

/// Un cruce de Fischer: cuatro enlaces en dos parejas enfrentadas y
/// perpendiculares entre sí. No se mira si están rectos respecto de la
/// hoja: una cruz girada sigue siendo una cruz.
fn is_cross(graph: &MolGraph, id: AtomId) -> bool {
    let Some(center) = graph.atom(id) else { return false };
    let at = (center.x, center.y);
    let ways: Vec<Vec2> =
        graph.neighbors(id).filter_map(|(_, other)| unit(minus((other.x, other.y), at))).collect();
    if ways.len() != 4 || graph.neighbors(id).count() != 4 {
        return false;
    }
    // Dos parejas enfrentadas: cada enlace tiene enfrente a otro.
    let opposite = |way: &Vec2| ways.iter().any(|other| dot(*way, *other) < -(1.0 - 0.03));
    if !ways.iter().all(opposite) {
        return false;
    }
    // Y las dos parejas, perpendiculares entre sí.
    let first = ways[0];
    ways.iter().filter(|way| dot(**way, first).abs() < FLAT.to_radians().sin()).count() == 2
}
