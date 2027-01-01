//! Transformaciones de la selección: tamaño, reflejos, ramas, alineación.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_document::stereo::is_directional;
use chemuson_document::{
    Annotation, AnnotationKind, AtomId, BondId, BondStereo, BondStyle, Document, Point, Rect, Selection,
};
use chemuson_render::annotations;

use crate::angles::{self, distance, segment_distance, segments_cross};
use crate::configuration::{stacked, Configuration};
use crate::placement::{free_directions, geometry, occupied, position};
use crate::tool::DrawOptions;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    Horizontal,
    Vertical,
}

/// Rectángulo de los objetos según su posición, sin contar etiquetas.
pub fn skeleton_bounds(document: &Document, selection: &Selection) -> Option<Rect> {
    let atoms = selection
        .covered_atoms(document.graph())
        .into_iter()
        .filter_map(|id| position(document.graph(), id))
        .map(|p| Rect::new(p.x, p.y, 0.0, 0.0));
    let others =
        selection.annotations.iter().filter_map(|id| document.annotation(*id)).filter_map(annotation_bounds);
    atoms.chain(others).reduce(Rect::union)
}

pub fn annotation_bounds(annotation: &Annotation) -> Option<Rect> {
    match annotations::frame(annotation) {
        Some(frame) => Rect::from_points(frame.corners()),
        None => Rect::from_points(chemuson_document::fragment::anchor_points(&annotation.kind)),
    }
}

/// Cambia el tamaño alrededor de `anchor`. Con `styles` también cambian
/// los grosores y las letras.
pub fn scale(document: &mut Document, selection: &Selection, anchor: Point, factor: f64, styles: bool) {
    let factor = factor.clamp(0.02, 50.0);
    let default_stroke = chemuson_render::style::EDITORIAL.stroke;
    let stroke = |current: Option<f64>| Some((current.unwrap_or(default_stroke) * factor).clamp(0.2, 60.0));
    let map =
        |p: Point| Point::new(anchor.x + (p.x - anchor.x) * factor, anchor.y + (p.y - anchor.y) * factor);
    let atoms = selection.covered_atoms(document.graph());
    document.begin("Cambiar tamaño");
    for id in &atoms {
        document.edit_atom(*id, |atom| {
            let p = map(Point::new(atom.x, atom.y));
            (atom.x, atom.y) = (p.x, p.y);
            if styles {
                atom.label_scale = Some((atom.label_scale.unwrap_or(1.0) * factor).clamp(0.2, 20.0));
                atom.sphere_radius = atom.sphere_radius.map(|r| (r * factor).max(4.0));
            }
        });
    }
    let bonds: Vec<BondId> = document
        .graph()
        .bonds()
        .filter(|b| atoms.contains(&b.a1_id) && atoms.contains(&b.a2_id))
        .map(|b| b.id)
        .collect();
    for id in bonds {
        document.edit_bond(id, |bond| {
            bond.length_px = bond.length_px.map(|l| (l * factor).max(1.0));
            if styles {
                bond.stroke_px = stroke(bond.stroke_px);
            }
        });
    }
    for id in &selection.annotations {
        document.edit_annotation(*id, |annotation| {
            let resize = |r: &mut Rect| {
                let p = map(Point::new(r.x, r.y));
                *r = Rect::new(p.x, p.y, (r.w * factor).max(1.0), (r.h * factor).max(1.0));
            };
            match &mut annotation.kind {
                AnnotationKind::Arrow(arrow) => {
                    (arrow.start, arrow.end) = (map(arrow.start), map(arrow.end));
                    if styles {
                        arrow.stroke_px = stroke(arrow.stroke_px);
                    }
                }
                AnnotationKind::Orbital(o) => (o.anchor0, o.anchor1) = (map(o.anchor0), map(o.anchor1)),
                AnnotationKind::Bracket(bracket) => {
                    resize(&mut bracket.rect);
                    bracket.padding *= factor;
                    if styles {
                        bracket.stroke_px = stroke(bracket.stroke_px);
                    }
                }
                AnnotationKind::Image(image) => resize(&mut image.rect),
                AnnotationKind::Energy(energy) => resize(&mut energy.rect),
                AnnotationKind::Text(text) => {
                    text.pos = map(text.pos);
                    if styles {
                        text.content
                            .restyle(|style| style.size_pt = (style.size_pt * factor).clamp(1.0, 400.0));
                        text.source_html = None;
                        if text.width > 0.0 {
                            text.width *= factor;
                        }
                    }
                }
                AnnotationKind::Wavy(wavy) => wavy.length = wavy.length.map(|l| l * factor),
                AnnotationKind::Diagram(value) | AnnotationKind::Plate(value) => {
                    if let Some(mut rect) = chemuson_document::payload_rect(value) {
                        let before = rect;
                        resize(&mut rect);
                        value["width"] = rect.w.into();
                        value["height"] = rect.h.into();
                        move_payload(annotation, rect.x - before.x, rect.y - before.y);
                    }
                }
            }
        });
    }
    document.commit();
}

/// Cambia el dibujo sólo si las configuraciones que declara siguen siendo las mismas. Alinear, girar o
/// agrandar media molécula puede llevar un grupo al otro lado de un doble enlace o de una cuña, y
/// quien lo pide no está pidiendo otra molécula.
pub fn keeping(
    document: &mut Document,
    name: &str,
    change: impl FnOnce(&mut Document) -> bool,
) -> Result<(), &'static str> {
    let before = Configuration::of(document.graph());
    document.begin(name);
    let done = change(document);
    if done && Configuration::of(document.graph()) != before {
        document.rollback();
        return Err("Eso cambiaría la configuración de la molécula. Selecciónala entera");
    }
    document.commit();
    Ok(())
}

/// Desplaza una placa o un diagrama cuyo tamaño acaba de cambiar.
fn move_payload(annotation: &mut Annotation, dx: f64, dy: f64) {
    annotation.translate(dx, dy);
}

fn mirrored_wedge(style: BondStyle, stereo: BondStereo) -> (BondStyle, BondStereo) {
    let style = match style {
        BondStyle::Wedge => BondStyle::Hashed,
        BondStyle::Hashed => BondStyle::Wedge,
        other => other,
    };
    let stereo = match stereo {
        BondStereo::Up => BondStereo::Down,
        BondStereo::Down => BondStereo::Up,
        other => other,
    };
    (style, stereo)
}

/// Da la vuelta a la selección en el espacio: la figura se refleja y las
/// cuñas se invierten, de modo que la configuración se conserva.
pub fn flip(document: &mut Document, selection: &Selection, axis: Axis) -> Result<(), &'static str> {
    let Some(bounds) = skeleton_bounds(document, selection) else {
        return Err("Selecciona lo que quieras voltear");
    };
    let c = bounds.center();
    let map = |p: Point| match axis {
        Axis::Horizontal => Point::new(2.0 * c.x - p.x, p.y),
        Axis::Vertical => Point::new(p.x, 2.0 * c.y - p.y),
    };
    let atoms = selection.covered_atoms(document.graph());
    let mut inverted = Vec::new();
    for bond in document.graph().bonds().filter(|b| is_directional(b)) {
        match (atoms.contains(&bond.a1_id), atoms.contains(&bond.a2_id)) {
            (true, true) => inverted.push(bond.id),
            (false, false) => {}
            _ => return Err("No se puede voltear: una cuña cruza el borde de la selección"),
        }
    }
    let before = Configuration::of(document.graph());
    document.begin("Voltear");
    for id in &atoms {
        if let Some(p) = position(document.graph(), *id).map(map) {
            document.move_atom(*id, p.x, p.y);
        }
    }
    for id in inverted {
        document.edit_bond(id, |bond| (bond.style, bond.stereo) = mirrored_wedge(bond.style, bond.stereo));
    }
    for bond in document
        .graph()
        .bonds()
        .filter(|b| atoms.contains(&b.a1_id) && atoms.contains(&b.a2_id))
        .map(|b| b.id)
        .collect::<Vec<_>>()
    {
        let sided = document
            .graph()
            .bond(bond)
            .is_some_and(|b| b.pi_offset_sign.is_some() || b.flex_curve_1.is_some());
        if sided {
            document.edit_bond(bond, |b| {
                b.pi_offset_sign = b.pi_offset_sign.map(|s| -s);
                b.flex_curve_1 = b.flex_curve_1.map(|c| -c);
                b.flex_curve_2 = b.flex_curve_2.map(|c| -c);
            });
        }
    }
    for id in &selection.annotations {
        let center = document.annotation(*id).and_then(annotation_bounds).map(Rect::center);
        document.edit_annotation(*id, |annotation| match &mut annotation.kind {
            AnnotationKind::Arrow(arrow) => {
                (arrow.start, arrow.end) = (map(arrow.start), map(arrow.end));
                if annotations::is_curved(arrow) {
                    arrow.curve_factor = Some(-annotations::curve_of(arrow));
                }
            }
            AnnotationKind::Orbital(o) => (o.anchor0, o.anchor1) = (map(o.anchor0), map(o.anchor1)),
            AnnotationKind::Wavy(wavy) => {
                wavy.angle = if axis == Axis::Horizontal { 180.0 - wavy.angle } else { -wavy.angle };
            }
            // Textos, imágenes y diagramas cambian de sitio, no de lectura.
            _ => {
                if let Some(center) = center {
                    let to = map(center);
                    annotation.translate(to.x - center.x, to.y - center.y);
                }
            }
        });
    }
    if Configuration::of(document.graph()) != before {
        document.rollback();
        return Err(
            "No se puede voltear: cambiaría la configuración. Una proyección se convertiría en su imagen",
        );
    }
    document.commit();
    Ok(())
}

/// Parte de una molécula que gira alrededor de un átomo fijo.
#[derive(Clone, Debug)]
pub struct Branch {
    pub bond: BondId,
    pub fixed: AtomId,
    pub moving: AtomId,
    pub atoms: BTreeSet<AtomId>,
    pub angle: f64,
}

/// Rama que cuelga de un enlace; `None` si el enlace forma parte de un ciclo.
pub fn branch(document: &Document, id: BondId, fixed: Option<AtomId>) -> Option<Branch> {
    let graph = document.graph();
    let bond = graph.bond(id)?;
    let side = |start: AtomId| {
        let mut seen = BTreeSet::from([start]);
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for next in graph.bonds_of(atom).filter(|b| b.id != id && b.style.is_structural()) {
                if seen.insert(next.other(atom)) {
                    stack.push(next.other(atom));
                }
            }
        }
        seen
    };
    let (a, b) = (side(bond.a1_id), side(bond.a2_id));
    if a.contains(&bond.a2_id) {
        return None;
    }
    let fixed =
        fixed.unwrap_or(if (a.len(), bond.a1_id) >= (b.len(), bond.a2_id) { bond.a1_id } else { bond.a2_id });
    let moving = bond.other(fixed);
    let atoms = if moving == bond.a1_id { a } else { b };
    let angle = angles::direction(position(graph, fixed)?, position(graph, moving)?);
    Some(Branch { bond: id, fixed, moving, atoms, angle })
}

fn turned(document: &Document, branch: &Branch, angle: f64) -> BTreeMap<AtomId, Point> {
    let graph = document.graph();
    let center = position(graph, branch.fixed).unwrap_or_default();
    // `rotated` gira en sentido horario en pantalla; los ángulos, al revés.
    let degrees = branch.angle - angle;
    branch.atoms.iter().filter_map(|id| Some((*id, position(graph, *id)?.rotated(center, degrees)))).collect()
}

fn crowding(document: &Document, branch: &Branch, moved: &BTreeMap<AtomId, Point>) -> f64 {
    let graph = document.graph();
    let unit = document.settings().bond_length;
    let at = |id: AtomId| moved.get(&id).copied().or_else(|| position(graph, id)).unwrap_or_default();
    let mut score = 0.0;
    for p in moved.values() {
        for atom in graph.atoms().filter(|a| !moved.contains_key(&a.id) && a.id != branch.fixed) {
            let d = p.distance(Point::new(atom.x, atom.y));
            if d < unit * 0.65 {
                score += 1000.0 + (unit * 0.65 - d) * 15.0;
            }
        }
    }
    let (inside, outside): (Vec<_>, Vec<_>) = graph
        .bonds()
        .partition(|b| b.id == branch.bond || (moved.contains_key(&b.a1_id) && moved.contains_key(&b.a2_id)));
    for one in &inside {
        for other in outside.iter().filter(|o| !o.touches(one.a1_id) && !o.touches(one.a2_id)) {
            let (a, b, c, d) = (at(one.a1_id), at(one.a2_id), at(other.a1_id), at(other.a2_id));
            if segments_cross(a, b, c, d) {
                score += 1300.0;
            }
            score += (unit * 0.2 - segment_distance(a, b, c, d)).max(0.0) * 8.0;
        }
    }
    score
}

fn turn_branch(document: &mut Document, branch: &Branch, angle: f64) -> Result<(), &'static str> {
    if distance(angle, branch.angle) < 0.15 {
        return Err("La rama no tiene otra orientación razonable");
    }
    let before = Configuration::of(document.graph());
    let touching = stacked(document.graph());
    let moved = turned(document, branch, angle);
    document.begin("Girar rama");
    for (id, p) in moved {
        document.move_atom(id, p.x, p.y);
    }
    if Configuration::of(document.graph()) != before {
        document.rollback();
        return Err("No se puede girar así la rama: cambiaría la configuración de un centro");
    }
    if !stacked(document.graph()).is_subset(&touching) {
        document.rollback();
        return Err("La rama caería encima de otro átomo y se leerían como uno solo");
    }
    document.commit();
    Ok(())
}

fn branch_choices(document: &Document, branch: &Branch, near: f64, options: &DrawOptions) -> Vec<f64> {
    let graph = document.graph();
    let others = occupied(graph, branch.fixed, Some(branch.moving));
    let (order, aromatic) = graph.bond(branch.bond).map_or((1, false), |b| (b.order, b.is_aromatic));
    let shape = geometry(graph, branch.fixed, order, aromatic);
    free_directions(&others, shape, near, options, false)
}

/// Lleva la rama a la siguiente orientación química en el sentido indicado.
pub fn step_branch(
    document: &mut Document,
    branch: &Branch,
    delta: f64,
    options: &DrawOptions,
) -> Result<(), &'static str> {
    let travel = |angle: f64| {
        if delta >= 0.0 {
            (angle - branch.angle).rem_euclid(360.0)
        } else {
            (branch.angle - angle).rem_euclid(360.0)
        }
    };
    let mut choices = branch_choices(document, branch, branch.angle + delta, options);
    choices.retain(|a| distance(*a, branch.angle) > 0.15);
    choices.sort_by(|a, b| travel(*a).total_cmp(&travel(*b)));
    // La siguiente que no cambie la molécula; si no hay ninguna, el motivo de la primera.
    let mut why = turn_branch(document, branch, branch.angle);
    for (n, angle) in choices.into_iter().enumerate() {
        match turn_branch(document, branch, angle) {
            Ok(()) => return Ok(()),
            Err(reason) if n == 0 => why = Err(reason),
            Err(_) => {}
        }
    }
    why
}

pub fn invert_branch(document: &mut Document, branch: &Branch) -> Result<(), &'static str> {
    turn_branch(document, branch, branch.angle + 180.0)
}

/// Busca la orientación de la rama que menos estorba.
pub fn arrange_branch(
    document: &mut Document,
    branch: &Branch,
    options: &DrawOptions,
) -> Result<(), &'static str> {
    let score = |angle: f64| {
        crowding(document, branch, &turned(document, branch, angle)) + distance(angle, branch.angle) * 0.05
    };
    let current = score(branch.angle);
    let best = branch_choices(document, branch, branch.angle, options)
        .into_iter()
        .map(|a| (score(a), a))
        .min_by(|a, b| a.0.total_cmp(&b.0));
    match best {
        Some((value, angle)) if value < current - 1e-6 => turn_branch(document, branch, angle),
        _ => Err("La rama ya está en su mejor orientación"),
    }
}

/// Gira los átomos seleccionados alrededor de uno de ellos. Sólo pueden
/// estar unidos al resto de la molécula a través del pivote.
pub fn rotate_around(
    document: &mut Document,
    selection: &Selection,
    pivot: AtomId,
    degrees: f64,
) -> Result<(), &'static str> {
    let graph = document.graph();
    let mut atoms = selection.covered_atoms(graph);
    atoms.remove(&pivot);
    let Some(center) = position(graph, pivot).filter(|_| !atoms.is_empty()) else {
        return Err("Define primero un átomo pivote y selecciona el fragmento");
    };
    let attached =
        |id: &AtomId| graph.bonds_of(*id).all(|b| atoms.contains(&b.other(*id)) || b.other(*id) == pivot);
    if !atoms.iter().all(attached) {
        return Err("El fragmento sólo puede estar unido al resto por el pivote");
    }
    let before = Configuration::of(graph);
    document.begin("Girar fragmento");
    for id in atoms {
        if let Some(p) = position(document.graph(), id).map(|p| p.rotated(center, degrees)) {
            document.move_atom(id, p.x, p.y);
        }
    }
    if Configuration::of(document.graph()) != before {
        document.rollback();
        return Err("Ese giro cambiaría la configuración del pivote");
    }
    document.commit();
    Ok(())
}

/// Proyección de la figura inclinada en el espacio, sin llegar a verla por detrás.
pub fn tilt(origin: Point, p: Point, pitch: f64, yaw: f64) -> Point {
    let (pitch, yaw) = (pitch.clamp(-75.0, 75.0).to_radians(), yaw.clamp(-75.0, 75.0).to_radians());
    let (x, y) = (p.x - origin.x, p.y - origin.y);
    Point::new(origin.x + x * yaw.cos() + y * pitch.sin() * yaw.sin(), origin.y + y * pitch.cos())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Align {
    Left,
    CenterX,
    Right,
    Top,
    CenterY,
    Bottom,
}

/// Objetos independientes de una selección: cada molécula y cada anotación.
pub fn blocks(document: &Document, selection: &Selection) -> Vec<(Selection, Rect)> {
    let graph = document.graph();
    let mut left = selection.covered_atoms(graph);
    let mut result = Vec::new();
    while let Some(seed) = left.first().copied() {
        let atoms: BTreeSet<AtomId> = graph.component(seed).intersection(&left).copied().collect();
        left.retain(|id| !atoms.contains(id));
        result.push(Selection { atoms, ..Selection::default() });
    }
    result.extend(
        selection
            .annotations
            .iter()
            .map(|id| Selection { annotations: BTreeSet::from([*id]), ..Selection::default() }),
    );
    result.into_iter().filter_map(|s| skeleton_bounds(document, &s).map(|r| (s, r))).collect()
}

pub fn align(document: &mut Document, selection: &Selection, how: Align) -> bool {
    let blocks = blocks(document, selection);
    let Some(total) = blocks.iter().map(|b| b.1).reduce(Rect::union).filter(|_| blocks.len() > 1) else {
        return false;
    };
    document.begin("Alinear");
    for (block, r) in blocks {
        let (dx, dy) = match how {
            Align::Left => (total.x - r.x, 0.0),
            Align::Right => (total.right() - r.right(), 0.0),
            Align::CenterX => (total.center().x - r.center().x, 0.0),
            Align::Top => (0.0, total.y - r.y),
            Align::Bottom => (0.0, total.bottom() - r.bottom()),
            Align::CenterY => (0.0, total.center().y - r.center().y),
        };
        document.translate(&block, dx, dy);
    }
    document.commit()
}

/// Reparte los objetos con el mismo hueco entre ellos.
pub fn distribute(document: &mut Document, selection: &Selection, axis: Axis) -> bool {
    let mut blocks = blocks(document, selection);
    if blocks.len() < 3 {
        return false;
    }
    let span = |r: &Rect| if axis == Axis::Horizontal { (r.x, r.w) } else { (r.y, r.h) };
    blocks.sort_by(|a, b| span(&a.1).0.total_cmp(&span(&b.1).0));
    let start = span(&blocks[0].1).0;
    let end = blocks.iter().map(|b| span(&b.1)).map(|(p, s)| p + s).fold(f64::MIN, f64::max);
    let filled: f64 = blocks.iter().map(|b| span(&b.1).1).sum();
    let gap = (end - start - filled) / (blocks.len() - 1) as f64;
    document.begin("Distribuir");
    let mut at = start;
    for (block, r) in &blocks {
        let (from, size) = span(r);
        let delta = at - from;
        let (dx, dy) = if axis == Axis::Horizontal { (delta, 0.0) } else { (0.0, delta) };
        document.translate(block, dx, dy);
        at += size + gap;
    }
    document.commit()
}

/// Multiplica el grosor de enlaces, flechas y corchetes; `None` lo restablece.
pub fn thickness(document: &mut Document, selection: &Selection, change: Option<f64>) -> bool {
    let default = chemuson_render::style::EDITORIAL.stroke;
    let next = |current: Option<f64>| change.map(|d| (current.unwrap_or(default) + d).clamp(0.4, 24.0));
    let atoms = &selection.atoms;
    let bonds: Vec<BondId> = document
        .graph()
        .bonds()
        .filter(|b| selection.bonds.contains(&b.id) || (atoms.contains(&b.a1_id) && atoms.contains(&b.a2_id)))
        .map(|b| b.id)
        .collect();
    document.begin("Cambiar grosor");
    for id in bonds {
        document.edit_bond(id, |bond| bond.stroke_px = next(bond.stroke_px));
    }
    for id in &selection.annotations {
        document.edit_annotation(*id, |annotation| match &mut annotation.kind {
            AnnotationKind::Arrow(arrow) => arrow.stroke_px = next(arrow.stroke_px),
            AnnotationKind::Bracket(bracket) => bracket.stroke_px = next(bracket.stroke_px),
            _ => {}
        });
    }
    document.commit()
}

/// Da a las flechas rectas seleccionadas la misma longitud, sin mover su centro.
pub fn arrow_length(document: &mut Document, selection: &Selection, length: Option<f64>) -> bool {
    let arrows: Vec<(u64, f64)> = selection
        .annotations
        .iter()
        .filter_map(|id| match &document.annotation(*id)?.kind {
            AnnotationKind::Arrow(a) if !annotations::is_curved(a) => Some((*id, a.start.distance(a.end))),
            _ => None,
        })
        .collect();
    let Some(target) = length.or_else(|| arrows.iter().map(|a| a.1).reduce(f64::max)) else {
        return false;
    };
    document.begin("Longitud de flecha");
    for (id, current) in arrows.into_iter().filter(|a| a.1 > 1e-6) {
        document.edit_annotation(id, |annotation| {
            if let AnnotationKind::Arrow(arrow) = &mut annotation.kind {
                let c = Point::new((arrow.start.x + arrow.end.x) / 2.0, (arrow.start.y + arrow.end.y) / 2.0);
                let f = target / current;
                let grow = |p: Point| Point::new(c.x + (p.x - c.x) * f, c.y + (p.y - c.y) * f);
                (arrow.start, arrow.end) = (grow(arrow.start), grow(arrow.end));
            }
        });
    }
    document.commit()
}

/// Reparte los ligandos alrededor de un centro de coordinación.
pub fn arrange_ligands(document: &mut Document, center: AtomId) -> bool {
    let graph = document.graph();
    let mut arms: Vec<(f64, Branch)> = graph
        .bonds_of(center)
        .filter_map(|b| branch(document, b.id, Some(center)))
        .map(|b| (b.angle, b))
        .collect();
    if arms.len() < 2 || arms.len() != graph.degree(center) {
        return false;
    }
    arms.sort_by(|a, b| a.0.total_cmp(&b.0));
    let step = 360.0 / arms.len() as f64;
    // La orientación que menos mueve el conjunto.
    let offset = {
        let sum = arms.iter().enumerate().fold((0.0, 0.0), |sum, (i, arm)| {
            let r = (arm.0 - step * i as f64).to_radians();
            (sum.0 + r.cos(), sum.1 + r.sin())
        });
        f64::atan2(sum.1, sum.0).to_degrees()
    };
    let moves: Vec<_> =
        arms.iter().enumerate().map(|(i, arm)| turned(document, &arm.1, offset + step * i as f64)).collect();
    document.begin("Distribuir ligandos");
    for (id, p) in moves.into_iter().flatten() {
        document.move_atom(id, p.x, p.y);
    }
    document.commit()
}
